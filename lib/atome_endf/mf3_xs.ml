(* SPDX-License-Identifier: MIT *)

open Atome_units
module E = Atome_error.Endf_tab
module R = Atome_error.Endf_record

(* - types section - *)

type mf3_section =
  { mt : int
  ; qm_ev : Units.ev Units.qty
  ; qi_ev : Units.ev Units.qty
  ; lr : int
  ; table : Endf_tab.tab1
  }

type pointwise_grid =
  { energies_ev : Units.ev Units.qty array
  ; sigma_b : Units.barn Units.qty array
  (** Total cross section (sum of all sections) at each union knot. *)
  }

(* - internal helpers section - *)

let[@cold] err_endf (e : R.t) : ('a, E.t) result = Error (E.Endf_error e)

(* - functions section - *)

(** Parses all MF=3 sections from [tape]. Skips SEND cards (MF=3, MT=0) and FEND/TEND
    records. Each section is a HEAD record followed by a TAB1 record. *)
let parse_tape (tape : Endf_record.tape) : (mf3_section list, E.t) result =
  let n = Endf_record.tape_length tape in
  let rec loop i acc =
    if i >= n
    then Ok (List.rev acc)
    else (
      let mf = tape.mf.(i) in
      let mt = tape.mt.(i) in
      (* Skip SEND (MF=3, MT=0), FEND (MF=0), TEND (MF=-1) cards *)
      if mf <> 3 || mt = 0
      then loop (i + 1) acc
      else (
        match Endf_record.parse_cont_tape tape i with
        | Error e -> err_endf e
        | Ok _head ->
          if i + 1 >= n
          then err_endf R.Unexpected_eof_list_header
          else (
            match Endf_tab.parse_tab1_tape tape (i + 1) with
            | Error e -> Error e
            | Ok (tab, next_idx) ->
              let section =
                { mt
                ; qm_ev = Units.ev tab.c1
                ; qi_ev = Units.ev tab.c2
                ; lr = tab.l2
                ; table = tab
                }
              in
              loop next_idx (section :: acc))))
  in
  loop 0 []
;;

let parse_string (s : string) : (mf3_section list, E.t) result =
  match Endf_record.read_tape s with
  | Error e -> err_endf e
  | Ok tape -> parse_tape tape
;;

let parse_file (path : string) : (mf3_section list, E.t) result =
  parse_string (Endf_record.read_file_string path)
;;

(** Evaluates a single MF=3 section at energy [e_ev], returning the cross section in
    barns. Returns [Ok 0.0] for finite energies outside the section's domain (threshold
    reactions, upper cutoff) per ENDF-6 conventions, and rejects non-finite queries. *)
let eval_section (sec : mf3_section) (e_ev : float) : (float, E.t) result =
  let x = sec.table.Endf_tab.x in
  let n = Array.length x in
  if n = 0
  then Error E.Empty_table
  else if not (Float.is_finite e_ev)
  then
    Error
      (E.Out_of_range_query
         { x = Stdlib_upstream_compatible.Float_u.of_float e_ev
         ; lo = Stdlib_upstream_compatible.Float_u.of_float x.(0)
         ; hi = Stdlib_upstream_compatible.Float_u.of_float x.(n - 1)
         })
  else (
    match Endf_tab.eval_tab1 sec.table e_ev with
    | Ok v -> Ok v
    | Error (E.Out_of_range_query _) -> Ok 0.0
    | Error e -> Error e)
;;

(** Evaluates [sec] at [e_ev], snapping queries within [tol] relative distance of the
    section endpoints so union-grid deduplication never drops a boundary knot to [0.0]. *)
let eval_section_snapped (sec : mf3_section) ~(tol : float) (e_ev : float)
  : (float, E.t) result
  =
  let x = sec.table.Endf_tab.x in
  let n = Array.length x in
  if n = 0
  then Error E.Empty_table
  else if not (Float.is_finite e_ev)
  then eval_section sec e_ev
  else (
    let lo = x.(0) in
    let hi = x.(n - 1) in
    let e =
      if e_ev < lo && lo -. e_ev <= tol *. max 1.0 (abs_float lo)
      then lo
      else if e_ev > hi && e_ev -. hi <= tol *. max 1.0 (abs_float hi)
      then hi
      else e_ev
    in
    eval_section sec e)
;;

(** Merges multiple MF=3 sections onto a sorted union energy grid. At each union knot,
    every section is evaluated by interpolation with endpoint tolerance snapping;
    out-of-domain queries return 0.0 (threshold reactions). When any partial reaction
    ([MT <> 1]) is present, [MT = 1] is excluded from the summed [sigma_b] total to avoid
    double counting while keeping [sigma_lists] aligned 1-to-1 with [sections]. *)
let union_grid (sections : mf3_section list)
  : (pointwise_grid * float array list, E.t) result
  =
  match sections with
  | [] -> Ok ({ energies_ev = [||]; sigma_b = [||] }, [])
  | _ ->
    let total_len =
      List.fold_left (fun acc s -> acc + Array.length s.table.Endf_tab.x) 0 sections
    in
    let sorted = Array.make total_len 0.0 in
    let rec copy_all off = function
      | [] -> ()
      | s :: rest ->
        let xs = s.table.Endf_tab.x in
        let lx = Array.length xs in
        Array.blit xs 0 sorted off lx;
        copy_all (off + lx) rest
    in
    copy_all 0 sections;
    Array.sort Float.compare sorted;
    let tol = 1e-12 in
    let mutable n_u = 0 in
    for i = 0 to total_len - 1 do
      let v = sorted.(i) in
      if n_u = 0
         || abs_float (v -. sorted.(n_u - 1))
            > tol *. max 1.0 (abs_float sorted.(n_u - 1))
      then (
        sorted.(n_u) <- v;
        n_u <- n_u + 1)
    done;
    let n_union = n_u in
    let union = if n_union = total_len then sorted else Array.sub sorted 0 n_union in
    let energies_ev = Units.ev_array union in
    (* Evaluate each section on the union grid; out-of-domain -> 0.0 *)
    let rec eval_all secs acc =
      match secs with
      | [] -> Ok (List.rev acc)
      | s :: rest ->
        let sigmas = Array.make n_union 0.0 in
        let rec fill j =
          if j >= n_union
          then eval_all rest (sigmas :: acc)
          else (
            match eval_section_snapped s ~tol union.(j) with
            | Error e -> Error e
            | Ok v ->
              sigmas.(j) <- v;
              fill (j + 1))
        in
        fill 0
    in
    (match eval_all sections [] with
     | Error e -> Error e
     | Ok sigma_lists ->
       (* Total sigma = sum of partials when present (avoiding MT=1 double counting) *)
       let has_partials = List.exists (fun s -> s.mt <> 1) sections in
       let total = Array.make n_union 0.0 in
       List.iter2
         (fun sec sigmas ->
           if (not has_partials) || sec.mt <> 1
           then
             for j = 0 to n_union - 1 do
               total.(j) <- total.(j) +. sigmas.(j)
             done)
         sections
         sigma_lists;
       let sigma_b = Units.barn_array total in
       Ok ({ energies_ev; sigma_b }, sigma_lists))
;;
