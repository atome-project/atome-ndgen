(* SPDX-License-Identifier: MIT *)

module F = Stdlib_upstream_compatible.Float_u
module E = Atome_error.Mf456

(* - types section - *)

type lct_frame =
  | Lab
  | Cm

type legendre_energy =
  { energy_ev : float
  ; coeffs : float array
  }

type angle_data =
  | Isotropic
  | Legendre of legendre_energy array
  | Tabulated of Endf_tab.tab2
  | Mixed of legendre_energy array * Endf_tab.tab2

type mf4_section =
  { mt : int
  ; frame : lct_frame
  ; data : angle_data
  }

(* - internal helpers section - *)

let[@cold] err_endf e : ('a, E.t) result = Error (E.Endf_error e)
let[@cold] err_tab e : ('a, E.t) result = Error (E.Endf_tab_error e)

let[@inline] [@zero_alloc] legendre_p_u (l : int) (mu : float#) : float# =
  if l <= 0
  then #1.0
  else if l = 1
  then mu
  else (
    let mutable p_prev = #1.0 in
    let mutable p_cur = mu in
    for k = 2 to l do
      let fk = F.of_float (float_of_int k) in
      let next =
        F.div
          (F.sub
             (F.mul (F.mul (F.sub (F.mul #2.0 fk) #1.0) mu) p_cur)
             (F.mul (F.sub fk #1.0) p_prev))
          fk
      in
      p_prev <- p_cur;
      p_cur <- next
    done;
    p_cur)
;;

let[@inline] legendre_p (l : int) (mu : float) : float =
  F.to_float (legendre_p_u l (F.of_float mu))
;;

let parse_legendre_tab2 (tape : Endf_record.tape) (idx : int)
  : (legendre_energy array * int, E.t) result
  =
  match Endf_record.parse_cont_tape tape idx with
  | Error e -> err_endf e
  | Ok head ->
    let nr = head.n1 in
    let ne = head.n2 in
    let region_cards = if nr <= 0 then 0 else (nr + 2) / 3 in
    let start_idx = idx + 1 + region_cards in
    let rec loop k cur_idx acc =
      if k >= ne
      then Ok (Array.of_list (List.rev acc), cur_idx)
      else (
        match Endf_record.read_list_tape tape cur_idx with
        | Error e -> err_endf e
        | Ok (lr, next_idx) ->
          let item = { energy_ev = lr.head.c2; coeffs = lr.values } in
          loop (k + 1) next_idx (item :: acc))
    in
    loop 0 start_idx []
;;

(* - functions section - *)

let parse_tape (tape : Endf_record.tape) : (mf4_section list, E.t) result =
  let n = Endf_record.tape_length tape in
  let rec loop i acc =
    if i >= n
    then Ok (List.rev acc)
    else (
      let mf = tape.mf.(i) in
      let mt = tape.mt.(i) in
      if mf <> 4 || mt = 0
      then loop (i + 1) acc
      else (
        match Endf_record.parse_cont_tape tape i with
        | Error e -> err_endf e
        | Ok head ->
          let lvt = head.l1 in
          let ltt = head.l2 in
          if i + 1 >= n
          then err_endf Atome_error.Endf_record.Unexpected_eof_list_header
          else (
            (* ENDF-6 §4.2: LVT=0 has a CONT record; LVT=1 stores a transformation-matrix
               LIST record of length N1 = (NM+1)^2 immediately before the distribution. *)
            let cont_res =
              match lvt with
              | 0 ->
                (match Endf_record.parse_cont_tape tape (i + 1) with
                 | Error e -> err_endf e
                 | Ok cont -> Ok (cont, i + 2))
              | 1 ->
                (match Endf_record.read_list_tape tape (i + 1) with
                 | Error e -> err_endf e
                 | Ok (lr, next_idx) -> Ok (lr.head, next_idx))
              | _ -> Error (E.Unsupported_law { mf = 4; law = lvt })
            in
            match cont_res with
            | Error e -> Error e
            | Ok (cont, data_idx) ->
              let li = cont.l1 in
              let lct = cont.l2 in
              let frame_res =
                match lct with
                | 0 when ltt = 0 || li = 1 -> Ok Lab
                | 1 -> Ok Lab
                | 2 -> Ok Cm
                | _ -> Error (E.Invalid_frame lct)
              in
              (match frame_res with
               | Error e -> Error e
               | Ok frame ->
                 if ltt = 0 || li = 1
                 then loop data_idx ({ mt; frame; data = Isotropic } :: acc)
                 else if ltt = 1
                 then (
                   match parse_legendre_tab2 tape data_idx with
                   | Error e -> Error e
                   | Ok (legs, next_idx) ->
                     loop next_idx ({ mt; frame; data = Legendre legs } :: acc))
                 else if ltt = 2
                 then (
                   match Endf_tab.parse_tab2_tape tape data_idx with
                   | Error e -> err_tab e
                   | Ok (tab2, next_idx) ->
                     loop next_idx ({ mt; frame; data = Tabulated tab2 } :: acc))
                 else if ltt = 3
                 then (
                   match parse_legendre_tab2 tape data_idx with
                   | Error e -> Error e
                   | Ok (legs, tab2_idx) ->
                     (match Endf_tab.parse_tab2_tape tape tab2_idx with
                      | Error e -> err_tab e
                      | Ok (tab2, next_idx) ->
                        loop next_idx ({ mt; frame; data = Mixed (legs, tab2) } :: acc)))
                 else Error (E.Unsupported_law { mf = 4; law = ltt })))))
  in
  loop 0 []
;;

let parse_string s =
  match Endf_record.read_tape s with
  | Error e -> err_endf e
  | Ok tape -> parse_tape tape
;;

let interp_legendre (legs : legendre_energy array) ~(max_l : int) (e_ev : float) =
  let out = Array.make (max_l + 1) 0.0 in
  out.(0) <- 1.0;
  let n = Array.length legs in
  if n = 0
  then out
  else (
    let fill_from c t_opt =
      match t_opt with
      | None ->
        for l = 1 to min max_l (Array.length c) do
          out.(l) <- c.(l - 1)
        done
      | Some (c1, t) ->
        for l = 1 to max_l do
          let a0 = if l <= Array.length c then c.(l - 1) else 0.0 in
          let a1 = if l <= Array.length c1 then c1.(l - 1) else 0.0 in
          out.(l) <- a0 +. (t *. (a1 -. a0))
        done
    in
    if n = 1 || e_ev <= legs.(0).energy_ev
    then fill_from legs.(0).coeffs None
    else if e_ev >= legs.(n - 1).energy_ev
    then fill_from legs.(n - 1).coeffs None
    else (
      let rec find lo hi =
        if hi - lo <= 1
        then lo
        else (
          let mid = (lo + hi) / 2 in
          if legs.(mid).energy_ev <= e_ev then find mid hi else find lo mid)
      in
      let i = find 0 (n - 1) in
      let e0 = legs.(i).energy_ev in
      let e1 = legs.(i + 1).energy_ev in
      let t = if e1 > e0 then (e_ev -. e0) /. (e1 -. e0) else 0.0 in
      fill_from legs.(i).coeffs (Some (legs.(i + 1).coeffs, t)));
    out)
;;

let tab2_legendre_moments (tab2 : Endf_tab.tab2) ~(max_l : int) (e_ev : float) =
  let out = Array.make (max_l + 1) 0.0 in
  out.(0) <- 1.0;
  (* 16-point midpoint rule over [-1, 1] *)
  let nq = 16 in
  let dmu = 2.0 /. float_of_int nq in
  for i = 0 to nq - 1 do
    let mu = -1.0 +. ((float_of_int i +. 0.5) *. dmu) in
    let p =
      match Endf_tab.eval_tab2 tab2 e_ev mu with
      | Ok v -> Float.max 0.0 v
      | Error _ -> 0.5
    in
    for l = 1 to max_l do
      out.(l) <- out.(l) +. (p *. legendre_p l mu *. dmu)
    done
  done;
  out
;;

let[@zero_alloc] eval_legendre_pdf_u
  (legs : legendre_energy array)
  ~(e_ev : float)
  ~(mu : float#)
  : float#
  =
  let n = Array.length legs in
  if n = 0
  then #0.5
  else (
    let mutable p_prev = #1.0 in
    let mutable p_cur = mu in
    let mutable acc = #1.0 in
    if n = 1 || e_ev <= legs.(0).energy_ev
    then (
      let c = legs.(0).coeffs in
      let nl = Array.length c in
      for l = 1 to nl do
        let fl = F.of_float (float_of_int l) in
        let pl =
          if l = 1
          then mu
          else (
            let next =
              F.div
                (F.sub
                   (F.mul (F.mul (F.sub (F.mul #2.0 fl) #1.0) mu) p_cur)
                   (F.mul (F.sub fl #1.0) p_prev))
                fl
            in
            p_prev <- p_cur;
            p_cur <- next;
            next)
        in
        acc
        <- F.add
             acc
             (F.mul (F.mul (F.add (F.mul #2.0 fl) #1.0) (F.of_float c.(l - 1))) pl)
      done)
    else if e_ev >= legs.(n - 1).energy_ev
    then (
      let c = legs.(n - 1).coeffs in
      let nl = Array.length c in
      for l = 1 to nl do
        let fl = F.of_float (float_of_int l) in
        let pl =
          if l = 1
          then mu
          else (
            let next =
              F.div
                (F.sub
                   (F.mul (F.mul (F.sub (F.mul #2.0 fl) #1.0) mu) p_cur)
                   (F.mul (F.sub fl #1.0) p_prev))
                fl
            in
            p_prev <- p_cur;
            p_cur <- next;
            next)
        in
        acc
        <- F.add
             acc
             (F.mul (F.mul (F.add (F.mul #2.0 fl) #1.0) (F.of_float c.(l - 1))) pl)
      done)
    else (
      let mutable lo = 0 in
      let mutable hi = n - 1 in
      while hi - lo > 1 do
        let mid = (lo + hi) lsr 1 in
        if legs.(mid).energy_ev <= e_ev then lo <- mid else hi <- mid
      done;
      let e0 = legs.(lo).energy_ev in
      let e1 = legs.(lo + 1).energy_ev in
      let t = if e1 > e0 then F.of_float ((e_ev -. e0) /. (e1 -. e0)) else #0.0 in
      let c0 = legs.(lo).coeffs in
      let c1 = legs.(lo + 1).coeffs in
      let n0 = Array.length c0 in
      let n1 = Array.length c1 in
      let nl = if n0 > n1 then n0 else n1 in
      for l = 1 to nl do
        let fl = F.of_float (float_of_int l) in
        let pl =
          if l = 1
          then mu
          else (
            let next =
              F.div
                (F.sub
                   (F.mul (F.mul (F.sub (F.mul #2.0 fl) #1.0) mu) p_cur)
                   (F.mul (F.sub fl #1.0) p_prev))
                fl
            in
            p_prev <- p_cur;
            p_cur <- next;
            next)
        in
        let a0 = if l <= n0 then F.of_float c0.(l - 1) else #0.0 in
        let a1 = if l <= n1 then F.of_float c1.(l - 1) else #0.0 in
        let a_interp = F.add a0 (F.mul t (F.sub a1 a0)) in
        acc <- F.add acc (F.mul (F.mul (F.add (F.mul #2.0 fl) #1.0) a_interp) pl)
      done);
    F.max #0.0 (F.mul #0.5 acc))
;;

let[@inline] eval_legendre_pdf
  (legs : legendre_energy array)
  ~(e_ev : float)
  ~(mu : float)
  : float
  =
  F.to_float (eval_legendre_pdf_u legs ~e_ev ~mu:(F.of_float mu))
;;

let legendre_moments (sec : mf4_section) ~(max_l : int) (e_ev : float) : float array =
  let max_l = max 0 max_l in
  match sec.data with
  | Isotropic ->
    let out = Array.make (max_l + 1) 0.0 in
    out.(0) <- 1.0;
    out
  | Legendre legs -> interp_legendre legs ~max_l e_ev
  | Tabulated tab2 -> tab2_legendre_moments tab2 ~max_l e_ev
  | Mixed (legs, tab2) ->
    (* ENDF-6 §4.2.3: Legendre below split energy, tabulated above. *)
    if Array.length legs > 0 && e_ev <= legs.(Array.length legs - 1).energy_ev
    then interp_legendre legs ~max_l e_ev
    else tab2_legendre_moments tab2 ~max_l e_ev
;;

let eval_pdf (sec : mf4_section) ~(e_ev : float) ~(mu : float) : float =
  match sec.data with
  | Isotropic -> 0.5
  | Legendre legs -> eval_legendre_pdf legs ~e_ev ~mu
  | Tabulated tab2 ->
    (match Endf_tab.eval_tab2 tab2 e_ev mu with
     | Ok v -> Float.max 0.0 v
     | Error _ -> 0.5)
  | Mixed (legs, tab2) ->
    if Array.length legs > 0 && e_ev <= legs.(Array.length legs - 1).energy_ev
    then eval_legendre_pdf legs ~e_ev ~mu
    else (
      match Endf_tab.eval_tab2 tab2 e_ev mu with
      | Ok v -> Float.max 0.0 v
      | Error _ -> 0.5)
;;
