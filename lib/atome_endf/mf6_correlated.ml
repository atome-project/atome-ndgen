(* SPDX-License-Identifier: MIT *)

module E = Atome_error.Mf456

(* - types section - *)

type cont_energy_entry =
  { e_in_ev : float
  ; nd : int
  ; e_out_ev : float array
  ; b_coeffs : float array array
  }

type law_data =
  | Unknown_law0
  | Continuum_law1 of
      { lang : int
      ; lep : int
      ; entries : cont_energy_entry array
      }
  | Two_body_law2 of
      { lang : int
      ; entries : (float * float array) array
      }
  | Isotropic_two_body_law3
  | Discrete_recoil_law4
  | Charged_elastic_law5 of { entries : (float * float array) array }
  | N_body_law6 of
      { apsx : float
      ; npsx : int
      }
  | Lab_table_law7 of Endf_tab.tab2 array

type product =
  { zap : float
  ; awp : float
  ; lip : int
  ; law : int
  ; yield : Endf_tab.tab1
  ; data : law_data
  }

type mf6_section =
  { mt : int
  ; frame_lab : bool
  ; products : product array
  }

(* - internal helpers section - *)

let[@cold] err_endf e : ('a, E.t) result = Error (E.Endf_error e)
let[@cold] err_tab e : ('a, E.t) result = Error (E.Endf_tab_error e)

let parse_law1 (tape : Endf_record.tape) idx =
  match Endf_record.parse_cont_tape tape idx with
  | Error e -> err_endf e
  | Ok head ->
    let lang = head.l1 in
    let lep = head.l2 in
    let nr = head.n1 in
    let ne = head.n2 in
    let reg_cards = if nr <= 0 then 0 else (nr + 2) / 3 in
    let start_idx = idx + 1 + reg_cards in
    let rec loop k cur_idx acc =
      if k >= ne
      then
        Ok (Continuum_law1 { lang; lep; entries = Array.of_list (List.rev acc) }, cur_idx)
      else (
        match Endf_record.read_list_tape tape cur_idx with
        | Error e -> err_endf e
        | Ok (lr, next_idx) ->
          let e_in_ev = lr.head.c2 in
          let nd = lr.head.l1 in
          let na = lr.head.l2 in
          let nep = lr.head.n2 in
          let stride = na + 2 in
          if stride <= 0 || Array.length lr.values < nep * stride
          then Error (E.Invalid_distribution "truncated MF=6 LAW=1 LIST")
          else (
            let e_out_ev = Array.init nep (fun j -> lr.values.(j * stride)) in
            let b_coeffs =
              Array.init nep (fun j -> Array.sub lr.values ((j * stride) + 1) (na + 1))
            in
            loop (k + 1) next_idx ({ e_in_ev; nd; e_out_ev; b_coeffs } :: acc)))
    in
    loop 0 start_idx []
;;

let parse_law2 (tape : Endf_record.tape) idx =
  match Endf_record.parse_cont_tape tape idx with
  | Error e -> err_endf e
  | Ok head ->
    let nr = head.n1 in
    let ne = head.n2 in
    let reg_cards = if nr <= 0 then 0 else (nr + 2) / 3 in
    let start_idx = idx + 1 + reg_cards in
    let rec loop k cur_idx acc lang_acc =
      if k >= ne
      then
        Ok
          ( Two_body_law2 { lang = lang_acc; entries = Array.of_list (List.rev acc) }
          , cur_idx )
      else (
        match Endf_record.read_list_tape tape cur_idx with
        | Error e -> err_endf e
        | Ok (lr, next_idx) ->
          loop (k + 1) next_idx ((lr.head.c2, lr.values) :: acc) lr.head.l1)
    in
    loop 0 start_idx [] 0
;;

let parse_law5 (tape : Endf_record.tape) idx =
  match Endf_record.parse_cont_tape tape idx with
  | Error e -> err_endf e
  | Ok head ->
    let nr = head.n1 in
    let ne = head.n2 in
    let reg_cards = if nr <= 0 then 0 else (nr + 2) / 3 in
    let start_idx = idx + 1 + reg_cards in
    let rec loop k cur_idx acc =
      if k >= ne
      then Ok (Charged_elastic_law5 { entries = Array.of_list (List.rev acc) }, cur_idx)
      else (
        match Endf_record.read_list_tape tape cur_idx with
        | Error e -> err_endf e
        | Ok (lr, next_idx) -> loop (k + 1) next_idx ((lr.head.c2, lr.values) :: acc))
    in
    loop 0 start_idx []
;;

let parse_law7 (tape : Endf_record.tape) idx =
  match Endf_record.parse_cont_tape tape idx with
  | Error e -> err_endf e
  | Ok head ->
    let nr = head.n1 in
    let ne = head.n2 in
    let reg_cards = if nr <= 0 then 0 else (nr + 2) / 3 in
    let start_idx = idx + 1 + reg_cards in
    let rec loop k cur_idx acc =
      if k >= ne
      then Ok (Lab_table_law7 (Array.of_list (List.rev acc)), cur_idx)
      else (
        match Endf_tab.parse_tab2_tape tape cur_idx with
        | Error e -> err_tab e
        | Ok (t2, next_i) -> loop (k + 1) next_i (t2 :: acc))
    in
    loop 0 start_idx []
;;

(* - functions section - *)

let parse_tape (tape : Endf_record.tape) : (mf6_section list, E.t) result =
  let n = Endf_record.tape_length tape in
  let rec parse_prods nk cur_idx acc =
    if nk <= 0
    then Ok (Array.of_list (List.rev acc), cur_idx)
    else (
      match Endf_tab.parse_tab1_tape tape cur_idx with
      | Error e -> err_tab e
      | Ok (yield, law_idx) ->
        let zap = yield.c1 in
        let awp = yield.c2 in
        let lip = yield.l1 in
        let law = yield.l2 in
        let parsed =
          match law with
          | l when l <= 0 -> Ok (Unknown_law0, law_idx)
          | 1 -> parse_law1 tape law_idx
          | 2 -> parse_law2 tape law_idx
          | 3 -> Ok (Isotropic_two_body_law3, law_idx)
          | 4 -> Ok (Discrete_recoil_law4, law_idx)
          | 5 -> parse_law5 tape law_idx
          | 6 ->
            (match Endf_record.parse_cont_tape tape law_idx with
             | Error e -> err_endf e
             | Ok c -> Ok (N_body_law6 { apsx = c.c1; npsx = c.n2 }, law_idx + 1))
          | 7 -> parse_law7 tape law_idx
          | _ -> Error (E.Unsupported_law { mf = 6; law })
        in
        (match parsed with
         | Error e -> Error e
         | Ok (data, next_idx) ->
           parse_prods (nk - 1) next_idx ({ zap; awp; lip; law; yield; data } :: acc)))
  in
  let rec loop i acc =
    if i >= n
    then Ok (List.rev acc)
    else (
      let mf = tape.mf.(i) in
      let mt = tape.mt.(i) in
      if mf <> 6 || mt = 0
      then loop (i + 1) acc
      else (
        match Endf_record.parse_cont_tape tape i with
        | Error e -> err_endf e
        | Ok head ->
          let frame_lab = head.l2 = 1 in
          let nk = head.n1 in
          (match parse_prods nk (i + 1) [] with
           | Error e -> Error e
           | Ok (products, next_idx) -> loop next_idx ({ mt; frame_lab; products } :: acc))))
  in
  loop 0 []
;;

let parse_string s =
  match Endf_record.read_tape s with
  | Error e -> err_endf e
  | Ok tape -> parse_tape tape
;;

let find_group (bounds_ev : float array) (e : float) : int option =
  let g = Array.length bounds_ev - 1 in
  if g <= 0 || e > bounds_ev.(0) || e < bounds_ev.(g)
  then None
  else if e = bounds_ev.(g)
  then Some (g - 1)
  else (
    let rec loop lo hi =
      if hi - lo <= 1
      then Some lo
      else (
        let mid = (lo + hi) / 2 in
        if bounds_ev.(mid) >= e then loop mid hi else loop lo mid)
    in
    loop 0 g)
;;

let transfer_moments
  (sec : mf6_section)
  ~(e_in_ev : float)
  ~(bounds_ev : float array)
  ~(max_l : int)
  : float array array
  =
  let g = max 0 (Array.length bounds_ev - 1) in
  let out = Array.init (max 0 max_l + 1) (fun _ -> Array.make g 0.0) in
  let neutron_prod =
    Array.find_opt (fun (p : product) -> abs_float (p.zap -. 1.0) < 1e-6) sec.products
  in
  match neutron_prod with
  | None -> out
  | Some prod ->
    let mult =
      match Endf_tab.eval_tab1 prod.yield e_in_ev with
      | Ok v -> Float.max 0.0 v
      | Error _ ->
        let n = Array.length prod.yield.y in
        if n > 0 then prod.yield.y.(n - 1) else 1.0
    in
    (match prod.data with
     | Continuum_law1 { lang; entries; _ } when Array.length entries > 0 ->
       let ne = Array.length entries in
       let lo, hi, frac =
         if ne = 1 || e_in_ev <= entries.(0).e_in_ev
         then 0, 0, 0.0
         else if e_in_ev >= entries.(ne - 1).e_in_ev
         then ne - 1, ne - 1, 0.0
         else (
           let mutable l_idx = 0 in
           let mutable h_idx = ne - 1 in
           while h_idx - l_idx > 1 do
             let mid = (l_idx + h_idx) lsr 1 in
             if entries.(mid).e_in_ev <= e_in_ev then l_idx <- mid else h_idx <- mid
           done;
           let dz = entries.(h_idx).e_in_ev -. entries.(l_idx).e_in_ev in
           let f = if dz > 0.0 then (e_in_ev -. entries.(l_idx).e_in_ev) /. dz else 0.0 in
           l_idx, h_idx, f)
       in
       let n_l = Array.length out in
       let tmp = Array.make (n_l * g) 0.0 in
       let accum_entry (en : cont_energy_entry) ~weight =
         if weight > 0.0
         then (
           Array.fill tmp 0 (n_l * g) 0.0;
           let nep = Array.length en.e_out_ev in
           let mutable sum0 = 0.0 in
           for j = 0 to nep - 1 do
             let e_out = en.e_out_ev.(j) in
             let bc = en.b_coeffs.(j) in
             let f0 = if Array.length bc > 0 then Float.max 0.0 bc.(0) else 0.0 in
             let de =
               if nep <= 1
               then 1.0
               else if j = 0
               then 0.5 *. (en.e_out_ev.(1) -. en.e_out_ev.(0))
               else if j = nep - 1
               then 0.5 *. (en.e_out_ev.(nep - 1) -. en.e_out_ev.(nep - 2))
               else 0.5 *. (en.e_out_ev.(j + 1) -. en.e_out_ev.(j - 1))
             in
             let w = f0 *. de in
             match find_group bounds_ev e_out with
             | None -> ()
             | Some dst ->
               tmp.(dst) <- tmp.(dst) +. w;
               sum0 <- sum0 +. w;
               if lang = 1
               then
                 for l = 1 to min (max 0 max_l) (Array.length bc - 1) do
                   tmp.((l * g) + dst) <- tmp.((l * g) + dst) +. (bc.(l) *. de)
                 done
           done;
           if sum0 > 0.0
           then (
             let scale = weight /. sum0 in
             for l = 0 to n_l - 1 do
               let off = l * g in
               for dst = 0 to g - 1 do
                 out.(l).(dst) <- out.(l).(dst) +. (tmp.(off + dst) *. scale)
               done
             done))
       in
       accum_entry entries.(lo) ~weight:(mult *. (1.0 -. frac));
       if hi <> lo && frac > 0.0 then accum_entry entries.(hi) ~weight:(mult *. frac)
     | _ ->
       (match find_group bounds_ev e_in_ev with
        | Some dst -> out.(0).(dst) <- mult
        | None -> ()));
    out
;;
