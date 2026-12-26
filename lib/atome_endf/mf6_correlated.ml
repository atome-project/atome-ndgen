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

let gl2_a = 0.5 *. (1.0 -. 0.57735026918962576)
let gl2_b = 0.5 *. (1.0 +. 0.57735026918962576)

let gl4_x : float iarray =
  [: -0.86113631159405257
   ; -0.33998104358485626
   ; 0.33998104358485626
   ; 0.86113631159405257
  :]
;;

let gl4_w : float iarray =
  [: 0.34785484513745386; 0.65214515486254614; 0.65214515486254614; 0.34785484513745386 :]
;;

let legendre_p (l : int) (mu : float) : float =
  if l <= 0
  then 1.0
  else if l = 1
  then mu
  else (
    let mutable p0 = 1.0 in
    let mutable p1 = mu in
    for k = 2 to l do
      let pk =
        ((float_of_int ((2 * k) - 1) *. mu *. p1) -. (float_of_int (k - 1) *. p0))
        /. float_of_int k
      in
      p0 <- p1;
      p1 <- pk
    done;
    p1)
;;

(** Semi-empirical neutron separation energy [S_n] (MeV) for ENDF-6 §6.2.3.2 Kalbach-Mann
    slope systematics. *)
let kalbach_sep_energy_n ~(z : float) ~(a : float) : float =
  if a <= 1.0
  then 0.0
  else (
    let ac = a +. 1.0 in
    let zc = z in
    let na = a -. z in
    let nc = ac -. zc in
    let ac_13 = ac ** (1.0 /. 3.0) in
    let a_13 = a ** (1.0 /. 3.0) in
    let ac_23 = ac_13 *. ac_13 in
    let a_23 = a_13 *. a_13 in
    let ac_43 = ac_23 *. ac_23 in
    let a_43 = a_23 *. a_23 in
    let d_nc_zc = nc -. zc in
    let d_na_z = na -. z in
    (15.68 *. (ac -. a))
    -. (28.07 *. ((d_nc_zc *. d_nc_zc /. ac) -. (d_na_z *. d_na_z /. a)))
    -. (18.56 *. (ac_23 -. a_23))
    +. (33.22 *. ((d_nc_zc *. d_nc_zc /. ac_43) -. (d_na_z *. d_na_z /. a_43)))
    -. (0.717 *. ((zc *. zc /. ac_13) -. (z *. z /. a_13)))
    +. (1.211 *. ((zc *. zc /. ac) -. (z *. z /. a))))
;;

(** ENDF-6 §6.2.3.2 Kalbach-Mann angular slope parameter [a(e_in, e_out)]. *)
let kalbach_slope_a ~(e_in_ev : float) ~(e_out_ev : float) ~(z : float) ~(a : float)
  : float
  =
  let sa = Float.max 0.0 (kalbach_sep_energy_n ~z ~a) in
  let ea = (e_in_ev *. 1e-6 *. (a /. (a +. 1.0))) +. sa in
  let eb = (e_out_ev *. 1e-6) +. sa in
  if ea <= 0.0 || eb <= 0.0
  then 0.0
  else (
    let r1 = Float.min ea 130.0 in
    let r3 = Float.min ea 41.0 in
    let x1 = r1 *. eb /. ea in
    let x3 = r3 *. eb /. ea in
    (0.04 *. x1) +. (1.8e-6 *. x1 *. x1 *. x1) +. (6.7e-7 *. 0.5 *. x3 *. x3 *. x3 *. x3))
;;

(** Analytic Legendre moments [M_l = integral_{-1}^1 P_l(mu) f_KM(mu) dmu] for
    Kalbach-Mann ([LANG=2]) angular distributions, written into preallocated [out]. *)
let kalbach_moments_into ~(out : float array) ~(a : float) ~(r : float) ~(max_l : int) =
  let n_l = Array.length out in
  if n_l > 0 then out.(0) <- 1.0;
  if max_l >= 1 && n_l >= 2
  then (
    let r1, r2, r3 =
      if a <= 1e-6
      then a /. 3.0, a *. a /. 15.0, a *. a *. a /. 105.0
      else if a < 1e-2
      then (
        let a2 = a *. a in
        ( a /. 3.0 *. (1.0 -. (a2 /. 15.0) +. (2.0 *. a2 *. a2 /. 315.0))
        , a2 /. 15.0 *. (1.0 -. (2.0 *. a2 /. 21.0))
        , a *. a2 /. 105.0 *. (1.0 -. (a2 /. 9.0)) ))
      else (
        let coth = if a < 30.0 then cosh a /. sinh a else 1.0 in
        let inv_a = 1.0 /. a in
        let v1 = coth -. inv_a in
        let v2 = 1.0 -. (3.0 *. inv_a *. v1) in
        let v3 = v1 -. (5.0 *. inv_a *. v2) in
        v1, v2, v3)
    in
    out.(1) <- r *. r1;
    if max_l >= 2 && n_l >= 3 then out.(2) <- r2;
    if max_l >= 3 && n_l >= 4 then out.(3) <- r *. r3;
    if max_l >= 4 && a > 1e-2
    then (
      let inv_a = 1.0 /. a in
      let mutable r_prev2 = r2 in
      let mutable r_prev1 = r3 in
      for l = 4 to min max_l (n_l - 1) do
        let rl = r_prev2 -. (float_of_int ((2 * l) - 1) *. inv_a *. r_prev1) in
        out.(l) <- (if l land 1 = 1 then r *. rl else rl);
        r_prev2 <- r_prev1;
        r_prev1 <- rl
      done))
;;

(** Overflow-safe Kalbach-Mann angular PDF [f_KM(mu)] normalized on [[-1, 1]]. *)
let kalbach_pdf ~(a : float) ~(r : float) ~(mu : float) : float =
  if a <= 1e-4
  then
    0.5
    *. (1.0 +. (r *. a *. mu) +. (0.5 *. a *. a *. mu *. mu))
    /. (1.0 +. (a *. a /. 6.0))
  else if a > 20.0
  then
    0.5
    *. a
    *. (((1.0 +. r) *. exp (a *. (mu -. 1.0))) +. ((1.0 -. r) *. exp (-.a *. (mu +. 1.0))))
  else 0.5 *. a /. sinh a *. (cosh (a *. mu) +. (r *. sinh (a *. mu)))
;;

let transfer_moments
  ?(za = 0)
  ?(awr = 0.0)
  (sec : mf6_section)
  ~(e_in_ev : float)
  ~(bounds_ev : float array)
  ~(max_l : int)
  : float array array
  =
  let g = max 0 (Array.length bounds_ev - 1) in
  let out = Array.init (max 0 max_l + 1) (fun _ -> Array.make g 0.0) in
  let z_f, a_f =
    if za > 0
    then (
      let a_int = za mod 1000 in
      let a_val =
        if a_int > 0
        then float_of_int a_int
        else if awr > 0.0
        then Float.round awr
        else 0.0
      in
      float_of_int (za / 1000), a_val)
    else if awr > 0.0
    then 0.45 *. awr, awr
    else 0.0, 0.0
  in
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
     | Continuum_law1 { lang; lep; entries } when Array.length entries > 0 ->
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
       let mom_buf = Array.make n_l 0.0 in
       let accum_entry
         ~e_query
         ~(ub_map : (float * float) option)
         (en : cont_energy_entry)
         ~weight
         =
         if weight > 0.0
         then (
           Array.fill tmp 0 (n_l * g) 0.0;
           let nep = Array.length en.e_out_ev in
           let mutable sum0 = 0.0 in
           let add_point_cm ~e_in_ev ~e_out ~w ~r ~a_km =
             let v_cm = sqrt (Float.max 0.0 e_in_ev) /. (awr +. 1.0) in
             let v_out = sqrt (Float.max 0.0 e_out) in
             let mutable s_loc = 0.0 in
             for im = 0 to 3 do
               let mu_cm = Iarray.get gl4_x im in
               let w_mu = Iarray.get gl4_w im in
               let p_mu = kalbach_pdf ~a:a_km ~r ~mu:mu_cm in
               let e_lab =
                 Float.max 0.0 (e_out +. (v_cm *. v_cm) +. (2.0 *. mu_cm *. v_out *. v_cm))
               in
               let mu_lab =
                 if e_lab > 0.0
                 then
                   Float.max
                     (-1.0)
                     (Float.min 1.0 (((v_out *. mu_cm) +. v_cm) /. sqrt e_lab))
                 else 0.0
               in
               let w_pt = w *. w_mu *. p_mu in
               match find_group bounds_ev e_lab with
               | None -> ()
               | Some dst ->
                 tmp.(dst) <- tmp.(dst) +. w_pt;
                 s_loc <- s_loc +. w_pt;
                 for l = 1 to max_l do
                   tmp.((l * g) + dst)
                   <- tmp.((l * g) + dst) +. (w_pt *. legendre_p l mu_lab)
                 done
             done;
             s_loc
           in
           let km_r_of bc =
             if Array.length bc >= 2 then Float.max 0.0 (Float.min 1.0 bc.(1)) else 0.0
           in
           let km_a_of ~e_out bc =
             if Array.length bc >= 3 && bc.(2) > 0.0
             then bc.(2)
             else if a_f > 0.0
             then kalbach_slope_a ~e_in_ev:e_query ~e_out_ev:e_out ~z:z_f ~a:a_f
             else 0.0
           in
           let is_cm_km = lang = 2 && (not sec.frame_lab) && awr > 0.0 in
           let is_hist = lep = 1 in
           let nd_start = min nep (max 0 en.nd) in
           (* 1. Discrete lines (ENDF-6 MF=6 LAW=1 ND > 0): probabilities directly. *)
           for j = 0 to nd_start - 1 do
             let e_out = en.e_out_ev.(j) in
             let bc = en.b_coeffs.(j) in
             let w = if Array.length bc > 0 then Float.max 0.0 bc.(0) else 0.0 in
             if w > 0.0
             then
               if lang = 2
               then (
                 let r = km_r_of bc in
                 let a_km = km_a_of ~e_out bc in
                 if is_cm_km
                 then sum0 <- sum0 +. add_point_cm ~e_in_ev:e_query ~e_out ~w ~r ~a_km
                 else (
                   match find_group bounds_ev e_out with
                   | None -> ()
                   | Some dst ->
                     tmp.(dst) <- tmp.(dst) +. w;
                     sum0 <- sum0 +. w;
                     if max_l >= 1
                     then (
                       kalbach_moments_into ~out:mom_buf ~a:a_km ~r ~max_l;
                       for l = 1 to max_l do
                         tmp.((l * g) + dst) <- tmp.((l * g) + dst) +. (w *. mom_buf.(l))
                       done)))
               else (
                 match find_group bounds_ev e_out with
                 | None -> ()
                 | Some dst ->
                   tmp.(dst) <- tmp.(dst) +. w;
                   sum0 <- sum0 +. w;
                   if lang = 1
                   then
                     for l = 1 to min (max 0 max_l) (Array.length bc - 1) do
                       tmp.((l * g) + dst) <- tmp.((l * g) + dst) +. bc.(l)
                     done)
           done;
           (* 2. Continuum segments [e_out.(j), e_out.(j+1)] split at group bounds. *)
           let n_cont = nep - nd_start in
           if n_cont = 1
           then (
             let j = nd_start in
             let e_out = en.e_out_ev.(j) in
             let bc = en.b_coeffs.(j) in
             let w = if Array.length bc > 0 then Float.max 0.0 bc.(0) else 0.0 in
             if w > 0.0
             then
               if lang = 2
               then (
                 let r = km_r_of bc in
                 let a_km = km_a_of ~e_out bc in
                 if is_cm_km
                 then sum0 <- sum0 +. add_point_cm ~e_in_ev:e_query ~e_out ~w ~r ~a_km
                 else (
                   match find_group bounds_ev e_out with
                   | None -> ()
                   | Some dst ->
                     tmp.(dst) <- tmp.(dst) +. w;
                     sum0 <- sum0 +. w;
                     if max_l >= 1
                     then (
                       kalbach_moments_into ~out:mom_buf ~a:a_km ~r ~max_l;
                       for l = 1 to max_l do
                         tmp.((l * g) + dst) <- tmp.((l * g) + dst) +. (w *. mom_buf.(l))
                       done)))
               else (
                 match find_group bounds_ev e_out with
                 | None -> ()
                 | Some dst ->
                   tmp.(dst) <- tmp.(dst) +. w;
                   sum0 <- sum0 +. w;
                   if lang = 1
                   then
                     for l = 1 to min (max 0 max_l) (Array.length bc - 1) do
                       tmp.((l * g) + dst) <- tmp.((l * g) + dst) +. bc.(l)
                     done))
           else if n_cont >= 2
           then (
             let a_src = en.e_out_ev.(nd_start) in
             let b_src = en.e_out_ev.(nep - 1) in
             let d_src = b_src -. a_src in
             let a_dst, scale_e, scale_f =
               match ub_map with
               | Some (ad, bd) when d_src > 0.0 && bd > ad ->
                 ad, (bd -. ad) /. d_src, d_src /. (bd -. ad)
               | _ -> a_src, 1.0, 1.0
             in
             let mutable b_cur = g - 1 in
             for j = nd_start to nep - 2 do
               let e0 = a_dst +. ((en.e_out_ev.(j) -. a_src) *. scale_e) in
               let e1 = a_dst +. ((en.e_out_ev.(j + 1) -. a_src) *. scale_e) in
               if e1 > e0
               then (
                 let bc0 = en.b_coeffs.(j) in
                 let bc1 = en.b_coeffs.(j + 1) in
                 let len0 = Array.length bc0 in
                 let len1 = Array.length bc1 in
                 let f0_0 = if len0 > 0 then Float.max 0.0 bc0.(0) else 0.0 in
                 let f0_1 = if len1 > 0 then Float.max 0.0 bc1.(0) else 0.0 in
                 let inv_de = 1.0 /. (e1 -. e0) in
                 let sa_start = Float.max e0 bounds_ev.(g) in
                 let sb_end = Float.min e1 bounds_ev.(0) in
                 if sb_end > sa_start
                 then (
                   while b_cur > 0 && bounds_ev.(b_cur) <= sa_start do
                     b_cur <- b_cur - 1
                   done;
                   let mutable sa = sa_start in
                   let mutable bi = b_cur in
                   while sa < sb_end do
                     let sb =
                       if bi >= 0
                          && bi < g
                          && bounds_ev.(bi) > sa
                          && bounds_ev.(bi) < sb_end
                       then bounds_ev.(bi)
                       else sb_end
                     in
                     if sb > sa
                     then
                       if is_cm_km
                       then (
                         let step = 0.25 *. Float.max 1.0e4 sa in
                         let span = sb -. sa in
                         let n_sub =
                           if span > step
                           then min 4 (max 1 (int_of_float (ceil (span /. step))))
                           else 1
                         in
                         let h_sub = span /. float_of_int n_sub in
                         let r0 = km_r_of bc0 in
                         let r1 = km_r_of bc1 in
                         let has_a0 = len0 >= 3 && bc0.(2) > 0.0 in
                         let has_a1 = len1 >= 3 && bc1.(2) > 0.0 in
                         for s_i = 0 to n_sub - 1 do
                           let u0 = sa +. (float_of_int s_i *. h_sub) in
                           let u1 = if s_i = n_sub - 1 then sb else u0 +. h_sub in
                           let du = u1 -. u0 in
                           if du > 0.0
                           then (
                             let wq = 0.5 *. du in
                             for q = 0 to 1 do
                               let e_q = u0 +. ((if q = 0 then gl2_a else gl2_b) *. du) in
                               let t = if is_hist then 0.0 else (e_q -. e0) *. inv_de in
                               let f_q = f0_0 +. (t *. (f0_1 -. f0_0)) in
                               let w_q = wq *. f_q *. scale_f in
                               if w_q > 0.0
                               then (
                                 let r_q = r0 +. (t *. (r1 -. r0)) in
                                 let a_q =
                                   if has_a0 && has_a1
                                   then bc0.(2) +. (t *. (bc1.(2) -. bc0.(2)))
                                   else if has_a0 && is_hist
                                   then bc0.(2)
                                   else if a_f > 0.0
                                   then
                                     kalbach_slope_a
                                       ~e_in_ev:e_query
                                       ~e_out_ev:e_q
                                       ~z:z_f
                                       ~a:a_f
                                   else 0.0
                                 in
                                 sum0
                                 <- sum0
                                    +. add_point_cm
                                         ~e_in_ev:e_query
                                         ~e_out:e_q
                                         ~w:w_q
                                         ~r:r_q
                                         ~a_km:a_q)
                             done)
                         done)
                       else (
                         let em = 0.5 *. (sa +. sb) in
                         match find_group bounds_ev em with
                         | None -> ()
                         | Some dst ->
                           let ta = if is_hist then 0.0 else (sa -. e0) *. inv_de in
                           let tb = if is_hist then 0.0 else (sb -. e0) *. inv_de in
                           let fa = f0_0 +. (ta *. (f0_1 -. f0_0)) in
                           let fb = f0_0 +. (tb *. (f0_1 -. f0_0)) in
                           let d_seg = sb -. sa in
                           let w_seg = 0.5 *. (fa +. fb) *. scale_f *. d_seg in
                           if w_seg > 0.0
                           then (
                             tmp.(dst) <- tmp.(dst) +. w_seg;
                             sum0 <- sum0 +. w_seg;
                             if lang = 2 && max_l >= 1
                             then (
                               let tm = if is_hist then 0.0 else (em -. e0) *. inv_de in
                               let r0 = km_r_of bc0 in
                               let r1 = km_r_of bc1 in
                               let r_m = r0 +. (tm *. (r1 -. r0)) in
                               let a_m =
                                 if len0 >= 3
                                    && bc0.(2) > 0.0
                                    && len1 >= 3
                                    && bc1.(2) > 0.0
                                 then bc0.(2) +. (tm *. (bc1.(2) -. bc0.(2)))
                                 else if len0 >= 3 && bc0.(2) > 0.0 && is_hist
                                 then bc0.(2)
                                 else if a_f > 0.0
                                 then
                                   kalbach_slope_a
                                     ~e_in_ev:e_query
                                     ~e_out_ev:em
                                     ~z:z_f
                                     ~a:a_f
                                 else 0.0
                               in
                               kalbach_moments_into ~out:mom_buf ~a:a_m ~r:r_m ~max_l;
                               for l = 1 to max_l do
                                 tmp.((l * g) + dst)
                                 <- tmp.((l * g) + dst) +. (w_seg *. mom_buf.(l))
                               done)
                             else if lang = 1
                             then (
                               let l_hi = min (max 0 max_l) (max len0 len1 - 1) in
                               for l = 1 to l_hi do
                                 let b0 = if l < len0 then bc0.(l) else 0.0 in
                                 let b1 = if l < len1 then bc1.(l) else 0.0 in
                                 let ba = b0 +. (ta *. (b1 -. b0)) in
                                 let bb = b0 +. (tb *. (b1 -. b0)) in
                                 tmp.((l * g) + dst)
                                 <- tmp.((l * g) + dst)
                                    +. (0.5 *. (ba +. bb) *. scale_f *. d_seg)
                               done)));
                     sa <- sb;
                     if bi >= 0 && bi < g && bounds_ev.(bi) <= sb then bi <- bi - 1
                   done))
             done);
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
       if lo = hi || frac <= 0.0
       then accum_entry ~e_query:e_in_ev ~ub_map:None entries.(lo) ~weight:mult
       else (
         let e_lo = entries.(lo) in
         let e_hi = entries.(hi) in
         let nep0 = Array.length e_lo.e_out_ev in
         let nd0 = min nep0 (max 0 e_lo.nd) in
         let n_cont0 = nep0 - nd0 in
         let nep1 = Array.length e_hi.e_out_ev in
         let nd1 = min nep1 (max 0 e_hi.nd) in
         let n_cont1 = nep1 - nd1 in
         if n_cont0 >= 2 && n_cont1 >= 2
         then (
           let a0 = e_lo.e_out_ev.(nd0) in
           let b0 = e_lo.e_out_ev.(nep0 - 1) in
           let d0 = b0 -. a0 in
           let a1 = e_hi.e_out_ev.(nd1) in
           let b1 = e_hi.e_out_ev.(nep1 - 1) in
           let d1 = b1 -. a1 in
           if d0 > 0.0 && d1 > 0.0
           then (
             (* ENDF-6 §6.2.3.1 unit-base interpolation *)
             let a_dst = a0 +. (frac *. (a1 -. a0)) in
             let b_dst = b0 +. (frac *. (b1 -. b0)) in
             let ub = Some (a_dst, b_dst) in
             accum_entry ~e_query:e_in_ev ~ub_map:ub e_lo ~weight:(mult *. (1.0 -. frac));
             accum_entry ~e_query:e_in_ev ~ub_map:ub e_hi ~weight:(mult *. frac))
           else (
             accum_entry ~e_query:e_in_ev ~ub_map:None e_lo ~weight:(mult *. (1.0 -. frac));
             accum_entry ~e_query:e_in_ev ~ub_map:None e_hi ~weight:(mult *. frac)))
         else if n_cont0 = 1 && n_cont1 >= 2
         then (
           let a0 = e_lo.e_out_ev.(nd0) in
           let a1 = e_hi.e_out_ev.(nd1) in
           let b1 = e_hi.e_out_ev.(nep1 - 1) in
           if b1 -. a1 > 0.0
           then (
             let a_dst = a0 +. (frac *. (a1 -. a0)) in
             let b_dst = a0 +. (frac *. (b1 -. a0)) in
             accum_entry ~e_query:e_in_ev ~ub_map:(Some (a_dst, b_dst)) e_hi ~weight:mult)
           else (
             accum_entry ~e_query:e_in_ev ~ub_map:None e_lo ~weight:(mult *. (1.0 -. frac));
             accum_entry ~e_query:e_in_ev ~ub_map:None e_hi ~weight:(mult *. frac)))
         else (
           accum_entry ~e_query:e_in_ev ~ub_map:None e_lo ~weight:(mult *. (1.0 -. frac));
           accum_entry ~e_query:e_in_ev ~ub_map:None e_hi ~weight:(mult *. frac)))
     | _ ->
       (match find_group bounds_ev e_in_ev with
        | Some dst -> out.(0).(dst) <- mult
        | None -> ()));
    out
;;
