(* SPDX-License-Identifier: MIT *)

module E = Atome_error.Mf456

(* - types section - *)

type energy_law =
  | Tabulated_lf1 of Endf_tab.tab2
  | General_evap_lf5 of
      { u : float
      ; theta : Endf_tab.tab1
      ; g : Endf_tab.tab1
      }
  | Maxwellian_lf7 of
      { u : float
      ; theta : Endf_tab.tab1
      }
  | Evaporation_lf9 of
      { u : float
      ; theta : Endf_tab.tab1
      }
  | Watt_lf11 of
      { u : float
      ; a : Endf_tab.tab1
      ; b : Endf_tab.tab1
      }
  | Madland_nix_lf12 of
      { efl : float
      ; efh : float
      ; tm : Endf_tab.tab1
      }

type subsection =
  { lf : int
  ; p_e : Endf_tab.tab1
  ; law : energy_law
  }

type mf5_section =
  { mt : int
  ; subsections : subsection array
  }

(* - internal helpers section - *)

let[@cold] err_endf e : ('a, E.t) result = Error (E.Endf_error e)
let[@cold] err_tab e : ('a, E.t) result = Error (E.Endf_tab_error e)
let inv_sqrt_pi = 1.0 /. sqrt (4.0 *. atan 1.0)
let two_inv_sqrt_pi = 2.0 *. inv_sqrt_pi

let eval_tab1_or_clamp (t : Endf_tab.tab1) x =
  let n = Array.length t.x in
  if n = 0
  then 0.0
  else if x <= t.x.(0)
  then t.y.(0)
  else if x >= t.x.(n - 1)
  then t.y.(n - 1)
  else (
    match Endf_tab.eval_tab1 t x with
    | Ok v -> v
    | Error _ -> 0.0)
;;

let find_group (bounds_ev : float array) (e : float) : int option =
  let g = Array.length bounds_ev - 1 in
  if g <= 0 || e > bounds_ev.(0) || e < bounds_ev.(g)
  then None
  else if e = bounds_ev.(g)
  then Some (g - 1)
  else (
    let mutable lo = 0 in
    let mutable hi = g in
    while hi - lo > 1 do
      let mid = (lo + hi) lsr 1 in
      if bounds_ev.(mid) >= e then lo <- mid else hi <- mid
    done;
    Some lo)
;;

let gl2_a = 0.5 *. (1.0 -. 0.57735026918962576)
let gl2_b = 0.5 *. (1.0 +. 0.57735026918962576)

let law_for_z_bracket (regions : Endf_tab.interp_region array) (lo : int)
  : Endf_tab.interp_law
  =
  let right_knot_1based = lo + 2 in
  let n_reg = Array.length regions in
  let mutable r = 0 in
  let mutable law = Endf_tab.Lin_lin in
  while r < n_reg do
    if regions.(r).nbt >= right_knot_1based
    then (
      law <- regions.(r).law;
      r <- n_reg)
    else r <- r + 1
  done;
  law
;;

let eval_tab2_clamped (tab2 : Endf_tab.tab2) ~e_in ~e_out =
  let eval_child_zero_outside (t : Endf_tab.tab1) x =
    let nx = Array.length t.x in
    if nx = 0 || x < t.x.(0) || x > t.x.(nx - 1)
    then 0.0
    else (
      match Endf_tab.eval_tab1 t x with
      | Ok v -> Float.max 0.0 v
      | Error _ -> 0.0)
  in
  let nz = Array.length tab2.z in
  if nz = 0
  then 0.0
  else if nz = 1 || e_in <= tab2.z.(0)
  then eval_child_zero_outside tab2.tables.(0) e_out
  else if e_in >= tab2.z.(nz - 1)
  then eval_child_zero_outside tab2.tables.(nz - 1) e_out
  else (
    match Endf_tab.find_bracket tab2.z e_in with
    | None -> 0.0
    | Some lo ->
      let z0 = tab2.z.(lo) in
      let z1 = tab2.z.(lo + 1) in
      let t0 = tab2.tables.(lo) in
      let t1 = tab2.tables.(lo + 1) in
      let law = law_for_z_bracket tab2.regions lo in
      (match law with
       | Endf_tab.Histogram -> eval_child_zero_outside t0 e_out
       | _ ->
         let raw_frac =
           match law with
           | (Endf_tab.Lin_log | Endf_tab.Log_log) when e_in > 0.0 && z0 > 0.0 && z1 > z0
             -> log (e_in /. z0) /. log (z1 /. z0)
           | _ -> if z1 > z0 then (e_in -. z0) /. (z1 -. z0) else 0.0
         in
         let frac = Float.max 0.0 (Float.min 1.0 raw_frac) in
         let n0 = Array.length t0.x in
         let n1 = Array.length t1.x in
         if n0 = 0 || n1 = 0
         then 0.0
         else (
           let a0 = t0.x.(0) in
           let b0 = t0.x.(n0 - 1) in
           let d0 = b0 -. a0 in
           let a1 = t1.x.(0) in
           let b1 = t1.x.(n1 - 1) in
           let d1 = b1 -. a1 in
           if d0 > 0.0 && d1 > 0.0
           then (
             (* ENDF-6 §5.2.1 unit-base interpolation *)
             let a_e = a0 +. (frac *. (a1 -. a0)) in
             let b_e = b0 +. (frac *. (b1 -. b0)) in
             let d_e = b_e -. a_e in
             if e_out < a_e || e_out > b_e || d_e <= 0.0
             then 0.0
             else (
               let u = (e_out -. a_e) /. d_e in
               let e0 = a0 +. (u *. d0) in
               let e1 = a1 +. (u *. d1) in
               let g0 = d0 *. eval_child_zero_outside t0 e0 in
               let g1 = d1 *. eval_child_zero_outside t1 e1 in
               let g_u =
                 match law with
                 | (Endf_tab.Log_lin | Endf_tab.Log_log) when g0 > 0.0 && g1 > 0.0 ->
                   g0 *. exp (frac *. log (g1 /. g0))
                 | _ -> g0 +. (frac *. (g1 -. g0))
               in
               Float.max 0.0 (g_u /. d_e)))
           else (
             let y0 = eval_child_zero_outside t0 e_out in
             let y1 = eval_child_zero_outside t1 e_out in
             let res =
               match law with
               | (Endf_tab.Log_lin | Endf_tab.Log_log) when y0 > 0.0 && y1 > 0.0 ->
                 y0 *. exp (frac *. log (y1 /. y0))
               | _ -> y0 +. (frac *. (y1 -. y0))
             in
             Float.max 0.0 res))))
;;

let accum_tab1_mapped
  ~(tmp : float array)
  ~(out : float array)
  ~(bounds_ev : float array)
  ~(weight : float)
  ~(a_dst : float)
  ~(b_dst : float)
  (t : Endf_tab.tab1)
  =
  let g = Array.length bounds_ev - 1 in
  let n = Array.length t.x in
  if n = 0 || g <= 0 || weight <= 0.0
  then ()
  else (
    let a0 = t.x.(0) in
    let b0 = t.x.(n - 1) in
    let d0 = b0 -. a0 in
    let d_dst = b_dst -. a_dst in
    if n = 1 || d0 <= 0.0 || d_dst <= 0.0
    then (
      match find_group bounds_ev (0.5 *. (a_dst +. b_dst)) with
      | Some dst -> out.(dst) <- out.(dst) +. weight
      | None -> ())
    else (
      let scale_e = d_dst /. d0 in
      let scale_y = d0 /. d_dst in
      Array.fill tmp 0 g 0.0;
      let mutable sum_t = 0.0 in
      let mutable b_cur = g - 1 in
      let eval_raw x =
        match Endf_tab.eval_tab1 t x with
        | Ok v -> Float.max 0.0 v
        | Error _ -> 0.0
      in
      for j = 0 to n - 2 do
        let x0 = t.x.(j) in
        let x1 = t.x.(j + 1) in
        if x1 > x0
        then (
          let y0 = Float.max 0.0 t.y.(j) in
          let y1 = Float.max 0.0 t.y.(j + 1) in
          let e0 = a_dst +. ((x0 -. a0) *. scale_e) in
          let e1 = a_dst +. ((x1 -. a0) *. scale_e) in
          let sa_start = Float.max e0 bounds_ev.(g) in
          let sb_end = Float.min e1 bounds_ev.(0) in
          if sb_end > sa_start
          then (
            let law = law_for_z_bracket t.regions j in
            let inv_de = 1.0 /. (e1 -. e0) in
            while b_cur > 0 && bounds_ev.(b_cur) <= sa_start do
              b_cur <- b_cur - 1
            done;
            let mutable sa = sa_start in
            let mutable bi = b_cur in
            while sa < sb_end do
              let sb =
                if bi >= 0 && bi < g && bounds_ev.(bi) > sa && bounds_ev.(bi) < sb_end
                then bounds_ev.(bi)
                else sb_end
              in
              if sb > sa
              then (
                let em = 0.5 *. (sa +. sb) in
                match find_group bounds_ev em with
                | None -> ()
                | Some dst ->
                  let d_seg = sb -. sa in
                  let v =
                    match law with
                    | Endf_tab.Histogram -> y0 *. scale_y *. d_seg
                    | Endf_tab.Lin_lin ->
                      let ta = (sa -. e0) *. inv_de in
                      let tb = (sb -. e0) *. inv_de in
                      let ya = y0 +. (ta *. (y1 -. y0)) in
                      let yb = y0 +. (tb *. (y1 -. y0)) in
                      0.5 *. (ya +. yb) *. scale_y *. d_seg
                    | Endf_tab.Lin_log | Endf_tab.Log_lin | Endf_tab.Log_log ->
                      let u0 = a0 +. ((sa -. a_dst) /. scale_e) in
                      let u1 = a0 +. ((sb -. a_dst) /. scale_e) in
                      let du = u1 -. u0 in
                      let ua = u0 +. (gl2_a *. du) in
                      let ub = u0 +. (gl2_b *. du) in
                      0.5 *. du *. (eval_raw ua +. eval_raw ub)
                  in
                  if v > 0.0
                  then (
                    tmp.(dst) <- tmp.(dst) +. v;
                    sum_t <- sum_t +. v));
              sa <- sb;
              if bi >= 0 && bi < g && bounds_ev.(bi) <= sb then bi <- bi - 1
            done))
      done;
      if sum_t > 0.0
      then (
        let scale = weight /. sum_t in
        for dst = 0 to g - 1 do
          out.(dst) <- out.(dst) +. (tmp.(dst) *. scale)
        done)))
;;

let erfc_pos (x : float) : float =
  let t = 1.0 /. (1.0 +. (0.3275911 *. x)) in
  let poly =
    t
    *. (0.254829592
        +. (t
            *. (-0.284496736
                +. (t *. (1.421413741 +. (t *. (-1.453152027 +. (t *. 1.061405429))))))))
  in
  poly *. exp (-.(x *. x))
;;

(** Computes [u^(3/2) * E_1(u)] without overflow/underflow via Abramowitz & Stegun
    §§5.1.53, 5.1.56. *)
let u32_e1 (u : float) : float =
  if u <= 1e-15 || u > 700.0
  then 0.0
  else if u <= 1.0
  then (
    let e1 =
      -.log u
      -. 0.57721566
      +. (u
          *. (0.99999193
              +. (u
                  *. (-0.24991055
                      +. (u *. (0.05519968 +. (u *. (-0.00976004 +. (u *. 0.00107857)))))
                     ))))
    in
    u *. sqrt u *. e1)
  else (
    let num =
      0.2677737343
      +. (u *. (8.6347608925 +. (u *. (18.0590169730 +. (u *. (8.5733287401 +. u))))))
    in
    let den =
      3.9584969228
      +. (u *. (21.0996530827 +. (u *. (25.6329561486 +. (u *. (9.5733223454 +. u))))))
    in
    sqrt u *. exp (-.u) *. (num /. den))
;;

let eval_law (law : energy_law) ~e_in ~e_out =
  if e_out < 0.0
  then 0.0
  else (
    match law with
    | Tabulated_lf1 tab2 -> eval_tab2_clamped tab2 ~e_in ~e_out
    | General_evap_lf5 { u; theta; g } ->
      let th = eval_tab1_or_clamp theta e_in in
      if th <= 0.0 || e_out > e_in -. u
      then 0.0
      else Float.max 0.0 (eval_tab1_or_clamp g (e_out /. th) /. th)
    | Maxwellian_lf7 { u; theta } ->
      let th = eval_tab1_or_clamp theta e_in in
      let emax = e_in -. u in
      if th <= 0.0 || (emax > 0.0 && e_out > emax)
      then 0.0
      else (
        let norm = two_inv_sqrt_pi /. (th *. sqrt th) in
        norm *. sqrt e_out *. exp (-.e_out /. th))
    | Evaporation_lf9 { u; theta } ->
      let th = eval_tab1_or_clamp theta e_in in
      let emax = e_in -. u in
      if th <= 0.0 || e_out > emax then 0.0 else e_out /. (th *. th) *. exp (-.e_out /. th)
    | Watt_lf11 { u; a; b } ->
      let av = eval_tab1_or_clamp a e_in in
      let bv = eval_tab1_or_clamp b e_in in
      let emax = e_in -. u in
      if av <= 0.0 || bv <= 0.0 || (emax > 0.0 && e_out > emax)
      then 0.0
      else (
        let norm =
          two_inv_sqrt_pi /. (av *. sqrt (av *. bv)) *. exp (-0.25 *. av *. bv)
        in
        norm *. exp (-.e_out /. av) *. sinh (sqrt (bv *. e_out)))
    | Madland_nix_lf12 { efl; efh; tm } ->
      let t = eval_tab1_or_clamp tm e_in in
      if t <= 0.0
      then 0.0
      else (
        let sqrt_eo = sqrt e_out in
        let sqrt_t = sqrt t in
        let sqrt_inv_t = 1.0 /. sqrt_t in
        let sqrt_pi_half = 0.88622692545275801 in
        let g ef =
          let a = sqrt ef in
          if a <= 0.0
          then 0.0
          else (
            let s1 = abs_float (sqrt_eo -. a) *. sqrt_inv_t in
            let s2 = (sqrt_eo +. a) *. sqrt_inv_t in
            let u1 = s1 *. s1 in
            let u2 = s2 *. s2 in
            let e_term = u32_e1 u2 -. u32_e1 u1 in
            let g_term =
              (sqrt_pi_half *. (erfc_pos s1 -. erfc_pos s2))
              +. (s1 *. exp (-.u1))
              -. (s2 *. exp (-.u2))
            in
            Float.max 0.0 ((e_term +. g_term) /. (3.0 *. a *. sqrt_t)))
        in
        Float.max 0.0 (0.5 *. (g efl +. g efh))))
;;

(* - functions section - *)

let parse_tape (tape : Endf_record.tape) : (mf5_section list, E.t) result =
  let n = Endf_record.tape_length tape in
  let rec parse_subs nk cur_idx acc =
    if nk <= 0
    then Ok (Array.of_list (List.rev acc), cur_idx)
    else (
      match Endf_tab.parse_tab1_tape tape cur_idx with
      | Error e -> err_tab e
      | Ok (p_e, law_idx) ->
        let u = p_e.c1 in
        let lf = p_e.l2 in
        (match lf with
         | 1 ->
           (match Endf_tab.parse_tab2_tape tape law_idx with
            | Error e -> err_tab e
            | Ok (tab2, next_idx) ->
              parse_subs (nk - 1) next_idx ({ lf; p_e; law = Tabulated_lf1 tab2 } :: acc))
         | 5 ->
           (match Endf_tab.parse_tab1_tape tape law_idx with
            | Error e -> err_tab e
            | Ok (theta, g_idx) ->
              (match Endf_tab.parse_tab1_tape tape g_idx with
               | Error e -> err_tab e
               | Ok (g, next_idx) ->
                 parse_subs
                   (nk - 1)
                   next_idx
                   ({ lf; p_e; law = General_evap_lf5 { u; theta; g } } :: acc)))
         | 7 ->
           (match Endf_tab.parse_tab1_tape tape law_idx with
            | Error e -> err_tab e
            | Ok (theta, next_idx) ->
              parse_subs
                (nk - 1)
                next_idx
                ({ lf; p_e; law = Maxwellian_lf7 { u; theta } } :: acc))
         | 9 ->
           (match Endf_tab.parse_tab1_tape tape law_idx with
            | Error e -> err_tab e
            | Ok (theta, next_idx) ->
              parse_subs
                (nk - 1)
                next_idx
                ({ lf; p_e; law = Evaporation_lf9 { u; theta } } :: acc))
         | 11 ->
           (match Endf_tab.parse_tab1_tape tape law_idx with
            | Error e -> err_tab e
            | Ok (a, b_idx) ->
              (match Endf_tab.parse_tab1_tape tape b_idx with
               | Error e -> err_tab e
               | Ok (b, next_idx) ->
                 parse_subs
                   (nk - 1)
                   next_idx
                   ({ lf; p_e; law = Watt_lf11 { u; a; b } } :: acc)))
         | 12 ->
           (match Endf_tab.parse_tab1_tape tape law_idx with
            | Error e -> err_tab e
            | Ok (tm, next_idx) ->
              parse_subs
                (nk - 1)
                next_idx
                ({ lf; p_e; law = Madland_nix_lf12 { efl = tm.c1; efh = tm.c2; tm } }
                 :: acc))
         | _ -> Error (E.Unsupported_law { mf = 5; law = lf })))
  in
  let rec loop i acc =
    if i >= n
    then Ok (List.rev acc)
    else (
      let mf = tape.mf.(i) in
      let mt = tape.mt.(i) in
      if mf <> 5 || mt = 0
      then loop (i + 1) acc
      else (
        match Endf_record.parse_cont_tape tape i with
        | Error e -> err_endf e
        | Ok head ->
          let nk = head.n1 in
          (match parse_subs nk (i + 1) [] with
           | Error e -> Error e
           | Ok (subsections, next_idx) -> loop next_idx ({ mt; subsections } :: acc))))
  in
  loop 0 []
;;

let parse_string s =
  match Endf_record.read_tape s with
  | Error e -> err_endf e
  | Ok tape -> parse_tape tape
;;

let eval_spectrum (sec : mf5_section) ~(e_in_ev : float) ~(e_out_ev : float) : float =
  let mutable acc = 0.0 in
  for i = 0 to Array.length sec.subsections - 1 do
    let sub = sec.subsections.(i) in
    let w = eval_tab1_or_clamp sub.p_e e_in_ev in
    if w > 0.0 then acc <- acc +. (w *. eval_law sub.law ~e_in:e_in_ev ~e_out:e_out_ev)
  done;
  Float.max 0.0 acc
;;

let group_spectrum (sec : mf5_section) ~(e_in_ev : float) (bounds_ev : float array)
  : float array
  =
  let g = Array.length bounds_ev - 1 in
  if g <= 0
  then [||]
  else (
    let out = Array.make g 0.0 in
    let tmp = Array.make g 0.0 in
    let accum_quad (sub : subsection) =
      let w = eval_tab1_or_clamp sub.p_e e_in_ev in
      if w > 0.0
      then
        for grp = 0 to g - 1 do
          let e_hi = bounds_ev.(grp) in
          let e_lo = bounds_ev.(grp + 1) in
          let de = e_hi -. e_lo in
          if de > 0.0
          then (
            let nq =
              if e_lo > 0.0 && e_hi /. e_lo > 2.0
              then min 32 (max 16 (int_of_float (ceil (8.0 *. log (e_hi /. e_lo)))))
              else 16
            in
            let inv_nq = 1.0 /. float_of_int nq in
            let mutable acc = 0.0 in
            for q = 0 to nq - 1 do
              let e = e_lo +. ((float_of_int q +. 0.5) *. inv_nq *. de) in
              acc <- acc +. eval_law sub.law ~e_in:e_in_ev ~e_out:e
            done;
            out.(grp) <- out.(grp) +. (w *. acc *. inv_nq *. de))
        done
    in
    for i = 0 to Array.length sec.subsections - 1 do
      let sub = sec.subsections.(i) in
      let w = eval_tab1_or_clamp sub.p_e e_in_ev in
      if w > 0.0
      then (
        match sub.law with
        | Tabulated_lf1 tab2 ->
          let nz = Array.length tab2.z in
          if nz = 0
          then ()
          else if nz = 1 || e_in_ev <= tab2.z.(0)
          then (
            let t0 = tab2.tables.(0) in
            let n0 = Array.length t0.x in
            if n0 > 0
            then
              accum_tab1_mapped
                ~tmp
                ~out
                ~bounds_ev
                ~weight:w
                ~a_dst:t0.x.(0)
                ~b_dst:t0.x.(n0 - 1)
                t0)
          else if e_in_ev >= tab2.z.(nz - 1)
          then (
            let t1 = tab2.tables.(nz - 1) in
            let n1 = Array.length t1.x in
            if n1 > 0
            then
              accum_tab1_mapped
                ~tmp
                ~out
                ~bounds_ev
                ~weight:w
                ~a_dst:t1.x.(0)
                ~b_dst:t1.x.(n1 - 1)
                t1)
          else (
            match Endf_tab.find_bracket tab2.z e_in_ev with
            | None -> ()
            | Some lo ->
              let law = law_for_z_bracket tab2.regions lo in
              (match law with
               | Endf_tab.Histogram ->
                 let t0 = tab2.tables.(lo) in
                 let n0 = Array.length t0.x in
                 if n0 > 0
                 then
                   accum_tab1_mapped
                     ~tmp
                     ~out
                     ~bounds_ev
                     ~weight:w
                     ~a_dst:t0.x.(0)
                     ~b_dst:t0.x.(n0 - 1)
                     t0
               | Endf_tab.Log_lin | Endf_tab.Log_log -> accum_quad sub
               | Endf_tab.Lin_lin | Endf_tab.Lin_log ->
                 let z0 = tab2.z.(lo) in
                 let z1 = tab2.z.(lo + 1) in
                 let raw_frac =
                   match law with
                   | Endf_tab.Lin_log when e_in_ev > 0.0 && z0 > 0.0 && z1 > z0 ->
                     log (e_in_ev /. z0) /. log (z1 /. z0)
                   | _ -> if z1 > z0 then (e_in_ev -. z0) /. (z1 -. z0) else 0.0
                 in
                 let frac = Float.max 0.0 (Float.min 1.0 raw_frac) in
                 let t0 = tab2.tables.(lo) in
                 let t1 = tab2.tables.(lo + 1) in
                 let n0 = Array.length t0.x in
                 let n1 = Array.length t1.x in
                 if n0 > 0 && n1 > 0
                 then (
                   let a0 = t0.x.(0) in
                   let b0 = t0.x.(n0 - 1) in
                   let d0 = b0 -. a0 in
                   let a1 = t1.x.(0) in
                   let b1 = t1.x.(n1 - 1) in
                   let d1 = b1 -. a1 in
                   if d0 > 0.0 && d1 > 0.0
                   then (
                     let a_e = a0 +. (frac *. (a1 -. a0)) in
                     let b_e = b0 +. (frac *. (b1 -. b0)) in
                     accum_tab1_mapped
                       ~tmp
                       ~out
                       ~bounds_ev
                       ~weight:(w *. (1.0 -. frac))
                       ~a_dst:a_e
                       ~b_dst:b_e
                       t0;
                     accum_tab1_mapped
                       ~tmp
                       ~out
                       ~bounds_ev
                       ~weight:(w *. frac)
                       ~a_dst:a_e
                       ~b_dst:b_e
                       t1)
                   else if d0 <= 0.0 && d1 > 0.0
                   then (
                     let a_e = a0 +. (frac *. (a1 -. a0)) in
                     let b_e = b0 +. (frac *. (b1 -. b0)) in
                     accum_tab1_mapped
                       ~tmp
                       ~out
                       ~bounds_ev
                       ~weight:w
                       ~a_dst:a_e
                       ~b_dst:b_e
                       t1)
                   else accum_quad sub)))
        | _ -> accum_quad sub)
    done;
    let mutable sum = 0.0 in
    for grp = 0 to g - 1 do
      sum <- sum +. out.(grp)
    done;
    if sum > 0.0
    then
      for grp = 0 to g - 1 do
        out.(grp) <- out.(grp) /. sum
      done;
    out)
;;
