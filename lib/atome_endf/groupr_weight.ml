(* SPDX-License-Identifier: MIT *)

open Atome_units
module F = Stdlib_upstream_compatible.Float_u

(* - constants section - *)

(* 8-point Gauss-Legendre nodes/weights on [-1, 1] *)
let gl8_x : float iarray =
  [: -0.96028985649753623
   ; -0.79666647741362674
   ; -0.52553240991632899
   ; -0.18343464249564980
   ; 0.18343464249564980
   ; 0.52553240991632899
   ; 0.79666647741362674
   ; 0.96028985649753623
  :]
;;

let gl8_w : float iarray =
  [: 0.10122853629037626
   ; 0.22238103445337447
   ; 0.31370664587788729
   ; 0.36268378337836198
   ; 0.36268378337836198
   ; 0.31370664587788729
   ; 0.22238103445337447
   ; 0.10122853629037626
  :]
;;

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

let gl2_a = 0.5 *. (1.0 -. 0.57735026918962576)
let gl2_b = 0.5 *. (1.0 +. 0.57735026918962576)

(* - lookup helpers section - *)

let[@inline] [@zero_alloc] find_group_idx (bounds_ev : float array) (e : float) : int =
  let g = Array.length bounds_ev - 1 in
  if g <= 0 || e > bounds_ev.(0) || e < bounds_ev.(g)
  then -1
  else if e = bounds_ev.(g)
  then g - 1
  else (
    let mutable lo = 0 in
    let mutable hi = g in
    while hi - lo > 1 do
      let mid = (lo + hi) lsr 1 in
      if bounds_ev.(mid) >= e then lo <- mid else hi <- mid
    done;
    lo)
;;

let[@inline] eval_mf3_fast (sec : Mf3_xs.mf3_section) (e : float) : float =
  let x = sec.table.Endf_tab.x in
  let n = Array.length x in
  if n = 0
  then 0.0
  else (
    let lo = x.(0) in
    let hi = x.(n - 1) in
    let es =
      if e < lo
      then if lo -. e <= 1e-12 *. Float.max 1.0 (abs_float lo) then lo else -1.0
      else if e > hi
      then if e -. hi <= 1e-12 *. Float.max 1.0 (abs_float hi) then hi else -1.0
      else e
    in
    if es < 0.0
    then 0.0
    else (
      let #(ok, v) = Endf_tab.eval_tab1_fast_u sec.table (F.of_float es) in
      if ok
      then Float.max 0.0 (F.to_float v)
      else (
        match Mf3_xs.eval_section_snapped sec ~tol:1e-12 e with
        | Ok v -> Float.max 0.0 v
        | Error _ -> 0.0)))
;;

let[@inline] find_first_gt (arr : float array) (n : int) (x : float) : int =
  let mutable lo = 0 in
  let mutable hi = n in
  while lo < hi do
    let mid = (lo + hi) lsr 1 in
    if arr.(mid) <= x then lo <- mid + 1 else hi <- mid
  done;
  lo
;;

let[@inline] clamp_dst ~allow_upscatter ~src dst =
  if (not allow_upscatter) && dst < src then src else dst
;;

(* - weighting spectra section - *)

let[@inline] [@zero_alloc] eval_iwt4_precomputed_u
  ~(eb : float#)
  ~(inv_tb : float#)
  ~(c_th : float#)
  ~(ec : float#)
  ~(inv_tc : float#)
  ~(c_fis : float#)
  (e : float#)
  : float#
  =
  let ef = F.to_float e in
  if (not (Float.is_finite ef)) || ef <= 0.0
  then #0.0
  else if ef <= F.to_float eb
  then F.mul (F.mul c_th e) (F.of_float (exp (F.to_float (F.mul (F.neg e) inv_tb))))
  else if ef < F.to_float ec
  then F.div #1.0 e
  else
    F.mul
      (F.mul c_fis (F.of_float (sqrt ef)))
      (F.of_float (exp (F.to_float (F.mul (F.neg e) inv_tc))))
;;

let eval_iwt4 (p : Njoy_pipeline.iwt4_params) (e : float) : float =
  let eb = Units.to_float p.eb_ev in
  let tb = Units.to_float p.tb_ev in
  let ec = Units.to_float p.ec_ev in
  let tc = Units.to_float p.tc_ev in
  let inv_tb = 1.0 /. tb in
  let inv_tc = 1.0 /. tc in
  if (not (Float.is_finite e)) || e <= 0.0
  then 0.0
  else if e <= eb
  then (
    let c_th = 1.0 /. eb /. (eb *. exp (-.eb *. inv_tb)) in
    c_th *. e *. exp (-.e *. inv_tb))
  else if e < ec
  then 1.0 /. e
  else (
    let c_fis = 1.0 /. ec /. (sqrt ec *. exp (-.ec *. inv_tc)) in
    c_fis *. sqrt e *. exp (-.e *. inv_tc))
;;

(** Exact [O(N)] 1D narrow-resonance slowing-down solver using a monotonic right pointer
    and suffix trapezoid integral above [i]. Matches NJOY2016 [iwt=-4] background source
    ([c_src = sigma0]) with implicit bottom-segment handling. *)
let solve_slowing_down_flux
  ~(awr : float)
  ~(sigma0_b : float)
  ~(fehi_ev : float)
  ~(sigpot_b : float)
  ~(iwt4 : Njoy_pipeline.iwt4_params)
  ~(energies_ev : float array)
  ~(sigma_tot_b : float array)
  ~(sigma_el_b : float array)
  : float array
  =
  let n = Array.length energies_ev in
  if n = 0
  then [||]
  else (
    let eb = Units.to_float iwt4.eb_ev in
    let inv_tb = 1.0 /. Units.to_float iwt4.tb_ev in
    let ec = Units.to_float iwt4.ec_ev in
    let inv_tc = 1.0 /. Units.to_float iwt4.tc_ev in
    let c_th = 1.0 /. eb /. (eb *. exp (-.eb *. inv_tb)) in
    let c_fis = 1.0 /. ec /. (sqrt ec *. exp (-.ec *. inv_tc)) in
    let eb_u = F.of_float eb in
    let inv_tb_u = F.of_float inv_tb in
    let c_th_u = F.of_float c_th in
    let ec_u = F.of_float ec in
    let inv_tc_u = F.of_float inv_tc in
    let c_fis_u = F.of_float c_fis in
    let phi = Array.make n 0.0 in
    let f_arr = Array.make n 0.0 in
    for i = 0 to n - 1 do
      let e = energies_ev.(i) in
      let w =
        F.to_float
          (eval_iwt4_precomputed_u
             ~eb:eb_u
             ~inv_tb:inv_tb_u
             ~c_th:c_th_u
             ~ec:ec_u
             ~inv_tc:inv_tc_u
             ~c_fis:c_fis_u
             (F.of_float e))
      in
      phi.(i) <- w;
      if e > 0.0 then f_arr.(i) <- sigma_el_b.(i) *. w /. e
    done;
    let a = Float.max 1.0 awr in
    let r = (a -. 1.0) /. (a +. 1.0) in
    let alpha_clamped = Float.max 1e-12 (r *. r) in
    let one_m_alpha = Float.max 1e-12 (1.0 -. (r *. r)) in
    let sig_eff = Float.max 0.0 sigma0_b in
    let c_src = sig_eff in
    (* Locate highest knot <= fehi_ev and upper source cutoff knot >= fehi_ev / alpha. *)
    let i_top = find_first_gt energies_ev n fehi_ev - 1 in
    let e_hi_cut = fehi_ev /. alpha_clamped in
    let mutable lo_hi = 0 in
    let mutable hi_hi = n in
    while lo_hi < hi_hi do
      let mid = (lo_hi + hi_hi) lsr 1 in
      if energies_ev.(mid) < e_hi_cut then lo_hi <- mid + 1 else hi_hi <- mid
    done;
    let i_hi_src = if lo_hi < n then lo_hi else n - 1 in
    let suf = Array.make n 0.0 in
    for k = i_hi_src - 1 downto max 0 (i_top + 1) do
      let de = energies_ev.(k + 1) -. energies_ev.(k) in
      if de > 0.0
      then suf.(k) <- suf.(k + 1) +. (0.5 *. (f_arr.(k) +. f_arr.(k + 1)) *. de)
      else suf.(k) <- suf.(k + 1)
    done;
    let mutable r_idx = i_hi_src in
    for i = i_top downto 0 do
      let e = energies_ev.(i) in
      if e > 0.0
      then (
        let w_e = phi.(i) in
        if e < eb
        then (
          let th =
            if Float.is_finite sig_eff && sig_eff < 1e9
            then w_e *. (sig_eff /. Float.max 1e-12 (sigma_tot_b.(i) +. sig_eff))
            else w_e
          in
          if Float.is_finite th && th > 0.0
          then (
            phi.(i) <- th;
            f_arr.(i) <- sigma_el_b.(i) *. th /. e))
        else (
          let e_max_src = e /. alpha_clamped in
          while r_idx > i + 1 && energies_ev.(r_idx) > e_max_src do
            r_idx <- r_idx - 1
          done;
          let mid_int =
            if i + 1 <= i_hi_src && r_idx > i + 1 then suf.(i + 1) -. suf.(r_idx) else 0.0
          in
          let top_int =
            if r_idx < n - 1 && r_idx >= i + 1 && e_max_src > energies_ev.(r_idx)
            then (
              let er0 = energies_ev.(r_idx) in
              let er1 = energies_ev.(r_idx + 1) in
              let e_hi = if er1 < e_max_src then er1 else e_max_src in
              let de = e_hi -. er0 in
              if de > 0.0 && er1 > er0
              then (
                let t = de /. (er1 -. er0) in
                let f_top =
                  f_arr.(r_idx) +. (t *. (f_arr.(r_idx + 1) -. f_arr.(r_idx)))
                in
                0.5 *. (f_arr.(r_idx) +. f_top) *. de)
              else 0.0)
            else 0.0
          in
          let tail_int =
            if e_max_src > energies_ev.(n - 1) && energies_ev.(n - 1) > 0.0
            then (
              let e_last = energies_ev.(n - 1) in
              sigpot_b *. phi.(n - 1) *. e_last *. ((1.0 /. e_last) -. (1.0 /. e_max_src)))
            else 0.0
          in
          let mutable bot_explicit = 0.0 in
          let mutable lhs_extra = 0.0 in
          if i < n - 1 && e_max_src > e
          then (
            let e1 = energies_ev.(i + 1) in
            let e_b = if e1 < e_max_src then e1 else e_max_src in
            let de_b = e_b -. e in
            if de_b > 0.0 && e1 > e
            then (
              let t = de_b /. (e1 -. e) in
              bot_explicit <- 0.5 *. t *. de_b *. f_arr.(i + 1);
              lhs_extra
              <- 0.5 *. (2.0 -. t) *. de_b *. (sigma_el_b.(i) /. e) /. one_m_alpha));
          let base_den = sigma_tot_b.(i) +. sig_eff in
          let denom_eff =
            Float.max (0.1 *. Float.max 1e-12 base_den) (base_den -. lhs_extra)
          in
          let src_tot = mid_int +. top_int +. tail_int +. bot_explicit in
          let nr = ((c_src *. w_e) +. (src_tot /. one_m_alpha)) /. denom_eff in
          if Float.is_finite nr && nr > 0.0
          then (
            phi.(i) <- nr;
            f_arr.(i) <- sigma_el_b.(i) *. nr /. e)));
      if i < n - 1
      then (
        let de = energies_ev.(i + 1) -. e in
        if de > 0.0
        then suf.(i) <- suf.(i + 1) +. (0.5 *. (f_arr.(i) +. f_arr.(i + 1)) *. de)
        else suf.(i) <- suf.(i + 1))
    done;
    phi)
;;
