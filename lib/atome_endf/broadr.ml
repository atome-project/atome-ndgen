(* SPDX-License-Identifier: MIT *)

open Atome_units
module F = Stdlib_upstream_compatible.Float_u
module E = Atome_error.Broadr

(* - constants section - *)

let k_boltzmann_ev_per_k = 8.617333262e-5
let inv_sqrt_pi = 1.0 /. sqrt (4.0 *. atan 1.0)
let half_inv_sqrt_pi = 0.5 *. inv_sqrt_pi
let tail_cutoff = 6.5

(* - types section - *)

type broad_acc =
  { mutable out_e : float array
  ; mutable out_tot : float array
  ; mutable out_el : float array
  ; mutable out_cp : float array
  ; mutable out_fs : float array
  ; mutable out_ot : float array
  ; mutable n_out : int
  ; mutable splits : int
  ; mutable max_rel : float
  }

(* Precomputed per-segment linear coefficients [sigma(x^2) = a_k + b_k * x^2] over reduced
   speed knots [x_k = sqrt(alpha * E_k)]. *)
type seg_coeffs_1 =
  { a : float array
  ; b : float array
  }

type prepared_point_xs =
  { pp_grid : Reconr.pointwise_xs
  ; pp_xs : float array
  ; pp_sc : seg_coeffs_1
  ; pp_alpha : float
  ; pp_bypass : bool
  }

type seg_coeffs_4 =
  { a_el : float array
  ; b_el : float array
  ; a_cp : float array
  ; b_cp : float array
  ; a_fs : float array
  ; b_fs : float array
  ; a_ot : float array
  ; b_ot : float array
  }

type seg_coeffs_4_i =
  { ai_el : float iarray
  ; bi_el : float iarray
  ; ai_cp : float iarray
  ; bi_cp : float iarray
  ; ai_fs : float iarray
  ; bi_fs : float iarray
  ; ai_ot : float iarray
  ; bi_ot : float iarray
  }

type broad_chunk_out =
  { bc_e : float array
  ; bc_tot : float array
  ; bc_el : float array
  ; bc_cp : float array
  ; bc_fs : float array
  ; bc_ot : float array
  ; bc_n : int
  ; bc_splits : int
  ; bc_max_rel : float
  }

(* - internal helpers section - *)

let[@cold] err_invalid_temp ~t_ref_k ~t_target_k : ('a, E.t) result =
  Error
    (E.Invalid_temperature
       { t_ref_k = F.of_float t_ref_k; t_target_k = F.of_float t_target_k })
;;

let[@cold] err_invalid_awr a : ('a, E.t) result = Error (E.Invalid_awr (F.of_float a))

let[@cold] err_invalid_tol t : ('a, E.t) result =
  Error (E.Invalid_tolerance (F.of_float t))
;;

let validate_grid (g : Reconr.pointwise_xs) : (unit, E.t) result =
  let n = Array.length g.energies_ev in
  if n = 0 || Array.length g.sigma_b <> n
  then Error E.Empty_grid
  else (
    let rec loop i =
      if i >= n
      then Ok ()
      else (
        let e = g.energies_ev.(i) in
        if (not (Float.is_finite e)) || (i > 0 && not (e > g.energies_ev.(i - 1)))
        then Error (E.Non_ascending_grid i)
        else loop (i + 1))
    in
    loop 0)
;;

let[@inline always] exp_neg_sq (z : float) : float =
  if abs_float z > 27.0 then 0.0 else exp (-.(z *. z))
;;

(** Cancellation-free Gaussian moments [H_0..H_4] over [[z1, z2]] given precomputed [h0],
    [e1 = exp(-z1^2)], and [e2 = exp(-z2^2)] so consecutive segments reuse endpoint [erfc]
    and [exp] evaluations without repeating libm calls. *)
let[@inline always] [@zero_alloc] moments_from_h0_exp
  (z1f : float)
  (z2f : float)
  (h0 : float)
  (e1 : float)
  (e2 : float)
  : #(float# * float# * float# * float# * float#)
  =
  let h1 = half_inv_sqrt_pi *. (e1 -. e2) in
  let h2 = (0.5 *. h0) +. (half_inv_sqrt_pi *. ((z1f *. e1) -. (z2f *. e2))) in
  let z1_2 = z1f *. z1f in
  let z2_2 = z2f *. z2f in
  let h3 = h1 +. (half_inv_sqrt_pi *. ((z1_2 *. e1) -. (z2_2 *. e2))) in
  let h4 =
    (1.5 *. h2) +. (half_inv_sqrt_pi *. ((z1f *. z1_2 *. e1) -. (z2f *. z2_2 *. e2)))
  in
  #(F.of_float h0, F.of_float h1, F.of_float h2, F.of_float h3, F.of_float h4)
;;

(** Cancellation-free Gaussian moments [H_0..H_4] over [[z1, z2]]. Returned as an unboxed
    5-tuple of [float#] under [[@zero_alloc]] so every piecewise-linear knot segment in
    [broaden_point_xs] stays register-resident without allocating a 5-tuple or 5 boxed
    floats per segment. *)
let[@inline] [@zero_alloc] moments (z1 : float#) (z2 : float#)
  : #(float# * float# * float# * float# * float#)
  =
  let z1f = F.to_float z1 in
  let z2f = F.to_float z2 in
  let h0 =
    if z1f >= 0.0 && z2f >= 0.0
    then 0.5 *. (Float.erfc z1f -. Float.erfc z2f)
    else if z1f <= 0.0 && z2f <= 0.0
    then 0.5 *. (Float.erfc (-.z2f) -. Float.erfc (-.z1f))
    else 0.5 *. (Float.erf z2f -. Float.erf z1f)
  in
  moments_from_h0_exp z1f z2f h0 (exp_neg_sq z1f) (exp_neg_sq z2f)
;;

(** Unboxed Gaussian moments [H_0..H_4] over the upper tail [[z1, +inf)], checked
    [[@zero_alloc]] to avoid heap boxing when closing the high-energy Doppler integral. *)
let[@inline] [@zero_alloc] moments_inf (z1 : float#)
  : #(float# * float# * float# * float# * float#)
  =
  let z1f = F.to_float z1 in
  let h0 =
    if z1f >= 0.0 then 0.5 *. Float.erfc z1f else 0.5 *. (1.0 +. Float.erf (-.z1f))
  in
  let e1 = exp_neg_sq z1f in
  let h1 = half_inv_sqrt_pi *. e1 in
  let h2 = (0.5 *. h0) +. (half_inv_sqrt_pi *. z1f *. e1) in
  let z1_2 = z1f *. z1f in
  let h3 = h1 +. (half_inv_sqrt_pi *. z1_2 *. e1) in
  let h4 = (1.5 *. h2) +. (half_inv_sqrt_pi *. z1f *. z1_2 *. e1) in
  #(F.of_float h0, F.of_float h1, F.of_float h2, F.of_float h3, F.of_float h4)
;;

let[@inline always] [@zero_alloc] poly_plus_ab
  ~(two_y : float#)
  ~(y2 : float#)
  ~(four_y : float#)
  ~(six_y2 : float#)
  ~(four_y3 : float#)
  ~(y4 : float#)
  ~(h0 : float#)
  ~(h1 : float#)
  ~(h2 : float#)
  ~(h3 : float#)
  ~(h4 : float#)
  : #(float# * float#)
  =
  let pa = F.add h2 (F.add (F.mul two_y h1) (F.mul y2 h0)) in
  let pb =
    F.add
      h4
      (F.add
         (F.mul four_y h3)
         (F.add (F.mul six_y2 h2) (F.add (F.mul four_y3 h1) (F.mul y4 h0))))
  in
  #(pa, pb)
;;

let[@inline always] [@zero_alloc] poly_minus_ab
  ~(two_y : float#)
  ~(y2 : float#)
  ~(four_y : float#)
  ~(six_y2 : float#)
  ~(four_y3 : float#)
  ~(y4 : float#)
  ~(h0 : float#)
  ~(h1 : float#)
  ~(h2 : float#)
  ~(h3 : float#)
  ~(h4 : float#)
  : #(float# * float#)
  =
  let pa = F.add (F.sub h2 (F.mul two_y h1)) (F.mul y2 h0) in
  let pb =
    F.add
      (F.sub (F.add (F.sub h4 (F.mul four_y h3)) (F.mul six_y2 h2)) (F.mul four_y3 h1))
      (F.mul y4 h0)
  in
  #(pa, pb)
;;

let[@inline always] [@zero_alloc] apply_ab
  (a : float#)
  (b : float#)
  (pa : float#)
  (pb : float#)
  : float#
  =
  let term_a = F.mul a pa in
  if F.to_float b = 0.0 then term_a else F.add term_a (F.mul b pb)
;;

let[@inline] [@zero_alloc] seg_plus_m
  (y : float#)
  (a : float#)
  (b : float#)
  ~(h0 : float#)
  ~(h1 : float#)
  ~(h2 : float#)
  ~(h3 : float#)
  ~(h4 : float#)
  : float#
  =
  let y2 = F.mul y y in
  let term_a = F.mul a (F.add h2 (F.add (F.mul (F.mul #2.0 y) h1) (F.mul y2 h0))) in
  if F.to_float b = 0.0
  then term_a
  else (
    let y3 = F.mul y2 y in
    let y4 = F.mul y2 y2 in
    let poly =
      F.add
        h4
        (F.add
           (F.mul (F.mul #4.0 y) h3)
           (F.add
              (F.mul (F.mul #6.0 y2) h2)
              (F.add (F.mul (F.mul #4.0 y3) h1) (F.mul y4 h0))))
    in
    F.add term_a (F.mul b poly))
;;

let[@inline] [@zero_alloc] seg_minus_m
  (y : float#)
  (a : float#)
  (b : float#)
  ~(h0 : float#)
  ~(h1 : float#)
  ~(h2 : float#)
  ~(h3 : float#)
  ~(h4 : float#)
  : float#
  =
  let y2 = F.mul y y in
  let term_a = F.mul a (F.add (F.sub h2 (F.mul (F.mul #2.0 y) h1)) (F.mul y2 h0)) in
  if F.to_float b = 0.0
  then term_a
  else (
    let y3 = F.mul y2 y in
    let y4 = F.mul y2 y2 in
    let poly =
      F.add
        (F.sub
           (F.add (F.sub h4 (F.mul (F.mul #4.0 y) h3)) (F.mul (F.mul #6.0 y2) h2))
           (F.mul (F.mul #4.0 y3) h1))
        (F.mul y4 h0)
    in
    F.add term_a (F.mul b poly))
;;

let[@inline] seg_plus y a b z1 z2 =
  let #(h0, h1, h2, h3, h4) = moments z1 z2 in
  seg_plus_m y a b ~h0 ~h1 ~h2 ~h3 ~h4
;;

let[@inline] seg_minus y a b z1 z2 =
  let #(h0, h1, h2, h3, h4) = moments z1 z2 in
  seg_minus_m y a b ~h0 ~h1 ~h2 ~h3 ~h4
;;

let[@inline] [@zero_alloc] tail_plus_m
  (y : float#)
  (a : float#)
  ~(h0 : float#)
  ~(h1 : float#)
  ~(h2 : float#)
  : float#
  =
  F.mul a (F.add h2 (F.add (F.mul (F.mul #2.0 y) h1) (F.mul (F.mul y y) h0)))
;;

let[@inline] [@zero_alloc] tail_minus_m
  (y : float#)
  (a : float#)
  ~(h0 : float#)
  ~(h1 : float#)
  ~(h2 : float#)
  : float#
  =
  F.mul a (F.add (F.sub h2 (F.mul (F.mul #2.0 y) h1)) (F.mul (F.mul y y) h0))
;;

let[@inline] tail_plus y a z1 =
  let #(h0, h1, h2, _, _) = moments_inf z1 in
  tail_plus_m y a ~h0 ~h1 ~h2
;;

let[@inline] tail_minus y a z1 =
  let #(h0, h1, h2, _, _) = moments_inf z1 in
  tail_minus_m y a ~h0 ~h1 ~h2
;;

let[@inline] [@zero_alloc] find_first_ge (xs : float array) (n : int) (target : float)
  : int
  =
  let mutable lo = 0 in
  let mutable hi = n - 1 in
  while lo < hi do
    let mid = (lo + hi) lsr 1 in
    if xs.(mid) < target then lo <- mid + 1 else hi <- mid
  done;
  lo
;;

let precompute_seg_coeffs_1 (xs : float array) (ys : float array) : seg_coeffs_1 =
  let m = max 0 (Array.length xs - 1) in
  let a = Array.make m 0.0 in
  let b = Array.make m 0.0 in
  for k = 0 to m - 1 do
    let x0 = xs.(k) in
    let x1 = xs.(k + 1) in
    let s0 = ys.(k) in
    let s1 = ys.(k + 1) in
    let dx2 = (x1 *. x1) -. (x0 *. x0) in
    let bk = if dx2 > 0.0 then (s1 -. s0) /. dx2 else 0.0 in
    let ak = s0 -. (bk *. x0 *. x0) in
    a.(k) <- ak;
    b.(k) <- bk
  done;
  { a; b }
;;

let precompute_seg_coeffs_4
  (xs : float array)
  (y_el : float array)
  (y_cp : float array)
  (y_fs : float array)
  (y_ot : float array)
  : seg_coeffs_4
  =
  let m = max 0 (Array.length xs - 1) in
  let a_el = Array.make m 0.0 in
  let b_el = Array.make m 0.0 in
  let a_cp = Array.make m 0.0 in
  let b_cp = Array.make m 0.0 in
  let a_fs = Array.make m 0.0 in
  let b_fs = Array.make m 0.0 in
  let a_ot = Array.make m 0.0 in
  let b_ot = Array.make m 0.0 in
  for k = 0 to m - 1 do
    let x0 = xs.(k) in
    let x1 = xs.(k + 1) in
    let x0_2 = x0 *. x0 in
    let dx2 = (x1 *. x1) -. x0_2 in
    let inv_dx2 = if dx2 > 0.0 then 1.0 /. dx2 else 0.0 in
    let bel = (y_el.(k + 1) -. y_el.(k)) *. inv_dx2 in
    a_el.(k) <- y_el.(k) -. (bel *. x0_2);
    b_el.(k) <- bel;
    let bcp = (y_cp.(k + 1) -. y_cp.(k)) *. inv_dx2 in
    a_cp.(k) <- y_cp.(k) -. (bcp *. x0_2);
    b_cp.(k) <- bcp;
    let bfs = (y_fs.(k + 1) -. y_fs.(k)) *. inv_dx2 in
    a_fs.(k) <- y_fs.(k) -. (bfs *. x0_2);
    b_fs.(k) <- bfs;
    let bot = (y_ot.(k + 1) -. y_ot.(k)) *. inv_dx2 in
    a_ot.(k) <- y_ot.(k) -. (bot *. x0_2);
    b_ot.(k) <- bot
  done;
  { a_el; b_el; a_cp; b_cp; a_fs; b_fs; a_ot; b_ot }
;;

(** Evaluates [SIGMA1] Doppler broadening at [e_ev] using precomputed reduced speeds
    [x_k = sqrt(alpha * E_k)] and segment coefficients [sc], caching endpoint [erfc] and
    [exp] evaluations across consecutive segments. *)
let[@zero_alloc] broaden_point_xs_precomp
  (xs : float array)
  (ys : float array)
  (sc : seg_coeffs_1)
  (alpha : float)
  (e_ev : float)
  : float#
  =
  let n = Array.length xs in
  if n = 0
  then #0.0
  else (
    let y = sqrt (alpha *. Float.max 0.0 e_ev) in
    if y < 1e-8
    then F.of_float (if y <= 0.0 then ys.(0) else 2.0 *. inv_sqrt_pi *. ys.(0) /. y)
    else (
      let yu = F.of_float y in
      let y2 = F.mul yu yu in
      let two_y = F.mul #2.0 yu in
      let four_y = F.mul #4.0 yu in
      let six_y2 = F.mul #6.0 y2 in
      let four_y3 = F.mul #4.0 (F.mul y2 yu) in
      let y4 = F.mul y2 y2 in
      let sc_a = sc.a in
      let sc_b = sc.b in
      let mutable acc = #0.0 in
      (* Low-energy constant extension [0, xs.(0)] *)
      if xs.(0) > 0.0
      then (
        let y0u = F.of_float ys.(0) in
        let z1p = -.y in
        let z2p = xs.(0) -. y in
        if z2p >= -.tail_cutoff && z1p <= tail_cutoff
        then acc <- F.add acc (seg_plus yu y0u #0.0 (F.of_float z1p) (F.of_float z2p));
        let z1m = y in
        let z2m = xs.(0) +. y in
        if z1m <= tail_cutoff
        then acc <- F.sub acc (seg_minus yu y0u #0.0 (F.of_float z1m) (F.of_float z2m)));
      (* Binary search for window [y - tail_cutoff, y + tail_cutoff] *)
      let lo_x = Float.max 0.0 (y -. tail_cutoff) in
      let hi_x = y +. tail_cutoff in
      let i_start = max 0 (find_first_ge xs n lo_x - 1) in
      let i_end = min (n - 2) (find_first_ge xs n hi_x) in
      let mutable p_valid = false in
      let mutable p_erfc = #0.0 in
      let mutable p_exp = #0.0 in
      let mutable m_valid = false in
      let mutable m_erfc = #0.0 in
      let mutable m_exp = #0.0 in
      for k = i_start to i_end do
        let x0 = xs.(k) in
        let x1 = xs.(k + 1) in
        let au = F.of_float sc_a.(k) in
        let bu = F.of_float sc_b.(k) in
        let z1p = x0 -. y in
        let z2p = x1 -. y in
        if z2p >= -.tail_cutoff && z1p <= tail_cutoff
        then (
          let #(h0, h1, h2, h3, h4) =
            if z1p < 0.0 && z2p > 0.0
            then (
              let e1 = if p_valid then F.to_float p_exp else exp_neg_sq z1p in
              let e2 = exp_neg_sq z2p in
              p_valid <- false;
              let h0 = 0.5 *. (Float.erf z2p -. Float.erf z1p) in
              moments_from_h0_exp z1p z2p h0 e1 e2)
            else (
              let erfc1 =
                if p_valid then F.to_float p_erfc else Float.erfc (abs_float z1p)
              in
              let e1 = if p_valid then F.to_float p_exp else exp_neg_sq z1p in
              let erfc2 = Float.erfc (abs_float z2p) in
              let e2 = exp_neg_sq z2p in
              p_erfc <- F.of_float erfc2;
              p_exp <- F.of_float e2;
              p_valid <- true;
              let h0 =
                if z1p >= 0.0 then 0.5 *. (erfc1 -. erfc2) else 0.5 *. (erfc2 -. erfc1)
              in
              moments_from_h0_exp z1p z2p h0 e1 e2)
          in
          let #(pa, pb) =
            poly_plus_ab ~two_y ~y2 ~four_y ~six_y2 ~four_y3 ~y4 ~h0 ~h1 ~h2 ~h3 ~h4
          in
          acc <- F.add acc (apply_ab au bu pa pb))
        else p_valid <- false;
        let z1m = x0 +. y in
        let z2m = x1 +. y in
        if z1m <= tail_cutoff
        then (
          let erfc1 = if m_valid then F.to_float m_erfc else Float.erfc z1m in
          let e1 = if m_valid then F.to_float m_exp else exp_neg_sq z1m in
          let erfc2 = Float.erfc z2m in
          let e2 = exp_neg_sq z2m in
          m_erfc <- F.of_float erfc2;
          m_exp <- F.of_float e2;
          m_valid <- true;
          let h0 = 0.5 *. (erfc1 -. erfc2) in
          let #(h0, h1, h2, h3, h4) = moments_from_h0_exp z1m z2m h0 e1 e2 in
          let #(pa, pb) =
            poly_minus_ab ~two_y ~y2 ~four_y ~six_y2 ~four_y3 ~y4 ~h0 ~h1 ~h2 ~h3 ~h4
          in
          acc <- F.sub acc (apply_ab au bu pa pb))
        else m_valid <- false
      done;
      (* Include low-x segments in minus branch if not already visited *)
      if y <= tail_cutoff
      then (
        let mutable lm_valid = false in
        let mutable lm_erfc = #0.0 in
        let mutable lm_exp = #0.0 in
        for k = 0 to min (i_start - 1) (n - 2) do
          let x0 = xs.(k) in
          let x1 = xs.(k + 1) in
          let z1m = x0 +. y in
          if z1m <= tail_cutoff
          then (
            let z2m = x1 +. y in
            let erfc1 = if lm_valid then F.to_float lm_erfc else Float.erfc z1m in
            let e1 = if lm_valid then F.to_float lm_exp else exp_neg_sq z1m in
            let erfc2 = Float.erfc z2m in
            let e2 = exp_neg_sq z2m in
            lm_erfc <- F.of_float erfc2;
            lm_exp <- F.of_float e2;
            lm_valid <- true;
            let h0 = 0.5 *. (erfc1 -. erfc2) in
            let #(h0, h1, h2, h3, h4) = moments_from_h0_exp z1m z2m h0 e1 e2 in
            let #(pa, pb) =
              poly_minus_ab ~two_y ~y2 ~four_y ~six_y2 ~four_y3 ~y4 ~h0 ~h1 ~h2 ~h3 ~h4
            in
            acc <- F.sub acc (apply_ab (F.of_float sc_a.(k)) (F.of_float sc_b.(k)) pa pb))
          else lm_valid <- false
        done);
      (* High-energy constant extension [xs.(n-1), +inf) *)
      let xn = xs.(n - 1) in
      let ynu = F.of_float ys.(n - 1) in
      let z_hi_p = xn -. y in
      if z_hi_p <= tail_cutoff
      then acc <- F.add acc (tail_plus yu ynu (F.of_float z_hi_p));
      let z_hi_m = xn +. y in
      if z_hi_m <= tail_cutoff
      then acc <- F.sub acc (tail_minus yu ynu (F.of_float z_hi_m));
      let res = F.to_float acc /. (y *. y) in
      F.of_float (Float.max 0.0 res)))
;;

(** Fused 4-channel [SIGMA1] Doppler broadening sharing the window search, precomputed
    linear coefficients [sc], shared polynomial bases [(poly_a, poly_b)], and consecutive
    endpoint [(erfc, exp)] caches across [(elastic, capture, fission, other)]. *)
let[@zero_alloc] broaden_4_xs
  (xs : float array)
  (y_el : float array)
  (y_cp : float array)
  (y_fs : float array)
  (y_ot : float array)
  (sc : seg_coeffs_4)
  (alpha : float)
  (e_ev : float)
  : #(float# * float# * float# * float# * float#)
  =
  let n = Array.length xs in
  if n = 0
  then #(#0.0, #0.0, #0.0, #0.0, #0.0)
  else (
    let y = sqrt (alpha *. Float.max 0.0 e_ev) in
    if y < 1e-8
    then (
      let s = if y <= 0.0 then 1.0 else 2.0 *. inv_sqrt_pi /. y in
      let el = s *. y_el.(0) in
      let cp = s *. y_cp.(0) in
      let fs = s *. y_fs.(0) in
      let ot = s *. y_ot.(0) in
      #( F.of_float (el +. cp +. fs +. ot)
       , F.of_float el
       , F.of_float cp
       , F.of_float fs
       , F.of_float ot ))
    else (
      let yu = F.of_float y in
      let y2 = F.mul yu yu in
      let two_y = F.mul #2.0 yu in
      let four_y = F.mul #4.0 yu in
      let six_y2 = F.mul #6.0 y2 in
      let four_y3 = F.mul #4.0 (F.mul y2 yu) in
      let y4 = F.mul y2 y2 in
      let a_el = sc.a_el
      and b_el = sc.b_el
      and a_cp = sc.a_cp
      and b_cp = sc.b_cp
      and a_fs = sc.a_fs
      and b_fs = sc.b_fs
      and a_ot = sc.a_ot
      and b_ot = sc.b_ot in
      let mutable acc_el = #0.0 in
      let mutable acc_cp = #0.0 in
      let mutable acc_fs = #0.0 in
      let mutable acc_ot = #0.0 in
      if xs.(0) > 0.0
      then (
        let z1p = -.y in
        let z2p = xs.(0) -. y in
        if z2p >= -.tail_cutoff && z1p <= tail_cutoff
        then (
          let #(h0, h1, h2, _, _) = moments (F.of_float z1p) (F.of_float z2p) in
          let pa = F.add h2 (F.add (F.mul two_y h1) (F.mul y2 h0)) in
          acc_el <- F.add acc_el (F.mul (F.of_float y_el.(0)) pa);
          acc_cp <- F.add acc_cp (F.mul (F.of_float y_cp.(0)) pa);
          acc_fs <- F.add acc_fs (F.mul (F.of_float y_fs.(0)) pa);
          acc_ot <- F.add acc_ot (F.mul (F.of_float y_ot.(0)) pa));
        let z1m = y in
        let z2m = xs.(0) +. y in
        if z1m <= tail_cutoff
        then (
          let #(h0, h1, h2, _, _) = moments (F.of_float z1m) (F.of_float z2m) in
          let pa = F.add (F.sub h2 (F.mul two_y h1)) (F.mul y2 h0) in
          acc_el <- F.sub acc_el (F.mul (F.of_float y_el.(0)) pa);
          acc_cp <- F.sub acc_cp (F.mul (F.of_float y_cp.(0)) pa);
          acc_fs <- F.sub acc_fs (F.mul (F.of_float y_fs.(0)) pa);
          acc_ot <- F.sub acc_ot (F.mul (F.of_float y_ot.(0)) pa)));
      let lo_x = Float.max 0.0 (y -. tail_cutoff) in
      let hi_x = y +. tail_cutoff in
      let i_start = max 0 (find_first_ge xs n lo_x - 1) in
      let i_end = min (n - 2) (find_first_ge xs n hi_x) in
      let mutable p_valid = false in
      let mutable p_erfc = #0.0 in
      let mutable p_exp = #0.0 in
      let mutable m_valid = false in
      let mutable m_erfc = #0.0 in
      let mutable m_exp = #0.0 in
      for k = i_start to i_end do
        let x0 = xs.(k) in
        let x1 = xs.(k + 1) in
        let z1p = x0 -. y in
        let z2p = x1 -. y in
        let do_p = z2p >= -.tail_cutoff && z1p <= tail_cutoff in
        let z1m = x0 +. y in
        let z2m = x1 +. y in
        let do_m = z1m <= tail_cutoff in
        if do_p
        then (
          let #(h0, h1, h2, h3, h4) =
            if z1p < 0.0 && z2p > 0.0
            then (
              let e1 = if p_valid then F.to_float p_exp else exp_neg_sq z1p in
              let e2 = exp_neg_sq z2p in
              p_valid <- false;
              let h0 = 0.5 *. (Float.erf z2p -. Float.erf z1p) in
              moments_from_h0_exp z1p z2p h0 e1 e2)
            else (
              let erfc1 =
                if p_valid then F.to_float p_erfc else Float.erfc (abs_float z1p)
              in
              let e1 = if p_valid then F.to_float p_exp else exp_neg_sq z1p in
              let erfc2 = Float.erfc (abs_float z2p) in
              let e2 = exp_neg_sq z2p in
              p_erfc <- F.of_float erfc2;
              p_exp <- F.of_float e2;
              p_valid <- true;
              let h0 =
                if z1p >= 0.0 then 0.5 *. (erfc1 -. erfc2) else 0.5 *. (erfc2 -. erfc1)
              in
              moments_from_h0_exp z1p z2p h0 e1 e2)
          in
          let #(pa, pb) =
            poly_plus_ab ~two_y ~y2 ~four_y ~six_y2 ~four_y3 ~y4 ~h0 ~h1 ~h2 ~h3 ~h4
          in
          acc_el
          <- F.add acc_el (apply_ab (F.of_float a_el.(k)) (F.of_float b_el.(k)) pa pb);
          acc_cp
          <- F.add acc_cp (apply_ab (F.of_float a_cp.(k)) (F.of_float b_cp.(k)) pa pb);
          acc_fs
          <- F.add acc_fs (apply_ab (F.of_float a_fs.(k)) (F.of_float b_fs.(k)) pa pb);
          acc_ot
          <- F.add acc_ot (apply_ab (F.of_float a_ot.(k)) (F.of_float b_ot.(k)) pa pb))
        else p_valid <- false;
        if do_m
        then (
          let erfc1 = if m_valid then F.to_float m_erfc else Float.erfc z1m in
          let e1 = if m_valid then F.to_float m_exp else exp_neg_sq z1m in
          let erfc2 = Float.erfc z2m in
          let e2 = exp_neg_sq z2m in
          m_erfc <- F.of_float erfc2;
          m_exp <- F.of_float e2;
          m_valid <- true;
          let h0 = 0.5 *. (erfc1 -. erfc2) in
          let #(h0, h1, h2, h3, h4) = moments_from_h0_exp z1m z2m h0 e1 e2 in
          let #(pa, pb) =
            poly_minus_ab ~two_y ~y2 ~four_y ~six_y2 ~four_y3 ~y4 ~h0 ~h1 ~h2 ~h3 ~h4
          in
          acc_el
          <- F.sub acc_el (apply_ab (F.of_float a_el.(k)) (F.of_float b_el.(k)) pa pb);
          acc_cp
          <- F.sub acc_cp (apply_ab (F.of_float a_cp.(k)) (F.of_float b_cp.(k)) pa pb);
          acc_fs
          <- F.sub acc_fs (apply_ab (F.of_float a_fs.(k)) (F.of_float b_fs.(k)) pa pb);
          acc_ot
          <- F.sub acc_ot (apply_ab (F.of_float a_ot.(k)) (F.of_float b_ot.(k)) pa pb))
        else m_valid <- false
      done;
      if y <= tail_cutoff
      then (
        let mutable lm_valid = false in
        let mutable lm_erfc = #0.0 in
        let mutable lm_exp = #0.0 in
        for k = 0 to min (i_start - 1) (n - 2) do
          let x0 = xs.(k) in
          let x1 = xs.(k + 1) in
          let z1m = x0 +. y in
          if z1m <= tail_cutoff
          then (
            let z2m = x1 +. y in
            let erfc1 = if lm_valid then F.to_float lm_erfc else Float.erfc z1m in
            let e1 = if lm_valid then F.to_float lm_exp else exp_neg_sq z1m in
            let erfc2 = Float.erfc z2m in
            let e2 = exp_neg_sq z2m in
            lm_erfc <- F.of_float erfc2;
            lm_exp <- F.of_float e2;
            lm_valid <- true;
            let h0 = 0.5 *. (erfc1 -. erfc2) in
            let #(h0, h1, h2, h3, h4) = moments_from_h0_exp z1m z2m h0 e1 e2 in
            let #(pa, pb) =
              poly_minus_ab ~two_y ~y2 ~four_y ~six_y2 ~four_y3 ~y4 ~h0 ~h1 ~h2 ~h3 ~h4
            in
            acc_el
            <- F.sub acc_el (apply_ab (F.of_float a_el.(k)) (F.of_float b_el.(k)) pa pb);
            acc_cp
            <- F.sub acc_cp (apply_ab (F.of_float a_cp.(k)) (F.of_float b_cp.(k)) pa pb);
            acc_fs
            <- F.sub acc_fs (apply_ab (F.of_float a_fs.(k)) (F.of_float b_fs.(k)) pa pb);
            acc_ot
            <- F.sub acc_ot (apply_ab (F.of_float a_ot.(k)) (F.of_float b_ot.(k)) pa pb))
          else lm_valid <- false
        done);
      let xn = xs.(n - 1) in
      let z_hi_p = xn -. y in
      if z_hi_p <= tail_cutoff
      then (
        let #(h0, h1, h2, _, _) = moments_inf (F.of_float z_hi_p) in
        let pa = F.add h2 (F.add (F.mul two_y h1) (F.mul y2 h0)) in
        acc_el <- F.add acc_el (F.mul (F.of_float y_el.(n - 1)) pa);
        acc_cp <- F.add acc_cp (F.mul (F.of_float y_cp.(n - 1)) pa);
        acc_fs <- F.add acc_fs (F.mul (F.of_float y_fs.(n - 1)) pa);
        acc_ot <- F.add acc_ot (F.mul (F.of_float y_ot.(n - 1)) pa));
      let z_hi_m = xn +. y in
      if z_hi_m <= tail_cutoff
      then (
        let #(h0, h1, h2, _, _) = moments_inf (F.of_float z_hi_m) in
        let pa = F.add (F.sub h2 (F.mul two_y h1)) (F.mul y2 h0) in
        acc_el <- F.sub acc_el (F.mul (F.of_float y_el.(n - 1)) pa);
        acc_cp <- F.sub acc_cp (F.mul (F.of_float y_cp.(n - 1)) pa);
        acc_fs <- F.sub acc_fs (F.mul (F.of_float y_fs.(n - 1)) pa);
        acc_ot <- F.sub acc_ot (F.mul (F.of_float y_ot.(n - 1)) pa));
      let inv_y2 = 1.0 /. (y *. y) in
      let el = Float.max 0.0 (F.to_float acc_el *. inv_y2) in
      let cp = Float.max 0.0 (F.to_float acc_cp *. inv_y2) in
      let fs = Float.max 0.0 (F.to_float acc_fs *. inv_y2) in
      let ot = Float.max 0.0 (F.to_float acc_ot *. inv_y2) in
      #( F.of_float (el +. cp +. fs +. ot)
       , F.of_float el
       , F.of_float cp
       , F.of_float fs
       , F.of_float ot )))
;;

(* - functions section - *)

let prepare_point
  ~(awr : float)
  ~(delta_t_k : float)
  (g : Reconr.pointwise_xs)
  : prepared_point_xs
  =
  if delta_t_k <= 0.0 || awr <= 0.0 || Array.length g.energies_ev = 0
  then
    { pp_grid = g
    ; pp_xs = [||]
    ; pp_sc = { a = [||]; b = [||] }
    ; pp_alpha = 0.0
    ; pp_bypass = true
    }
  else (
    let alpha = awr /. (k_boltzmann_ev_per_k *. delta_t_k) in
    let xs = Array.map (fun e -> sqrt (alpha *. Float.max 0.0 e)) g.energies_ev in
    let sc = precompute_seg_coeffs_1 xs g.sigma_b in
    { pp_grid = g; pp_xs = xs; pp_sc = sc; pp_alpha = alpha; pp_bypass = false })
;;

let broaden_point_prepared (p : prepared_point_xs) (e_ev : float) : float =
  if p.pp_bypass
  then Reconr.eval_linear p.pp_grid e_ev
  else
    F.to_float
      (broaden_point_xs_precomp p.pp_xs p.pp_grid.sigma_b p.pp_sc p.pp_alpha e_ev)
;;

let broaden_point
  ~(awr : float)
  ~(delta_t_k : float)
  (g : Reconr.pointwise_xs)
  (e_ev : float)
  : float
  =
  broaden_point_prepared (prepare_point ~awr ~delta_t_k g) e_ev
;;

let broaden_grid
  ~(awr : float)
  ~(t_ref_k : float)
  ~(t_target_k : float)
  ~(cfg : Njoy_pipeline.broadr_config)
  (g : Reconr.pointwise_xs)
  : (Reconr.pointwise_xs, E.t) result
  =
  if (not (Float.is_finite awr)) || awr <= 0.0
  then err_invalid_awr awr
  else if (not (Float.is_finite t_ref_k))
          || (not (Float.is_finite t_target_k))
          || t_ref_k < 0.0
          || t_target_k < t_ref_k
  then err_invalid_temp ~t_ref_k ~t_target_k
  else if (not (Float.is_finite cfg.err)) || cfg.err <= 0.0
  then err_invalid_tol cfg.err
  else (
    match validate_grid g with
    | Error e -> Error e
    | Ok () ->
      let delta_t = t_target_k -. t_ref_k in
      if delta_t = 0.0
      then Ok { energies_ev = Array.copy g.energies_ev; sigma_b = Array.copy g.sigma_b }
      else (
        let alpha = awr /. (k_boltzmann_ev_per_k *. delta_t) in
        let xs = Array.map (fun e -> sqrt (alpha *. Float.max 0.0 e)) g.energies_ev in
        let sc = precompute_seg_coeffs_1 xs g.sigma_b in
        let n = Array.length g.energies_ev in
        let e_lo = g.energies_ev.(0) in
        let e_max = g.energies_ev.(n - 1) in
        let emax_b = Units.to_float cfg.emax_ev in
        let e_hi = Float.min e_max emax_b in
        if e_hi <= e_lo
        then Ok { energies_ev = Array.copy g.energies_ev; sigma_b = Array.copy g.sigma_b }
        else (
          let exact_fn e =
            Ok (F.to_float (broaden_point_xs_precomp xs g.sigma_b sc alpha e))
          in
          match
            Reconr.adaptive_linearize exact_fn e_lo e_hi g.energies_ev cfg.err 1e-10
          with
          | Error r_err -> Error (E.Reconr_error r_err)
          | Ok res ->
            if e_max <= emax_b
            then Ok res.grid
            else (
              let m_lin = Array.length res.grid.energies_ev in
              let mutable n_tail = 0 in
              for i = 0 to n - 1 do
                if g.energies_ev.(i) > e_hi then n_tail <- n_tail + 1
              done;
              let out_e = Array.make (m_lin + n_tail) 0.0 in
              let out_s = Array.make (m_lin + n_tail) 0.0 in
              Array.blit res.grid.energies_ev 0 out_e 0 m_lin;
              Array.blit res.grid.sigma_b 0 out_s 0 m_lin;
              let mutable pos = m_lin in
              for i = 0 to n - 1 do
                if g.energies_ev.(i) > e_hi
                then (
                  out_e.(pos) <- g.energies_ev.(i);
                  out_s.(pos) <- g.sigma_b.(i);
                  pos <- pos + 1)
              done;
              Ok { energies_ev = out_e; sigma_b = out_s }))))
;;

let[@zero_alloc] find_first_ge_i (xs : float iarray) (n : int) (target : float#) : int =
  let mutable lo = 0 in
  let mutable hi = n - 1 in
  while lo < hi do
    let mid = (lo + hi) lsr 1 in
    if F.to_float (F.of_float (Iarray.get xs mid)) < F.to_float target
    then lo <- mid + 1
    else hi <- mid
  done;
  lo
;;

(** Immutable [float iarray] version of [broaden_4_xs] shared read-only across domains
    with zero per-worker copying and [[@zero_alloc]] register accumulation. *)
let[@zero_alloc] broaden_4_xs_i
  (xs : float iarray)
  (y_el : float iarray)
  (y_cp : float iarray)
  (y_fs : float iarray)
  (y_ot : float iarray)
  (sc : seg_coeffs_4_i)
  (alpha : float)
  (e_ev : float)
  : #(float# * float# * float# * float# * float#)
  =
  let n = Iarray.length xs in
  if n = 0
  then #(#0.0, #0.0, #0.0, #0.0, #0.0)
  else (
    let y = sqrt (alpha *. Float.max 0.0 e_ev) in
    if y < 1e-8
    then (
      let s = if y <= 0.0 then 1.0 else 2.0 *. inv_sqrt_pi /. y in
      let el = s *. Iarray.get y_el 0 in
      let cp = s *. Iarray.get y_cp 0 in
      let fs = s *. Iarray.get y_fs 0 in
      let ot = s *. Iarray.get y_ot 0 in
      #( F.of_float (el +. cp +. fs +. ot)
       , F.of_float el
       , F.of_float cp
       , F.of_float fs
       , F.of_float ot ))
    else (
      let yu = F.of_float y in
      let y2 = F.mul yu yu in
      let two_y = F.mul #2.0 yu in
      let four_y = F.mul #4.0 yu in
      let six_y2 = F.mul #6.0 y2 in
      let four_y3 = F.mul #4.0 (F.mul y2 yu) in
      let y4 = F.mul y2 y2 in
      let a_el = sc.ai_el
      and b_el = sc.bi_el
      and a_cp = sc.ai_cp
      and b_cp = sc.bi_cp
      and a_fs = sc.ai_fs
      and b_fs = sc.bi_fs
      and a_ot = sc.ai_ot
      and b_ot = sc.bi_ot in
      let mutable acc_el = #0.0 in
      let mutable acc_cp = #0.0 in
      let mutable acc_fs = #0.0 in
      let mutable acc_ot = #0.0 in
      let x_first = Iarray.get xs 0 in
      if x_first > 0.0
      then (
        let z1p = -.y in
        let z2p = x_first -. y in
        if z2p >= -.tail_cutoff && z1p <= tail_cutoff
        then (
          let #(h0, h1, h2, _, _) = moments (F.of_float z1p) (F.of_float z2p) in
          let pa = F.add h2 (F.add (F.mul two_y h1) (F.mul y2 h0)) in
          acc_el <- F.add acc_el (F.mul (F.of_float (Iarray.get y_el 0)) pa);
          acc_cp <- F.add acc_cp (F.mul (F.of_float (Iarray.get y_cp 0)) pa);
          acc_fs <- F.add acc_fs (F.mul (F.of_float (Iarray.get y_fs 0)) pa);
          acc_ot <- F.add acc_ot (F.mul (F.of_float (Iarray.get y_ot 0)) pa));
        let z1m = y in
        let z2m = x_first +. y in
        if z1m <= tail_cutoff
        then (
          let #(h0, h1, h2, _, _) = moments (F.of_float z1m) (F.of_float z2m) in
          let pa = F.add (F.sub h2 (F.mul two_y h1)) (F.mul y2 h0) in
          acc_el <- F.sub acc_el (F.mul (F.of_float (Iarray.get y_el 0)) pa);
          acc_cp <- F.sub acc_cp (F.mul (F.of_float (Iarray.get y_cp 0)) pa);
          acc_fs <- F.sub acc_fs (F.mul (F.of_float (Iarray.get y_fs 0)) pa);
          acc_ot <- F.sub acc_ot (F.mul (F.of_float (Iarray.get y_ot 0)) pa)));
      let tc_u = F.of_float tail_cutoff in
      let lo_x = F.max #0.0 (F.sub yu tc_u) in
      let hi_x = F.add yu tc_u in
      let i_start = max 0 (find_first_ge_i xs n lo_x - 1) in
      let i_end = min (n - 2) (find_first_ge_i xs n hi_x) in
      let mutable p_valid = false in
      let mutable p_erfc = #0.0 in
      let mutable p_exp = #0.0 in
      let mutable m_valid = false in
      let mutable m_erfc = #0.0 in
      let mutable m_exp = #0.0 in
      for k = i_start to i_end do
        let x0 = Iarray.get xs k in
        let x1 = Iarray.get xs (k + 1) in
        let z1p = x0 -. y in
        let z2p = x1 -. y in
        let do_p = z2p >= -.tail_cutoff && z1p <= tail_cutoff in
        let z1m = x0 +. y in
        let z2m = x1 +. y in
        let do_m = z1m <= tail_cutoff in
        if do_p
        then (
          let #(h0, h1, h2, h3, h4) =
            if z1p < 0.0 && z2p > 0.0
            then (
              let e1 = if p_valid then F.to_float p_exp else exp_neg_sq z1p in
              let e2 = exp_neg_sq z2p in
              p_valid <- false;
              let h0 = 0.5 *. (Float.erf z2p -. Float.erf z1p) in
              moments_from_h0_exp z1p z2p h0 e1 e2)
            else (
              let erfc1 =
                if p_valid then F.to_float p_erfc else Float.erfc (abs_float z1p)
              in
              let e1 = if p_valid then F.to_float p_exp else exp_neg_sq z1p in
              let erfc2 = Float.erfc (abs_float z2p) in
              let e2 = exp_neg_sq z2p in
              p_erfc <- F.of_float erfc2;
              p_exp <- F.of_float e2;
              p_valid <- true;
              let h0 =
                if z1p >= 0.0 then 0.5 *. (erfc1 -. erfc2) else 0.5 *. (erfc2 -. erfc1)
              in
              moments_from_h0_exp z1p z2p h0 e1 e2)
          in
          let #(pa, pb) =
            poly_plus_ab ~two_y ~y2 ~four_y ~six_y2 ~four_y3 ~y4 ~h0 ~h1 ~h2 ~h3 ~h4
          in
          acc_el
          <- F.add
               acc_el
               (apply_ab
                  (F.of_float (Iarray.get a_el k))
                  (F.of_float (Iarray.get b_el k))
                  pa
                  pb);
          acc_cp
          <- F.add
               acc_cp
               (apply_ab
                  (F.of_float (Iarray.get a_cp k))
                  (F.of_float (Iarray.get b_cp k))
                  pa
                  pb);
          acc_fs
          <- F.add
               acc_fs
               (apply_ab
                  (F.of_float (Iarray.get a_fs k))
                  (F.of_float (Iarray.get b_fs k))
                  pa
                  pb);
          acc_ot
          <- F.add
               acc_ot
               (apply_ab
                  (F.of_float (Iarray.get a_ot k))
                  (F.of_float (Iarray.get b_ot k))
                  pa
                  pb))
        else p_valid <- false;
        if do_m
        then (
          let erfc1 = if m_valid then F.to_float m_erfc else Float.erfc z1m in
          let e1 = if m_valid then F.to_float m_exp else exp_neg_sq z1m in
          let erfc2 = Float.erfc z2m in
          let e2 = exp_neg_sq z2m in
          m_erfc <- F.of_float erfc2;
          m_exp <- F.of_float e2;
          m_valid <- true;
          let h0 = 0.5 *. (erfc1 -. erfc2) in
          let #(h0, h1, h2, h3, h4) = moments_from_h0_exp z1m z2m h0 e1 e2 in
          let #(pa, pb) =
            poly_minus_ab ~two_y ~y2 ~four_y ~six_y2 ~four_y3 ~y4 ~h0 ~h1 ~h2 ~h3 ~h4
          in
          acc_el
          <- F.sub
               acc_el
               (apply_ab
                  (F.of_float (Iarray.get a_el k))
                  (F.of_float (Iarray.get b_el k))
                  pa
                  pb);
          acc_cp
          <- F.sub
               acc_cp
               (apply_ab
                  (F.of_float (Iarray.get a_cp k))
                  (F.of_float (Iarray.get b_cp k))
                  pa
                  pb);
          acc_fs
          <- F.sub
               acc_fs
               (apply_ab
                  (F.of_float (Iarray.get a_fs k))
                  (F.of_float (Iarray.get b_fs k))
                  pa
                  pb);
          acc_ot
          <- F.sub
               acc_ot
               (apply_ab
                  (F.of_float (Iarray.get a_ot k))
                  (F.of_float (Iarray.get b_ot k))
                  pa
                  pb))
        else m_valid <- false
      done;
      if y <= tail_cutoff
      then (
        let mutable lm_valid = false in
        let mutable lm_erfc = #0.0 in
        let mutable lm_exp = #0.0 in
        for k = 0 to min (i_start - 1) (n - 2) do
          let x0 = Iarray.get xs k in
          let x1 = Iarray.get xs (k + 1) in
          let z1m = x0 +. y in
          if z1m <= tail_cutoff
          then (
            let z2m = x1 +. y in
            let erfc1 = if lm_valid then F.to_float lm_erfc else Float.erfc z1m in
            let e1 = if lm_valid then F.to_float lm_exp else exp_neg_sq z1m in
            let erfc2 = Float.erfc z2m in
            let e2 = exp_neg_sq z2m in
            lm_erfc <- F.of_float erfc2;
            lm_exp <- F.of_float e2;
            lm_valid <- true;
            let h0 = 0.5 *. (erfc1 -. erfc2) in
            let #(h0, h1, h2, h3, h4) = moments_from_h0_exp z1m z2m h0 e1 e2 in
            let #(pa, pb) =
              poly_minus_ab ~two_y ~y2 ~four_y ~six_y2 ~four_y3 ~y4 ~h0 ~h1 ~h2 ~h3 ~h4
            in
            acc_el
            <- F.sub
                 acc_el
                 (apply_ab
                    (F.of_float (Iarray.get a_el k))
                    (F.of_float (Iarray.get b_el k))
                    pa
                    pb);
            acc_cp
            <- F.sub
                 acc_cp
                 (apply_ab
                    (F.of_float (Iarray.get a_cp k))
                    (F.of_float (Iarray.get b_cp k))
                    pa
                    pb);
            acc_fs
            <- F.sub
                 acc_fs
                 (apply_ab
                    (F.of_float (Iarray.get a_fs k))
                    (F.of_float (Iarray.get b_fs k))
                    pa
                    pb);
            acc_ot
            <- F.sub
                 acc_ot
                 (apply_ab
                    (F.of_float (Iarray.get a_ot k))
                    (F.of_float (Iarray.get b_ot k))
                    pa
                    pb))
          else lm_valid <- false
        done);
      let xn = Iarray.get xs (n - 1) in
      let z_hi_p = xn -. y in
      if z_hi_p <= tail_cutoff
      then (
        let #(h0, h1, h2, _, _) = moments_inf (F.of_float z_hi_p) in
        let pa = F.add h2 (F.add (F.mul two_y h1) (F.mul y2 h0)) in
        acc_el <- F.add acc_el (F.mul (F.of_float (Iarray.get y_el (n - 1))) pa);
        acc_cp <- F.add acc_cp (F.mul (F.of_float (Iarray.get y_cp (n - 1))) pa);
        acc_fs <- F.add acc_fs (F.mul (F.of_float (Iarray.get y_fs (n - 1))) pa);
        acc_ot <- F.add acc_ot (F.mul (F.of_float (Iarray.get y_ot (n - 1))) pa));
      let z_hi_m = xn +. y in
      if z_hi_m <= tail_cutoff
      then (
        let #(h0, h1, h2, _, _) = moments_inf (F.of_float z_hi_m) in
        let pa = F.add (F.sub h2 (F.mul two_y h1)) (F.mul y2 h0) in
        acc_el <- F.sub acc_el (F.mul (F.of_float (Iarray.get y_el (n - 1))) pa);
        acc_cp <- F.sub acc_cp (F.mul (F.of_float (Iarray.get y_cp (n - 1))) pa);
        acc_fs <- F.sub acc_fs (F.mul (F.of_float (Iarray.get y_fs (n - 1))) pa);
        acc_ot <- F.sub acc_ot (F.mul (F.of_float (Iarray.get y_ot (n - 1))) pa));
      let inv_y2 = 1.0 /. (y *. y) in
      let el = Float.max 0.0 (F.to_float acc_el *. inv_y2) in
      let cp = Float.max 0.0 (F.to_float acc_cp *. inv_y2) in
      let fs = Float.max 0.0 (F.to_float acc_fs *. inv_y2) in
      let ot = Float.max 0.0 (F.to_float acc_ot *. inv_y2) in
      #( F.of_float (el +. cp +. fs +. ot)
       , F.of_float el
       , F.of_float cp
       , F.of_float fs
       , F.of_float ot )))
;;

let broaden_chunk_i
  ~(xs_i : float iarray)
  ~(y_el_i : float iarray)
  ~(y_cp_i : float iarray)
  ~(y_fs_i : float iarray)
  ~(y_ot_i : float iarray)
  ~(sc_i : seg_coeffs_4_i)
  ~(init_e_i : float iarray)
  ~(alpha : float)
  ~(err : float)
  ~(k_lo : int)
  ~(k_hi : int)
  ~(include_last : bool)
  : (broad_chunk_out, Atome_error.Reconr.t) result
  =
  let err_floor = 1e-10 in
  let err_floor_scaled = err_floor /. err in
  let max_depth = 60 in
  let n_local = k_hi - k_lo + 1 in
  let init_tot = Array.make n_local 0.0 in
  let init_el = Array.make n_local 0.0 in
  let init_cp = Array.make n_local 0.0 in
  let init_fs = Array.make n_local 0.0 in
  let init_ot = Array.make n_local 0.0 in
  for i = 0 to n_local - 1 do
    let e = Iarray.get init_e_i (k_lo + i) in
    let #(t, el, cp, fs, ot) =
      broaden_4_xs_i xs_i y_el_i y_cp_i y_fs_i y_ot_i sc_i alpha e
    in
    init_tot.(i) <- F.to_float t;
    init_el.(i) <- F.to_float el;
    init_cp.(i) <- F.to_float cp;
    init_fs.(i) <- F.to_float fs;
    init_ot.(i) <- F.to_float ot
  done;
  let cap = max 64 (n_local + max 64 (n_local / 4)) in
  let acc =
    { out_e = Array.make cap 0.0
    ; out_tot = Array.make cap 0.0
    ; out_el = Array.make cap 0.0
    ; out_cp = Array.make cap 0.0
    ; out_fs = Array.make cap 0.0
    ; out_ot = Array.make cap 0.0
    ; n_out = 0
    ; splits = 0
    ; max_rel = 0.0
    }
  in
  let[@inline] push
    (e : float#)
    (t : float#)
    (el : float#)
    (cp : float#)
    (fs : float#)
    (ot : float#)
    =
    let n_cur = acc.n_out in
    if n_cur = Array.length acc.out_e
    then (
      let nc = n_cur * 2 in
      let grow a =
        let na = Array.make nc 0.0 in
        Array.blit a 0 na 0 n_cur;
        na
      in
      acc.out_e <- grow acc.out_e;
      acc.out_tot <- grow acc.out_tot;
      acc.out_el <- grow acc.out_el;
      acc.out_cp <- grow acc.out_cp;
      acc.out_fs <- grow acc.out_fs;
      acc.out_ot <- grow acc.out_ot);
    acc.out_e.(n_cur) <- F.to_float e;
    acc.out_tot.(n_cur) <- F.to_float t;
    acc.out_el.(n_cur) <- F.to_float el;
    acc.out_cp.(n_cur) <- F.to_float cp;
    acc.out_fs.(n_cur) <- F.to_float fs;
    acc.out_ot.(n_cur) <- F.to_float ot;
    acc.n_out <- n_cur + 1
  in
  let rec bisect
    (e0 : float#)
    (t0 : float#)
    (el0 : float#)
    (cp0 : float#)
    (fs0 : float#)
    (ot0 : float#)
    (e1 : float#)
    (t1 : float#)
    (el1 : float#)
    (cp1 : float#)
    (fs1 : float#)
    (ot1 : float#)
    depth
    : Atome_error.Reconr.t option
    =
    let mid = F.mul #0.5 (F.add e0 e1) in
    let midf = F.to_float mid in
    if midf <= F.to_float e0 || midf >= F.to_float e1
    then (
      push e0 t0 el0 cp0 fs0 ot0;
      None)
    else (
      let #(tm_u, elm_u, cpm_u, fsm_u, otm_u) =
        broaden_4_xs_i xs_i y_el_i y_cp_i y_fs_i y_ot_i sc_i alpha midf
      in
      let tm = F.to_float tm_u in
      if not (Float.is_finite tm)
      then
        Some
          (Atome_error.Reconr.Linearization_failed
             { energy_ev = mid
             ; err = F.of_float Float.infinity
             ; tolerance = F.of_float err
             })
      else (
        let t_lin = 0.5 *. (F.to_float t0 +. F.to_float t1) in
        let abs_err = abs_float (tm -. t_lin) in
        let tolerance = (err *. abs_float tm) +. err_floor in
        let chan_floor = 1e-6 in
        let cpm = F.to_float cpm_u in
        let fsm = F.to_float fsm_u in
        let cp_bad =
          abs_float (cpm -. (0.5 *. (F.to_float cp0 +. F.to_float cp1)))
          > (err *. abs_float cpm) +. chan_floor
        in
        let fs_bad =
          abs_float (fsm -. (0.5 *. (F.to_float fs0 +. F.to_float fs1)))
          > (err *. abs_float fsm) +. chan_floor
        in
        if abs_err > tolerance || cp_bad || fs_bad
        then
          if depth >= max_depth
          then
            Some
              (Atome_error.Reconr.Linearization_failed
                 { energy_ev = mid
                 ; err = F.of_float abs_err
                 ; tolerance = F.of_float tolerance
                 })
          else (
            acc.splits <- acc.splits + 1;
            match
              bisect e0 t0 el0 cp0 fs0 ot0 mid tm_u elm_u cpm_u fsm_u otm_u (depth + 1)
            with
            | Some _ as e -> e
            | None ->
              bisect mid tm_u elm_u cpm_u fsm_u otm_u e1 t1 el1 cp1 fs1 ot1 (depth + 1))
        else (
          let rel_err = abs_err /. (abs_float tm +. err_floor_scaled) in
          if rel_err > acc.max_rel then acc.max_rel <- rel_err;
          push e0 t0 el0 cp0 fs0 ot0;
          None)))
  in
  let mutable run_err = None in
  let mutable k = 0 in
  while k < n_local - 1 && Option.is_none run_err do
    run_err
    <- bisect
         (F.of_float (Iarray.get init_e_i (k_lo + k)))
         (F.of_float init_tot.(k))
         (F.of_float init_el.(k))
         (F.of_float init_cp.(k))
         (F.of_float init_fs.(k))
         (F.of_float init_ot.(k))
         (F.of_float (Iarray.get init_e_i (k_lo + k + 1)))
         (F.of_float init_tot.(k + 1))
         (F.of_float init_el.(k + 1))
         (F.of_float init_cp.(k + 1))
         (F.of_float init_fs.(k + 1))
         (F.of_float init_ot.(k + 1))
         0;
    k <- k + 1
  done;
  match run_err with
  | Some r_err -> Error r_err
  | None ->
    if include_last
    then (
      let last = n_local - 1 in
      push
        (F.of_float (Iarray.get init_e_i k_hi))
        (F.of_float init_tot.(last))
        (F.of_float init_el.(last))
        (F.of_float init_cp.(last))
        (F.of_float init_fs.(last))
        (F.of_float init_ot.(last)));
    Ok
      { bc_e = acc.out_e
      ; bc_tot = acc.out_tot
      ; bc_el = acc.out_el
      ; bc_cp = acc.out_cp
      ; bc_fs = acc.out_fs
      ; bc_ot = acc.out_ot
      ; bc_n = acc.n_out
      ; bc_splits = acc.splits
      ; bc_max_rel = acc.max_rel
      }
;;

let broaden_nuclide_par
  ~(domains : int)
  ~(awr : float)
  ~(t_ref_k : float)
  ~(t_target_k : float)
  ~(cfg : Njoy_pipeline.broadr_config)
  (nuc : Reconr.reconstructed_nuclide)
  : (Reconr.reconstructed_nuclide, E.t) result
  =
  if (not (Float.is_finite awr)) || awr <= 0.0
  then err_invalid_awr awr
  else if (not (Float.is_finite t_ref_k))
          || (not (Float.is_finite t_target_k))
          || t_ref_k < 0.0
          || t_target_k < t_ref_k
  then err_invalid_temp ~t_ref_k ~t_target_k
  else if (not (Float.is_finite cfg.err)) || cfg.err <= 0.0
  then err_invalid_tol cfg.err
  else (
    match validate_grid nuc.total.grid with
    | Error e -> Error e
    | Ok () ->
      let delta_t = t_target_k -. t_ref_k in
      if delta_t = 0.0
      then Ok nuc
      else (
        let es = nuc.total.grid.energies_ev in
        let n = Array.length es in
        let alpha = awr /. (k_boltzmann_ev_per_k *. delta_t) in
        let xs = Array.make n 0.0 in
        for i = 0 to n - 1 do
          xs.(i) <- sqrt (alpha *. Float.max 0.0 es.(i))
        done;
        let sc =
          precompute_seg_coeffs_4
            xs
            nuc.elastic.sigma_b
            nuc.capture.sigma_b
            nuc.fission.sigma_b
            nuc.other.sigma_b
        in
        let emax_b = Units.to_float cfg.emax_ev in
        let e_lo = es.(0) in
        let e_hi = Float.min es.(n - 1) emax_b in
        let eval_all e =
          if e > emax_b
          then (
            let eu = F.of_float e in
            let el = F.to_float (Reconr.eval_linear_u nuc.elastic eu) in
            let cp = F.to_float (Reconr.eval_linear_u nuc.capture eu) in
            let fs = F.to_float (Reconr.eval_linear_u nuc.fission eu) in
            let ot = F.to_float (Reconr.eval_linear_u nuc.other eu) in
            #( F.of_float (el +. cp +. fs +. ot)
             , F.of_float el
             , F.of_float cp
             , F.of_float fs
             , F.of_float ot ))
          else
            broaden_4_xs
              xs
              nuc.elastic.sigma_b
              nuc.capture.sigma_b
              nuc.fission.sigma_b
              nuc.other.sigma_b
              sc
              alpha
              e
        in
        if e_hi <= e_lo
        then (
          let es_c = Array.copy es in
          Ok
            { Reconr.total =
                { Reconr.grid =
                    { energies_ev = es_c; sigma_b = Array.copy nuc.total.grid.sigma_b }
                ; n_intervals_split = 0
                ; max_rel_error = 0.0
                }
            ; elastic = { energies_ev = es_c; sigma_b = Array.copy nuc.elastic.sigma_b }
            ; capture = { energies_ev = es_c; sigma_b = Array.copy nuc.capture.sigma_b }
            ; fission = { energies_ev = es_c; sigma_b = Array.copy nuc.fission.sigma_b }
            ; other = { energies_ev = es_c; sigma_b = Array.copy nuc.other.sigma_b }
            })
        else (
          let err = cfg.err in
          let mutable n_lo = 0 in
          for i = 0 to n - 1 do
            if es.(i) <= e_hi then n_lo <- n_lo + 1
          done;
          let n_lo = n_lo in
          let init_n = if n_lo > 0 && es.(n_lo - 1) = e_hi then n_lo else n_lo + 1 in
          let init_e = Array.make init_n 0.0 in
          for i = 0 to n_lo - 1 do
            init_e.(i) <- es.(i)
          done;
          if init_n > n_lo then init_e.(n_lo) <- e_hi;
          let n_intervals = init_n - 1 in
          let finalize chunks =
            let nc = Array.length chunks in
            let mutable n_lin = 0 in
            let mutable total_splits = 0 in
            let mutable max_rel = 0.0 in
            for ci = 0 to nc - 1 do
              let c = chunks.(ci) in
              n_lin <- n_lin + c.bc_n;
              total_splits <- total_splits + c.bc_splits;
              if c.bc_max_rel > max_rel then max_rel <- c.bc_max_rel
            done;
            let mutable n_tail = 0 in
            if es.(n - 1) > emax_b
            then
              for i = n_lo to n - 1 do
                if es.(i) > e_hi then n_tail <- n_tail + 1
              done;
            let n_final = n_lin + n_tail in
            let grid_es = Array.make n_final 0.0 in
            let out_tot = Array.make n_final 0.0 in
            let out_el = Array.make n_final 0.0 in
            let out_cp = Array.make n_final 0.0 in
            let out_fs = Array.make n_final 0.0 in
            let out_ot = Array.make n_final 0.0 in
            let mutable pos = 0 in
            for ci = 0 to nc - 1 do
              let c = chunks.(ci) in
              let len = c.bc_n in
              if len > 0
              then (
                Array.blit c.bc_e 0 grid_es pos len;
                Array.blit c.bc_tot 0 out_tot pos len;
                Array.blit c.bc_el 0 out_el pos len;
                Array.blit c.bc_cp 0 out_cp pos len;
                Array.blit c.bc_fs 0 out_fs pos len;
                Array.blit c.bc_ot 0 out_ot pos len;
                pos <- pos + len)
            done;
            if n_tail > 0
            then
              for i = n_lo to n - 1 do
                let e = es.(i) in
                if e > e_hi
                then (
                  let #(t, el, cp, fs, ot) = eval_all e in
                  grid_es.(pos) <- e;
                  out_tot.(pos) <- F.to_float t;
                  out_el.(pos) <- F.to_float el;
                  out_cp.(pos) <- F.to_float cp;
                  out_fs.(pos) <- F.to_float fs;
                  out_ot.(pos) <- F.to_float ot;
                  pos <- pos + 1)
              done;
            Ok
              { Reconr.total =
                  { Reconr.grid = { energies_ev = grid_es; sigma_b = out_tot }
                  ; n_intervals_split = total_splits
                  ; max_rel_error = max_rel
                  }
              ; elastic = { energies_ev = grid_es; sigma_b = out_el }
              ; capture = { energies_ev = grid_es; sigma_b = out_cp }
              ; fission = { energies_ev = grid_es; sigma_b = out_fs }
              ; other = { energies_ev = grid_es; sigma_b = out_ot }
              }
          in
          if domains <= 1 || n < 64 || n_intervals < 2
          then (
            let err_floor = 1e-10 in
            let err_floor_scaled = err_floor /. err in
            let max_depth = 60 in
            let init_tot = Array.make init_n 0.0 in
            let init_el = Array.make init_n 0.0 in
            let init_cp = Array.make init_n 0.0 in
            let init_fs = Array.make init_n 0.0 in
            let init_ot = Array.make init_n 0.0 in
            for i = 0 to init_n - 1 do
              let #(t, el, cp, fs, ot) = eval_all init_e.(i) in
              init_tot.(i) <- F.to_float t;
              init_el.(i) <- F.to_float el;
              init_cp.(i) <- F.to_float cp;
              init_fs.(i) <- F.to_float fs;
              init_ot.(i) <- F.to_float ot
            done;
            let cap = max 64 (init_n + max 64 (init_n / 4) + (n - n_lo)) in
            let acc =
              { out_e = Array.make cap 0.0
              ; out_tot = Array.make cap 0.0
              ; out_el = Array.make cap 0.0
              ; out_cp = Array.make cap 0.0
              ; out_fs = Array.make cap 0.0
              ; out_ot = Array.make cap 0.0
              ; n_out = 0
              ; splits = 0
              ; max_rel = 0.0
              }
            in
            let[@inline] push
              (e : float#)
              (t : float#)
              (el : float#)
              (cp : float#)
              (fs : float#)
              (ot : float#)
              =
              let n_cur = acc.n_out in
              if n_cur = Array.length acc.out_e
              then (
                let nc = n_cur * 2 in
                let grow a =
                  let na = Array.make nc 0.0 in
                  Array.blit a 0 na 0 n_cur;
                  na
                in
                acc.out_e <- grow acc.out_e;
                acc.out_tot <- grow acc.out_tot;
                acc.out_el <- grow acc.out_el;
                acc.out_cp <- grow acc.out_cp;
                acc.out_fs <- grow acc.out_fs;
                acc.out_ot <- grow acc.out_ot);
              acc.out_e.(n_cur) <- F.to_float e;
              acc.out_tot.(n_cur) <- F.to_float t;
              acc.out_el.(n_cur) <- F.to_float el;
              acc.out_cp.(n_cur) <- F.to_float cp;
              acc.out_fs.(n_cur) <- F.to_float fs;
              acc.out_ot.(n_cur) <- F.to_float ot;
              acc.n_out <- n_cur + 1
            in
            let rec bisect
              (e0 : float#)
              (t0 : float#)
              (el0 : float#)
              (cp0 : float#)
              (fs0 : float#)
              (ot0 : float#)
              (e1 : float#)
              (t1 : float#)
              (el1 : float#)
              (cp1 : float#)
              (fs1 : float#)
              (ot1 : float#)
              depth
              : Atome_error.Reconr.t option
              =
              let mid = F.mul #0.5 (F.add e0 e1) in
              let midf = F.to_float mid in
              if midf <= F.to_float e0 || midf >= F.to_float e1
              then (
                push e0 t0 el0 cp0 fs0 ot0;
                None)
              else (
                let #(tm_u, elm_u, cpm_u, fsm_u, otm_u) = eval_all midf in
                let tm = F.to_float tm_u in
                if not (Float.is_finite tm)
                then
                  Some
                    (Atome_error.Reconr.Linearization_failed
                       { energy_ev = mid
                       ; err = F.of_float Float.infinity
                       ; tolerance = F.of_float err
                       })
                else (
                  let t_lin = 0.5 *. (F.to_float t0 +. F.to_float t1) in
                  let abs_err = abs_float (tm -. t_lin) in
                  let tolerance = (err *. abs_float tm) +. err_floor in
                  let chan_floor = 1e-6 in
                  let cpm = F.to_float cpm_u in
                  let fsm = F.to_float fsm_u in
                  let cp_bad =
                    abs_float (cpm -. (0.5 *. (F.to_float cp0 +. F.to_float cp1)))
                    > (err *. abs_float cpm) +. chan_floor
                  in
                  let fs_bad =
                    abs_float (fsm -. (0.5 *. (F.to_float fs0 +. F.to_float fs1)))
                    > (err *. abs_float fsm) +. chan_floor
                  in
                  if abs_err > tolerance || cp_bad || fs_bad
                  then
                    if depth >= max_depth
                    then
                      Some
                        (Atome_error.Reconr.Linearization_failed
                           { energy_ev = mid
                           ; err = F.of_float abs_err
                           ; tolerance = F.of_float tolerance
                           })
                    else (
                      acc.splits <- acc.splits + 1;
                      match
                        bisect
                          e0
                          t0
                          el0
                          cp0
                          fs0
                          ot0
                          mid
                          tm_u
                          elm_u
                          cpm_u
                          fsm_u
                          otm_u
                          (depth + 1)
                      with
                      | Some _ as e -> e
                      | None ->
                        bisect
                          mid
                          tm_u
                          elm_u
                          cpm_u
                          fsm_u
                          otm_u
                          e1
                          t1
                          el1
                          cp1
                          fs1
                          ot1
                          (depth + 1))
                  else (
                    let rel_err = abs_err /. (abs_float tm +. err_floor_scaled) in
                    if rel_err > acc.max_rel then acc.max_rel <- rel_err;
                    push e0 t0 el0 cp0 fs0 ot0;
                    None)))
            in
            let mutable run_err = None in
            let mutable k = 0 in
            while k < init_n - 1 && Option.is_none run_err do
              run_err
              <- bisect
                   (F.of_float init_e.(k))
                   (F.of_float init_tot.(k))
                   (F.of_float init_el.(k))
                   (F.of_float init_cp.(k))
                   (F.of_float init_fs.(k))
                   (F.of_float init_ot.(k))
                   (F.of_float init_e.(k + 1))
                   (F.of_float init_tot.(k + 1))
                   (F.of_float init_el.(k + 1))
                   (F.of_float init_cp.(k + 1))
                   (F.of_float init_fs.(k + 1))
                   (F.of_float init_ot.(k + 1))
                   0;
              k <- k + 1
            done;
            match run_err with
            | Some r_err -> Error (E.Reconr_error r_err)
            | None ->
              let last = init_n - 1 in
              push
                (F.of_float init_e.(last))
                (F.of_float init_tot.(last))
                (F.of_float init_el.(last))
                (F.of_float init_cp.(last))
                (F.of_float init_fs.(last))
                (F.of_float init_ot.(last));
              finalize
                [| { bc_e = acc.out_e
                   ; bc_tot = acc.out_tot
                   ; bc_el = acc.out_el
                   ; bc_cp = acc.out_cp
                   ; bc_fs = acc.out_fs
                   ; bc_ot = acc.out_ot
                   ; bc_n = acc.n_out
                   ; bc_splits = acc.splits
                   ; bc_max_rel = acc.max_rel
                   }
                |])
          else (
            let xs_i = Iarray.of_array xs in
            let y_el_i = Iarray.of_array nuc.elastic.sigma_b in
            let y_cp_i = Iarray.of_array nuc.capture.sigma_b in
            let y_fs_i = Iarray.of_array nuc.fission.sigma_b in
            let y_ot_i = Iarray.of_array nuc.other.sigma_b in
            let sc_i =
              { ai_el = Iarray.of_array sc.a_el
              ; bi_el = Iarray.of_array sc.b_el
              ; ai_cp = Iarray.of_array sc.a_cp
              ; bi_cp = Iarray.of_array sc.b_cp
              ; ai_fs = Iarray.of_array sc.a_fs
              ; bi_fs = Iarray.of_array sc.b_fs
              ; ai_ot = Iarray.of_array sc.a_ot
              ; bi_ot = Iarray.of_array sc.b_ot
              }
            in
            let init_e_i = Iarray.of_array init_e in
            let n_chunks = min n_intervals (domains * 4) in
            let chunk_ids = Iarray.init n_chunks (fun ci -> ci) in
            let results =
              Par_endf.map
                ~domains
                (fun (ci : int) ->
                  let k_lo = ci * n_intervals / n_chunks in
                  let k_hi = (ci + 1) * n_intervals / n_chunks in
                  let include_last = ci = n_chunks - 1 in
                  broaden_chunk_i
                    ~xs_i
                    ~y_el_i
                    ~y_cp_i
                    ~y_fs_i
                    ~y_ot_i
                    ~sc_i
                    ~init_e_i
                    ~alpha
                    ~err
                    ~k_lo
                    ~k_hi
                    ~include_last)
                chunk_ids
            in
            let rec collect ci acc =
              if ci >= n_chunks
              then Ok (Array.of_list (List.rev acc))
              else (
                match results.(ci) with
                | Ok (Ok c) -> collect (ci + 1) (c :: acc)
                | Ok (Error r_err) -> Error (E.Reconr_error r_err)
                | Error exn -> raise exn)
            in
            match collect 0 [] with
            | Error e -> Error e
            | Ok chunks -> finalize chunks))))
;;

let broaden_nuclide
  ~(awr : float)
  ~(t_ref_k : float)
  ~(t_target_k : float)
  ~(cfg : Njoy_pipeline.broadr_config)
  (nuc : Reconr.reconstructed_nuclide)
  : (Reconr.reconstructed_nuclide, E.t) result
  =
  broaden_nuclide_par ~domains:1 ~awr ~t_ref_k ~t_target_k ~cfg nuc
;;

let broaden_temperatures_par
  ~(domains : int)
  ~(awr : float)
  ~(t_ref_k : float)
  ~(cfg : Njoy_pipeline.broadr_config)
  (nuc : Reconr.reconstructed_nuclide)
  : ((Units.kelvin Units.qty * Reconr.reconstructed_nuclide) array, E.t) result
  =
  let nt = Array.length cfg.temps_k in
  let rec loop i cur_t cur_nuc acc =
    if i >= nt
    then Ok (Array.of_list (List.rev acc))
    else (
      let tgt_q = cfg.temps_k.(i) in
      let tgt_t = Units.to_float tgt_q in
      match
        broaden_nuclide_par ~domains ~awr ~t_ref_k:cur_t ~t_target_k:tgt_t ~cfg cur_nuc
      with
      | Error e -> Error e
      | Ok next_nuc ->
        let thinned =
          Reconr.thin_nuclide next_nuc ~err:(cfg.err *. 0.05) ~err_floor:1e-8
        in
        loop (i + 1) tgt_t thinned ((tgt_q, thinned) :: acc))
  in
  loop 0 t_ref_k nuc []
;;

let broaden_temperatures
  ~(awr : float)
  ~(t_ref_k : float)
  ~(cfg : Njoy_pipeline.broadr_config)
  (nuc : Reconr.reconstructed_nuclide)
  : ((Units.kelvin Units.qty * Reconr.reconstructed_nuclide) array, E.t) result
  =
  broaden_temperatures_par ~domains:1 ~awr ~t_ref_k ~cfg nuc
;;
