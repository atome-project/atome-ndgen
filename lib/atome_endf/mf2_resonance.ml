(* SPDX-License-Identifier: MIT *)

open Atome_units
module F = Stdlib_upstream_compatible.Float_u
module E = Atome_error.Mf2_resonance
module R = Atome_error.Endf_record

(* - types section - *)

type formalism =
  | Slbw
  | Mlbw
  | Reich_moore
  | Rml

type bw_resonance =
  { er_ev : Units.ev Units.qty
  ; aj : float
  ; gt_ev : float
  ; gn_ev : float
  ; gg_ev : float
  ; gf_ev : float
  }

type rm_resonance =
  { er_ev : Units.ev Units.qty
  ; aj : float
  ; gn_ev : float
  ; gg_ev : float
  ; gfa_ev : float
  ; gfb_ev : float
  }

type l_wave =
  { l : int
  ; awri : float
  ; qx_ev : float
  ; apl_1e12cm : float
  ; resonances_bw : bw_resonance array
  ; resonances_rm : rm_resonance array
  }

type rml_particle_pair =
  { ma : float
  ; mb : float
  ; za : float
  ; zb : float
  ; ia : float
  ; ib : float
  ; q_ev : float
  ; pnt : int
  ; shf : int
  ; mt : int
  ; pa : float
  ; pb : float
  }

type rml_channel =
  { ppi : int
  ; l : int
  ; sch : float
  ; bnd : float
  ; ape : float
  ; apt : float
  }

type rml_resonance =
  { er_ev : Units.ev Units.qty
  ; gammas : float array
  }

type rml_spin_group =
  { aj : float
  ; pj : float
  ; channels : rml_channel array
  ; resonances : rml_resonance array
  }

type rml_data =
  { ifg : int
  ; krm : int
  ; krl : int
  ; pairs : rml_particle_pair array
  ; spin_groups : rml_spin_group array
  }

type resolved_range =
  { e_lo_ev : Units.ev Units.qty
  ; e_hi_ev : Units.ev Units.qty
  ; formalism : formalism
  ; naps : int
  ; spin : float
  ; ap_1e12cm : float
  ; ap_tab : Endf_tab.tab1 option
  ; l_waves : l_wave array
  ; rml : rml_data option
  }

type urr_energy_point =
  { energy_ev : Units.ev Units.qty
  ; d_ev : float
  ; gx_ev : float
  ; gn_ev : float
  ; gg_ev : float
  ; gf_ev : float
  }

type urr_j_group =
  { l : int
  ; aj : float
  ; awri : float
  ; amux : float
  ; amun : float
  ; amug : float
  ; amuf : float
  ; interp : Endf_tab.interp_law
  ; points : urr_energy_point array
  }

type unresolved_range =
  { e_lo_ev : Units.ev Units.qty
  ; e_hi_ev : Units.ev Units.qty
  ; lrf : int
  ; lssf : int
  ; spin : float
  ; ap_1e12cm : float
  ; points : urr_energy_point array
  ; groups : urr_j_group array
  }

type mf2_section =
  { zai : Nuclide_id.t
  ; awr : float
  ; abn : float
  ; resolved : resolved_range array
  ; unresolved : unresolved_range array
  }

type prepared_bw_group =
  { aj : float
  ; g_j : float
  ; er : float iarray
  ; gn_over_per : float iarray
  ; shift_const : float iarray
  ; gn_over_2per : float iarray
  ; gg : float iarray
  ; gf : float iarray
  ; gg_plus_gf : float iarray
  }

type prepared_rm_group =
  { g_j : float
  ; has_fa : bool
  ; has_fb : bool
  ; dim : int
  ; er : float iarray
  ; sqrt_half_gn_over_per : float iarray
  ; amp_fa : float iarray
  ; amp_fb : float iarray
  ; half_gg : float iarray
  }

type prepared_l_wave =
  { l : int
  ; awri : float
  ; naps : int
  ; k_scale : float
  ; a_ch : float
  ; a_sc : float
  ; ap_tab_x : float iarray
  ; ap_tab_y : float iarray
  ; use_ap_tab_for_sc : bool
  ; weight_l : float
  ; sum_g : float
  ; bw_groups : prepared_bw_group iarray
  ; rm_groups : prepared_rm_group iarray
  }

type prepared_rml_channel =
  { l : int
  ; pnt : int
  ; is_fis : bool
  ; a_ch : float
  ; a_sc : float
  }

type prepared_rml_resonance =
  { er : float
  ; half_gg : float
  ; amp_const : float iarray
  ; amp_use_sqrt_pe : bool iarray
  }

type prepared_rml_spin_group =
  { g_j : float
  ; i_inc : int
  ; channels : prepared_rml_channel iarray
  ; resonances : prepared_rml_resonance iarray
  }

type prepared_rml =
  { ifg : int
  ; k_scale : float
  ; spin_groups : prepared_rml_spin_group iarray
  }

type prepared_range =
  { e_lo : float
  ; e_hi : float
  ; formalism : formalism
  ; l_waves : prepared_l_wave iarray
  ; rml : prepared_rml option
  }

type prepared_section =
  { zai : Nuclide_id.t
  ; awr : float
  ; ranges : prepared_range iarray
  }

(** Reusable caller-owned scratch workspace eliminating per-energy array allocations
    during resonance reconstruction ([SLBW]/[MLBW]/[Reich-Moore]/[RML]). *)
type eval_scratch =
  { mutable grp_j2 : int array
  ; mutable grp_aj : float array
  ; mutable grp_g : float array
  ; mutable grp_h : float array
  ; mutable grp_head : int array
  ; mutable grp_has_fa : bool array
  ; mutable grp_has_fb : bool array
  ; mutable res_next : int array
  ; r_re : float array
  ; r_im : float array
  ; m_re : float array
  ; m_im : float array
  ; w_re : float array
  ; w_im : float array
  ; amps_buf : float array
  ; mutable rml_parts : int array
  ; mutable rml_caps : int array
  ; mutable rml_p_e : float array
  ; mutable rml_phi : float array
  ; mutable rml_is_fis : bool array
  ; mutable rml_amps : float array
  ; mutable rml_r_re : float array
  ; mutable rml_r_im : float array
  ; mutable rml_m_re : float array
  ; mutable rml_m_im : float array
  ; mutable rml_a_re : float array
  ; mutable rml_a_im : float array
  ; mutable rml_w_re : float array
  ; mutable rml_w_im : float array
  ; out_buf : float array
  ; mutable out_el : float
  ; mutable out_cap : float
  ; mutable out_fis : float
  }

let make_eval_scratch () : eval_scratch =
  { grp_j2 = Array.make 16 0
  ; grp_aj = Array.make 16 0.0
  ; grp_g = Array.make 16 0.0
  ; grp_h = Array.make 16 0.0
  ; grp_head = Array.make 16 (-1)
  ; grp_has_fa = Array.make 16 false
  ; grp_has_fb = Array.make 16 false
  ; res_next = Array.make 64 (-1)
  ; r_re = Array.make 9 0.0
  ; r_im = Array.make 9 0.0
  ; m_re = Array.make 9 0.0
  ; m_im = Array.make 9 0.0
  ; w_re = Array.make 9 0.0
  ; w_im = Array.make 9 0.0
  ; amps_buf = Array.make 3 0.0
  ; rml_parts = Array.make 8 0
  ; rml_caps = Array.make 8 0
  ; rml_p_e = Array.make 8 1.0
  ; rml_phi = Array.make 8 0.0
  ; rml_is_fis = Array.make 8 false
  ; rml_amps = Array.make 8 0.0
  ; rml_r_re = Array.make 64 0.0
  ; rml_r_im = Array.make 64 0.0
  ; rml_m_re = Array.make 64 0.0
  ; rml_m_im = Array.make 64 0.0
  ; rml_a_re = Array.make 64 0.0
  ; rml_a_im = Array.make 64 0.0
  ; rml_w_re = Array.make 64 0.0
  ; rml_w_im = Array.make 64 0.0
  ; out_buf = Array.make 3 0.0
  ; out_el = 0.0
  ; out_cap = 0.0
  ; out_fis = 0.0
  }
;;

(* - internal helpers section - *)

let[@cold] err_endf (e : R.t) : ('a, E.t) result = Error (E.Endf_error e)
let[@cold] err_unsupported_l l : ('a, E.t) result = Error (E.Unsupported_l_value l)

let[@cold] err_negative_width ~idx ~width : ('a, E.t) result =
  Error (E.Negative_width { idx; width = F.of_float width })
;;

let[@cold] err_non_positive_energy e : ('a, E.t) result =
  Error (E.Non_positive_resonance_energy (F.of_float e))
;;

let[@cold] err_invalid_spin s : ('a, E.t) result = Error (E.Invalid_spin (F.of_float s))

let[@cold] err_truncated (msg : string) : ('a, E.t) result =
  Error (E.Truncated_section msg)
;;

let[@cold] err_invalid_lru lru : ('a, E.t) result = Error (E.Invalid_lru lru)
let[@cold] err_invalid_lrf lrf : ('a, E.t) result = Error (E.Invalid_lrf lrf)

let[@cold] err_unsupported_formalism lrf : ('a, E.t) result =
  Error (E.Unsupported_formalism lrf)
;;

let[@cold] err_unsupported_nro nro : ('a, E.t) result = Error (E.Unsupported_nro nro)

let[@inline] [@zero_alloc] phase_shift_l_u (l : int) (r : float#) : float# =
  match l with
  | 0 -> r
  | 1 -> F.sub r (F.of_float (atan (F.to_float r)))
  | 2 ->
    let r2 = F.mul r r in
    F.sub r (F.of_float (atan2 (F.to_float (F.mul #3.0 r)) (F.to_float (F.sub #3.0 r2))))
  | _ ->
    let rf = F.to_float r in
    let r2 = rf *. rf in
    let r4 = r2 *. r2 in
    let den2 = 9.0 +. (3.0 *. r2) +. r4 in
    let mutable p = rf *. r4 /. den2 in
    let mutable s = -.(18.0 +. (3.0 *. r2)) /. den2 in
    let mutable phi = rf -. atan2 (3.0 *. rf) (3.0 -. r2) in
    for k = 3 to l do
      let fk = float_of_int k in
      let lm_s = fk -. s in
      phi <- phi -. atan2 p lm_s;
      let denom = (lm_s *. lm_s) +. (p *. p) in
      let next_p = r2 *. p /. denom in
      let next_s = (r2 *. lm_s /. denom) -. fk in
      p <- next_p;
      s <- next_s
    done;
    F.of_float phi
;;

let[@inline] [@zero_alloc] eval_iarray_ap_u
  (xs : float iarray)
  (ys : float iarray)
  (e_ev_u : float#)
  : float#
  =
  let n = Iarray.length xs in
  if n = 0
  then #0.0
  else (
    let e = F.to_float e_ev_u in
    if e <= Iarray.get xs 0
    then F.of_float (Iarray.get ys 0)
    else if e >= Iarray.get xs (n - 1)
    then F.of_float (Iarray.get ys (n - 1))
    else (
      let mutable lo = 0 in
      let mutable hi = n - 1 in
      while hi - lo > 1 do
        let mid = (lo + hi) lsr 1 in
        if Iarray.get xs mid <= e then lo <- mid else hi <- mid
      done;
      let x0 = Iarray.get xs lo in
      let x1 = Iarray.get xs (lo + 1) in
      let y0 = Iarray.get ys lo in
      let y1 = Iarray.get ys (lo + 1) in
      if x1 <= x0
      then F.of_float y0
      else F.of_float (y0 +. ((y1 -. y0) *. (e -. x0) /. (x1 -. x0)))))
;;

let[@inline] [@zero_alloc] eval_ap_tab_clamped_u (tab : Endf_tab.tab1) (e_ev_u : float#)
  : float#
  =
  let x = tab.Endf_tab.x in
  let y = tab.Endf_tab.y in
  let n = Array.length x in
  if n = 0
  then #0.0
  else (
    let e_ev = F.to_float e_ev_u in
    if e_ev <= x.(0)
    then F.of_float y.(0)
    else if e_ev >= x.(n - 1)
    then F.of_float y.(n - 1)
    else (
      let #(ok, v) = Endf_tab.eval_tab1_fast_u tab e_ev_u in
      if ok then v else F.of_float y.(0)))
;;

let eval_ap_tab_clamped (tab : Endf_tab.tab1) (e_ev : float) : float =
  F.to_float (eval_ap_tab_clamped_u tab (F.of_float e_ev))
;;

(** Inverts a [1x1], [2x2], or [3x3] complex matrix [(m_re, m_im)] directly into
    preallocated [(w_re, w_im)] without heap allocation. Returns [true] on success,
    [false] if singular or non-finite. *)
let[@zero_alloc] invert_complex_small_into
  (n : int)
  (m_re : float array)
  (m_im : float array)
  (w_re : float array)
  (w_im : float array)
  : bool
  =
  if n = 1
  then (
    let a = m_re.(0) in
    let b = m_im.(0) in
    let mag2 = (a *. a) +. (b *. b) in
    if (not (Float.is_finite mag2)) || mag2 <= 1e-300
    then false
    else (
      let inv = 1.0 /. mag2 in
      w_re.(0) <- a *. inv;
      w_im.(0) <- -.b *. inv;
      true))
  else if n = 2
  then (
    let a_r = m_re.(0)
    and a_i = m_im.(0) in
    let b_r = m_re.(1)
    and b_i = m_im.(1) in
    let c_r = m_re.(2)
    and c_i = m_im.(2) in
    let d_r = m_re.(3)
    and d_i = m_im.(3) in
    let det_r = (a_r *. d_r) -. (a_i *. d_i) -. ((b_r *. c_r) -. (b_i *. c_i)) in
    let det_i = (a_r *. d_i) +. (a_i *. d_r) -. ((b_r *. c_i) +. (b_i *. c_r)) in
    let mag2 = (det_r *. det_r) +. (det_i *. det_i) in
    if (not (Float.is_finite mag2)) || mag2 <= 1e-300
    then false
    else (
      let inv_r = det_r /. mag2 in
      let inv_i = -.det_i /. mag2 in
      w_re.(0) <- (d_r *. inv_r) -. (d_i *. inv_i);
      w_im.(0) <- (d_r *. inv_i) +. (d_i *. inv_r);
      w_re.(1) <- (-.b_r *. inv_r) +. (b_i *. inv_i);
      w_im.(1) <- (-.b_r *. inv_i) -. (b_i *. inv_r);
      w_re.(2) <- (-.c_r *. inv_r) +. (c_i *. inv_i);
      w_im.(2) <- (-.c_r *. inv_i) -. (c_i *. inv_r);
      w_re.(3) <- (a_r *. inv_r) -. (a_i *. inv_i);
      w_im.(3) <- (a_r *. inv_i) +. (a_i *. inv_r);
      true))
  else (
    (* Gauss-Jordan with partial pivoting directly on caller-provided 3x3 scratch buffers *)
    let a0r = m_re.(0)
    and a0i = m_im.(0)
    and a1r = m_re.(1)
    and a1i = m_im.(1)
    and a2r = m_re.(2)
    and a2i = m_im.(2) in
    let b0r = m_re.(3)
    and b0i = m_im.(3)
    and b1r = m_re.(4)
    and b1i = m_im.(4)
    and b2r = m_re.(5)
    and b2i = m_im.(5) in
    let c0r = m_re.(6)
    and c0i = m_im.(6)
    and c1r = m_re.(7)
    and c1i = m_im.(7)
    and c2r = m_re.(8)
    and c2i = m_im.(8) in
    (* Cofactors of transposed matrix (adjugate) *)
    let k00r = (b1r *. c2r) -. (b1i *. c2i) -. ((b2r *. c1r) -. (b2i *. c1i)) in
    let k00i = (b1r *. c2i) +. (b1i *. c2r) -. ((b2r *. c1i) +. (b2i *. c1r)) in
    let k01r = (b2r *. c0r) -. (b2i *. c0i) -. ((b0r *. c2r) -. (b0i *. c2i)) in
    let k01i = (b2r *. c0i) +. (b2i *. c0r) -. ((b0r *. c2i) +. (b0i *. c2r)) in
    let k02r = (b0r *. c1r) -. (b0i *. c1i) -. ((b1r *. c0r) -. (b1i *. c0i)) in
    let k02i = (b0r *. c1i) +. (b0i *. c1r) -. ((b1r *. c0i) +. (b1i *. c0r)) in
    let det_r =
      (a0r *. k00r)
      -. (a0i *. k00i)
      +. ((a1r *. k01r) -. (a1i *. k01i))
      +. ((a2r *. k02r) -. (a2i *. k02i))
    in
    let det_i =
      (a0r *. k00i)
      +. (a0i *. k00r)
      +. ((a1r *. k01i) +. (a1i *. k01r))
      +. ((a2r *. k02i) +. (a2i *. k02r))
    in
    let mag2 = (det_r *. det_r) +. (det_i *. det_i) in
    if (not (Float.is_finite mag2)) || mag2 <= 1e-300
    then false
    else (
      let inv_r = det_r /. mag2 in
      let inv_i = -.det_i /. mag2 in
      let k10r = (a2r *. c1r) -. (a2i *. c1i) -. ((a1r *. c2r) -. (a1i *. c2i)) in
      let k10i = (a2r *. c1i) +. (a2i *. c1r) -. ((a1r *. c2i) +. (a1i *. c2r)) in
      let k11r = (a0r *. c2r) -. (a0i *. c2i) -. ((a2r *. c0r) -. (a2i *. c0i)) in
      let k11i = (a0r *. c2i) +. (a0i *. c2r) -. ((a2r *. c0i) +. (a2i *. c0r)) in
      let k12r = (a1r *. c0r) -. (a1i *. c0i) -. ((a0r *. c1r) -. (a0i *. c1i)) in
      let k12i = (a1r *. c0i) +. (a1i *. c0r) -. ((a0r *. c1i) +. (a0i *. c1r)) in
      let k20r = (a1r *. b2r) -. (a1i *. b2i) -. ((a2r *. b1r) -. (a2i *. b1i)) in
      let k20i = (a1r *. b2i) +. (a1i *. b2r) -. ((a2r *. b1i) +. (a2i *. b1r)) in
      let k21r = (a2r *. b0r) -. (a2i *. b0i) -. ((a0r *. b2r) -. (a0i *. b2i)) in
      let k21i = (a2r *. b0i) +. (a2i *. b0r) -. ((a0r *. b2i) +. (a0i *. b2r)) in
      let k22r = (a0r *. b1r) -. (a0i *. b1i) -. ((a1r *. b0r) -. (a1i *. b0i)) in
      let k22i = (a0r *. b1i) +. (a0i *. b1r) -. ((a1r *. b0i) +. (a1i *. b0r)) in
      w_re.(0) <- (k00r *. inv_r) -. (k00i *. inv_i);
      w_im.(0) <- (k00r *. inv_i) +. (k00i *. inv_r);
      w_re.(1) <- (k10r *. inv_r) -. (k10i *. inv_i);
      w_im.(1) <- (k10r *. inv_i) +. (k10i *. inv_r);
      w_re.(2) <- (k20r *. inv_r) -. (k20i *. inv_i);
      w_im.(2) <- (k20r *. inv_i) +. (k20i *. inv_r);
      w_re.(3) <- (k01r *. inv_r) -. (k01i *. inv_i);
      w_im.(3) <- (k01r *. inv_i) +. (k01i *. inv_r);
      w_re.(4) <- (k11r *. inv_r) -. (k11i *. inv_i);
      w_im.(4) <- (k11r *. inv_i) +. (k11i *. inv_r);
      w_re.(5) <- (k21r *. inv_r) -. (k21i *. inv_i);
      w_im.(5) <- (k21r *. inv_i) +. (k21i *. inv_r);
      w_re.(6) <- (k02r *. inv_r) -. (k02i *. inv_i);
      w_im.(6) <- (k02r *. inv_i) +. (k02i *. inv_r);
      w_re.(7) <- (k12r *. inv_r) -. (k12i *. inv_i);
      w_im.(7) <- (k12r *. inv_i) +. (k12i *. inv_r);
      w_re.(8) <- (k22r *. inv_r) -. (k22i *. inv_i);
      w_im.(8) <- (k22r *. inv_i) +. (k22i *. inv_r);
      true))
;;

(** Inverts an [n x n] complex matrix [(m_re, m_im)] into caller-owned [(w_re, w_im)]
    using Gauss-Jordan elimination with partial pivoting inside scratch [(a_re, a_im)]
    with zero heap allocation. Returns [true] on success, [false] if singular. *)
let[@zero_alloc] invert_complex_matrix_into
  (n : int)
  (m_re : float array)
  (m_im : float array)
  (a_re : float array)
  (a_im : float array)
  (w_re : float array)
  (w_im : float array)
  : bool
  =
  if n = 1
  then (
    let a = m_re.(0) in
    let b = m_im.(0) in
    let mag2 = (a *. a) +. (b *. b) in
    if (not (Float.is_finite mag2)) || mag2 <= 1e-300
    then false
    else (
      w_re.(0) <- a /. mag2;
      w_im.(0) <- -.b /. mag2;
      true))
  else (
    let nn = n * n in
    for k = 0 to nn - 1 do
      a_re.(k) <- m_re.(k);
      a_im.(k) <- m_im.(k);
      w_re.(k) <- 0.0;
      w_im.(k) <- 0.0
    done;
    for i = 0 to n - 1 do
      w_re.((i * n) + i) <- 1.0
    done;
    let mutable ok = true in
    let mutable col = 0 in
    while col < n && ok do
      let mutable best_r = col in
      let mutable best_mag = -1.0 in
      for r = col to n - 1 do
        let re = a_re.((r * n) + col) in
        let im = a_im.((r * n) + col) in
        let mag = (re *. re) +. (im *. im) in
        if mag > best_mag
        then (
          best_r <- r;
          best_mag <- mag)
      done;
      if (not (Float.is_finite best_mag)) || best_mag <= 1e-300
      then ok <- false
      else (
        if best_r <> col
        then (
          let off1 = col * n in
          let off2 = best_r * n in
          for c = 0 to n - 1 do
            let t1 = a_re.(off1 + c) in
            a_re.(off1 + c) <- a_re.(off2 + c);
            a_re.(off2 + c) <- t1;
            let t2 = a_im.(off1 + c) in
            a_im.(off1 + c) <- a_im.(off2 + c);
            a_im.(off2 + c) <- t2;
            let t3 = w_re.(off1 + c) in
            w_re.(off1 + c) <- w_re.(off2 + c);
            w_re.(off2 + c) <- t3;
            let t4 = w_im.(off1 + c) in
            w_im.(off1 + c) <- w_im.(off2 + c);
            w_im.(off2 + c) <- t4
          done);
        let p_off = col * n in
        let pr = a_re.(p_off + col) in
        let pi = a_im.(p_off + col) in
        let inv_d = 1.0 /. ((pr *. pr) +. (pi *. pi)) in
        for c = 0 to n - 1 do
          let ar = a_re.(p_off + c) in
          let ai = a_im.(p_off + c) in
          a_re.(p_off + c) <- ((ar *. pr) +. (ai *. pi)) *. inv_d;
          a_im.(p_off + c) <- ((ai *. pr) -. (ar *. pi)) *. inv_d;
          let wr = w_re.(p_off + c) in
          let wi = w_im.(p_off + c) in
          w_re.(p_off + c) <- ((wr *. pr) +. (wi *. pi)) *. inv_d;
          w_im.(p_off + c) <- ((wi *. pr) -. (wr *. pi)) *. inv_d
        done;
        for r = 0 to n - 1 do
          if r <> col
          then (
            let r_off = r * n in
            let fr = a_re.(r_off + col) in
            let fi = a_im.(r_off + col) in
            if fr <> 0.0 || fi <> 0.0
            then
              for c = 0 to n - 1 do
                let ar = a_re.(p_off + c) in
                let ai = a_im.(p_off + c) in
                a_re.(r_off + c) <- a_re.(r_off + c) -. ((fr *. ar) -. (fi *. ai));
                a_im.(r_off + c) <- a_im.(r_off + c) -. ((fr *. ai) +. (fi *. ar));
                let wr = w_re.(p_off + c) in
                let wi = w_im.(p_off + c) in
                w_re.(r_off + c) <- w_re.(r_off + c) -. ((fr *. wr) -. (fi *. wi));
                w_im.(r_off + c) <- w_im.(r_off + c) -. ((fr *. wi) +. (fi *. wr))
              done)
        done;
        col <- col + 1)
    done;
    ok)
;;

(* - constants section - *)

let pi = 4.0 *. atan 1.0

(** Wave-number constant in (10^-12 cm)^-1 eV^(-1/2):
    [k = 2.196771e-3 * (AWRI/(AWRI+1)) * sqrt(E)] in (10^-12 cm)^-1. *)
let k_constant = 2.196771e-3

(** Default scattering radius in 10^-12 cm: [a = 0.123 * AWRI^(1/3) + 0.08]. *)
let[@inline] default_scattering_radius (awri : float) : float =
  (0.123 *. (awri ** (1.0 /. 3.0))) +. 0.08
;;

(* - channel kinematics section - *)

let[@inline] [@zero_alloc] wave_number_u (awri : float#) (e_ev : float#) : float# =
  let kc = F.of_float k_constant in
  F.mul (F.mul kc (F.div awri (F.add awri #1.0))) (F.of_float (sqrt (F.to_float e_ev)))
;;

let[@inline] wave_number (awri : float) (e_ev : float) : float =
  F.to_float (wave_number_u (F.of_float awri) (F.of_float e_ev))
;;

let[@inline] effective_radius (awri : float) (ap_1e12cm : float) : float =
  if ap_1e12cm > 0.0 then ap_1e12cm else default_scattering_radius awri
;;

let[@inline] channel_radius (naps : int) (awri : float) (ap_1e12cm : float) : float =
  if (naps = 1 || naps = 2) && ap_1e12cm > 0.0
  then ap_1e12cm
  else default_scattering_radius awri
;;

let[@inline] rho (awri : float) (ap_1e12cm : float) (e_ev : float) : float =
  wave_number awri e_ev *. effective_radius awri ap_1e12cm
;;

let[@inline] [@zero_alloc] penetrability_l_u (l : int) (r : float#) : float# =
  match l with
  | 0 -> r
  | 1 ->
    let r2 = F.mul r r in
    F.div (F.mul r r2) (F.add #1.0 r2)
  | 2 ->
    let r2 = F.mul r r in
    let r4 = F.mul r2 r2 in
    F.div (F.mul r r4) (F.add (F.add #9.0 (F.mul #3.0 r2)) r4)
  | _ ->
    let rf = F.to_float r in
    let r2 = rf *. rf in
    let r4 = r2 *. r2 in
    let den2 = 9.0 +. (3.0 *. r2) +. r4 in
    let mutable p = rf *. r4 /. den2 in
    let mutable s = -.(18.0 +. (3.0 *. r2)) /. den2 in
    for k = 3 to l do
      let fk = float_of_int k in
      let lm_s = fk -. s in
      let denom = (lm_s *. lm_s) +. (p *. p) in
      let next_p = r2 *. p /. denom in
      let next_s = (r2 *. lm_s /. denom) -. fk in
      p <- next_p;
      s <- next_s
    done;
    F.of_float p
;;

let[@inline] [@zero_alloc] shift_factor_l_u (l : int) (r : float#) : float# =
  match l with
  | 0 -> #0.0
  | 1 ->
    let r2 = F.mul r r in
    F.div (F.of_float (-1.0)) (F.add #1.0 r2)
  | 2 ->
    let r2 = F.mul r r in
    let r4 = F.mul r2 r2 in
    F.div (F.neg (F.add #18.0 (F.mul #3.0 r2))) (F.add (F.add #9.0 (F.mul #3.0 r2)) r4)
  | _ ->
    let rf = F.to_float r in
    let r2 = rf *. rf in
    let r4 = r2 *. r2 in
    let den2 = 9.0 +. (3.0 *. r2) +. r4 in
    let mutable p = rf *. r4 /. den2 in
    let mutable s = -.(18.0 +. (3.0 *. r2)) /. den2 in
    for k = 3 to l do
      let fk = float_of_int k in
      let lm_s = fk -. s in
      let denom = (lm_s *. lm_s) +. (p *. p) in
      let next_p = r2 *. p /. denom in
      let next_s = (r2 *. lm_s /. denom) -. fk in
      p <- next_p;
      s <- next_s
    done;
    F.of_float s
;;

let[@inline] penetrability (l : int) (r : float) : (float, E.t) result =
  if l < 0
  then err_unsupported_l l
  else Ok (F.to_float (penetrability_l_u l (F.of_float r)))
;;

let[@inline] shift_factor (l : int) (r : float) : (float, E.t) result =
  if l < 0
  then err_unsupported_l l
  else Ok (F.to_float (shift_factor_l_u l (F.of_float r)))
;;

let[@inline] phase_shift (l : int) (r : float) : (float, E.t) result =
  if l < 0
  then err_unsupported_l l
  else Ok (F.to_float (phase_shift_l_u l (F.of_float r)))
;;

(* - resonance evaluation section - *)

let[@inline] [@zero_alloc] spin_factor_u (aj : float#) (spin : float#) : float# =
  F.div (F.add (F.mul #2.0 aj) #1.0) (F.mul #2.0 (F.add (F.mul #2.0 spin) #1.0))
;;

let[@inline] spin_factor (aj : float) (spin : float) : float =
  F.to_float (spin_factor_u (F.of_float aj) (F.of_float spin))
;;

let[@cold] err_opt_non_pos (e : float) : E.t option =
  Some (E.Non_positive_resonance_energy (F.of_float e))
;;

let[@cold] err_opt_bad_l (l : int) : E.t option = Some (E.Unsupported_l_value l)
let[@cold] err_opt_trunc (msg : string) : E.t option = Some (E.Truncated_section msg)
let[@cold] err_opt_bad_formalism lrf : E.t option = Some (E.Unsupported_formalism lrf)

let[@inline] [@zero_alloc] resolve_radii_u
  ~(naps : int)
  ~(ap_tab : Endf_tab.tab1 option)
  ~(awri : float)
  ~(ap_1e12cm : float#)
  ~(apl_override : float)
  ~(e_ev_u : float#)
  : #(float# * float#)
  =
  let ap_f = F.to_float ap_1e12cm in
  match ap_tab with
  | None ->
    let ap_l = if apl_override > 0.0 then apl_override else ap_f in
    #(F.of_float (channel_radius naps awri ap_f), F.of_float (effective_radius awri ap_l))
  | Some tab ->
    let v = F.to_float (eval_ap_tab_clamped_u tab e_ev_u) in
    let ap_ef = if v > 0.0 then v else ap_f in
    let ap_l = if apl_override > 0.0 then apl_override else ap_ef in
    let a_ch =
      if naps = 1 then effective_radius awri ap_ef else channel_radius naps awri ap_f
    in
    #(F.of_float a_ch, F.of_float (effective_radius awri ap_l))
;;

let slbw_l_wave_u
  ~(scratch : eval_scratch)
  ~(naps : int)
  ~(ap_tab : Endf_tab.tab1 option)
  (lw : l_wave)
  (ap_1e12cm : float#)
  (spin : float#)
  (e_ev_u : float#)
  : E.t option
  =
  let e_ev = F.to_float e_ev_u in
  if (not (Float.is_finite e_ev)) || e_ev <= 0.0
  then err_opt_non_pos e_ev
  else if (not (Float.is_finite lw.awri)) || lw.awri <= 0.0
  then err_opt_trunc "non-positive or non-finite AWRI"
  else if lw.l < 0
  then err_opt_bad_l lw.l
  else (
    let l = lw.l in
    let #(a_ch_u, a_sc_u) =
      resolve_radii_u ~naps ~ap_tab ~awri:lw.awri ~ap_1e12cm ~apl_override:0.0 ~e_ev_u
    in
    let a_ch = F.to_float a_ch_u in
    let a_sc = F.to_float a_sc_u in
    let k = F.to_float (wave_number_u (F.of_float lw.awri) e_ev_u) in
    let phi_e = F.to_float (phase_shift_l_u l (F.of_float (k *. a_sc))) in
    let sin_phi = sin phi_e in
    let sin_sq_phi = sin_phi *. sin_phi in
    let ob = scratch.out_buf in
    if k <= 0.0
    then (
      ob.(0) <- 0.0;
      ob.(1) <- 0.0;
      ob.(2) <- 0.0;
      None)
    else (
      let pi_over_k2 = pi /. (k *. k) in
      let sigma_pot = float_of_int ((2 * l) + 1) *. (4.0 *. pi_over_k2) *. sin_sq_phi in
      let p_e = F.to_float (penetrability_l_u l (F.of_float (k *. a_ch))) in
      let s_e = F.to_float (shift_factor_l_u l (F.of_float (k *. a_ch))) in
      let sin_2phi = sin (2.0 *. phi_e) in
      let k_coeff = k_constant *. (lw.awri /. (lw.awri +. 1.0)) *. a_ch in
      let res_arr = lw.resonances_bw in
      let n = Array.length res_arr in
      let mutable acc_el = #0.0 in
      let mutable acc_cap = #0.0 in
      let mutable acc_fis = #0.0 in
      let mutable err_opt : E.t option = None in
      let mutable i = 0 in
      while i < n && Option.is_none err_opt do
        let res = res_arr.(i) in
        let er_raw = Units.to_float res.er_ev in
        let er_abs = abs_float er_raw in
        if (not (Float.is_finite er_raw)) || er_abs <= 0.0
        then err_opt <- err_opt_non_pos er_raw
        else (
          let r_ch_er = k_coeff *. sqrt er_abs in
          let p_er = F.to_float (penetrability_l_u l (F.of_float r_ch_er)) in
          if p_er <= 0.0
          then err_opt <- err_opt_non_pos er_abs
          else (
            let s_er = F.to_float (shift_factor_l_u l (F.of_float r_ch_er)) in
            let gn_e = res.gn_ev *. p_e /. p_er in
            let gt_e = gn_e +. res.gg_ev +. res.gf_ev in
            let er_shifted = er_raw +. ((s_er -. s_e) /. (2.0 *. p_er) *. res.gn_ev) in
            let g = F.to_float (spin_factor_u (F.of_float (abs_float res.aj)) spin) in
            let diff = e_ev -. er_shifted in
            let denom = (diff *. diff) +. (0.25 *. gt_e *. gt_e) in
            if denom > 0.0
            then (
              let pref = pi_over_k2 *. g /. denom in
              let el_num =
                (gn_e *. gn_e)
                -. (2.0 *. gn_e *. gt_e *. sin_sq_phi)
                +. (2.0 *. gn_e *. diff *. sin_2phi)
              in
              acc_el <- F.add acc_el (F.of_float (pref *. el_num));
              acc_cap <- F.add acc_cap (F.of_float (pref *. gn_e *. res.gg_ev));
              acc_fis <- F.add acc_fis (F.of_float (pref *. gn_e *. res.gf_ev)))));
        i <- i + 1
      done;
      if Option.is_some err_opt
      then err_opt
      else (
        ob.(0) <- sigma_pot +. F.to_float acc_el;
        ob.(1) <- F.to_float acc_cap;
        ob.(2) <- F.to_float acc_fis;
        None)))
;;

let[@cold] grow_grp_scratch (scratch : eval_scratch) (n_grp : int) =
  let new_cap = max 16 (n_grp * 2) in
  let nj = Array.make new_cap 0 in
  let na = Array.make new_cap 0.0 in
  let ng = Array.make new_cap 0.0 in
  let nh = Array.make new_cap 0.0 in
  let nhead = Array.make new_cap (-1) in
  let nfa = Array.make new_cap false in
  let nfb = Array.make new_cap false in
  Array.blit scratch.grp_j2 0 nj 0 n_grp;
  Array.blit scratch.grp_aj 0 na 0 n_grp;
  Array.blit scratch.grp_g 0 ng 0 n_grp;
  Array.blit scratch.grp_h 0 nh 0 n_grp;
  Array.blit scratch.grp_head 0 nhead 0 n_grp;
  Array.blit scratch.grp_has_fa 0 nfa 0 n_grp;
  Array.blit scratch.grp_has_fb 0 nfb 0 n_grp;
  scratch.grp_j2 <- nj;
  scratch.grp_aj <- na;
  scratch.grp_g <- ng;
  scratch.grp_h <- nh;
  scratch.grp_head <- nhead;
  scratch.grp_has_fa <- nfa;
  scratch.grp_has_fb <- nfb
;;

let[@cold] ensure_res_next_scratch (scratch : eval_scratch) (n_res : int) =
  let cap = max n_res (Array.length scratch.res_next * 2) in
  scratch.res_next <- Array.make cap (-1)
;;

let[@cold] ensure_rml_ch_scratch (scratch : eval_scratch) (nch : int) =
  let cap = max nch (Array.length scratch.rml_parts * 2) in
  scratch.rml_parts <- Array.make cap 0;
  scratch.rml_caps <- Array.make cap 0;
  scratch.rml_p_e <- Array.make cap 1.0;
  scratch.rml_phi <- Array.make cap 0.0;
  scratch.rml_is_fis <- Array.make cap false;
  scratch.rml_amps <- Array.make cap 0.0
;;

let[@cold] ensure_rml_mat_scratch (scratch : eval_scratch) (nn : int) =
  let cap = max nn (Array.length scratch.rml_r_re * 2) in
  scratch.rml_r_re <- Array.make cap 0.0;
  scratch.rml_r_im <- Array.make cap 0.0;
  scratch.rml_m_re <- Array.make cap 0.0;
  scratch.rml_m_im <- Array.make cap 0.0;
  scratch.rml_a_re <- Array.make cap 0.0;
  scratch.rml_a_im <- Array.make cap 0.0;
  scratch.rml_w_re <- Array.make cap 0.0;
  scratch.rml_w_im <- Array.make cap 0.0
;;

let mlbw_l_wave_u
  ~(scratch : eval_scratch)
  ~(naps : int)
  ~(ap_tab : Endf_tab.tab1 option)
  (lw : l_wave)
  (ap_1e12cm : float#)
  (spin : float#)
  (e_ev_u : float#)
  : E.t option
  =
  let e_ev = F.to_float e_ev_u in
  if (not (Float.is_finite e_ev)) || e_ev <= 0.0
  then err_opt_non_pos e_ev
  else if (not (Float.is_finite lw.awri)) || lw.awri <= 0.0
  then err_opt_trunc "non-positive or non-finite AWRI"
  else if lw.l < 0
  then err_opt_bad_l lw.l
  else (
    let l = lw.l in
    let #(a_ch_u, a_sc_u) =
      resolve_radii_u ~naps ~ap_tab ~awri:lw.awri ~ap_1e12cm ~apl_override:0.0 ~e_ev_u
    in
    let a_ch = F.to_float a_ch_u in
    let a_sc = F.to_float a_sc_u in
    let k = F.to_float (wave_number_u (F.of_float lw.awri) e_ev_u) in
    let phi_e = F.to_float (phase_shift_l_u l (F.of_float (k *. a_sc))) in
    let ob = scratch.out_buf in
    if k <= 0.0
    then (
      ob.(0) <- 0.0;
      ob.(1) <- 0.0;
      ob.(2) <- 0.0;
      None)
    else (
      let pi_over_k2 = pi /. (k *. k) in
      let pi_over_k2_u = F.of_float pi_over_k2 in
      let p_e = F.to_float (penetrability_l_u l (F.of_float (k *. a_ch))) in
      let s_e = F.to_float (shift_factor_l_u l (F.of_float (k *. a_ch))) in
      let k_coeff = k_constant *. (lw.awri /. (lw.awri +. 1.0)) *. a_ch in
      let spin_u = spin in
      let res_arr = lw.resonances_bw in
      let n = Array.length res_arr in
      let mutable n_grp = 0 in
      let mutable acc_cap = #0.0 in
      let mutable acc_fis = #0.0 in
      let mutable err_opt : E.t option = None in
      let mutable i = 0 in
      while i < n && Option.is_none err_opt do
        let res = res_arr.(i) in
        let er_raw = Units.to_float res.er_ev in
        let er_abs = abs_float er_raw in
        if (not (Float.is_finite er_raw)) || er_abs <= 0.0
        then err_opt <- err_opt_non_pos er_raw
        else (
          let r_ch_er = k_coeff *. sqrt er_abs in
          let p_er = F.to_float (penetrability_l_u l (F.of_float r_ch_er)) in
          if p_er <= 0.0
          then err_opt <- err_opt_non_pos er_abs
          else (
            let s_er = F.to_float (shift_factor_l_u l (F.of_float r_ch_er)) in
            let gn_e = res.gn_ev *. p_e /. p_er in
            let gt_e = gn_e +. res.gg_ev +. res.gf_ev in
            let er_shifted = er_raw +. ((s_er -. s_e) /. (2.0 *. p_er) *. res.gn_ev) in
            let g_j = F.to_float (spin_factor_u (F.of_float (abs_float res.aj)) spin_u) in
            let diff = e_ev -. er_shifted in
            let denom = (diff *. diff) +. (0.25 *. gt_e *. gt_e) in
            let mutable g_add = #0.0 in
            let mutable h_add = #0.0 in
            if denom > 0.0
            then (
              let inv_d = 1.0 /. denom in
              let gn_d = gn_e *. inv_d in
              let pg = pi_over_k2 *. g_j *. gn_d in
              acc_cap <- F.add acc_cap (F.of_float (pg *. res.gg_ev));
              acc_fis <- F.add acc_fis (F.of_float (pg *. res.gf_ev));
              g_add <- F.of_float (0.5 *. gn_d *. gt_e);
              h_add <- F.of_float (gn_d *. diff));
            let j2 = int_of_float (Float.round (2.0 *. res.aj)) in
            let grp_j2 = scratch.grp_j2 in
            let mutable found = -1 in
            let mutable g_i = 0 in
            while g_i < n_grp && found < 0 do
              if grp_j2.(g_i) = j2 then found <- g_i;
              g_i <- g_i + 1
            done;
            if found >= 0
            then (
              scratch.grp_g.(found) <- scratch.grp_g.(found) +. F.to_float g_add;
              scratch.grp_h.(found) <- scratch.grp_h.(found) +. F.to_float h_add)
            else (
              if n_grp = Array.length scratch.grp_j2 then grow_grp_scratch scratch n_grp;
              scratch.grp_j2.(n_grp) <- j2;
              scratch.grp_aj.(n_grp) <- res.aj;
              scratch.grp_g.(n_grp) <- F.to_float g_add;
              scratch.grp_h.(n_grp) <- F.to_float h_add;
              n_grp <- n_grp + 1)));
        i <- i + 1
      done;
      if Option.is_some err_opt
      then err_opt
      else (
        let sin_phi = sin phi_e in
        let two_sin_sq = 2.0 *. sin_phi *. sin_phi in
        let sin_2phi = sin (2.0 *. phi_e) in
        let grp_aj = scratch.grp_aj in
        let grp_g = scratch.grp_g in
        let grp_h = scratch.grp_h in
        let mutable sum_g = #0.0 in
        for g_i = 0 to n_grp - 1 do
          sum_g
          <- F.add sum_g (spin_factor_u (F.of_float (abs_float grp_aj.(g_i))) spin_u)
        done;
        let weight_l = float_of_int ((2 * l) + 1) in
        let rem = weight_l -. F.to_float sum_g in
        let mutable s_el = #0.0 in
        if rem >= -1e-12
        then (
          let pot_rem = F.of_float (Float.max 0.0 rem *. (4.0 *. sin_phi *. sin_phi)) in
          let mutable grp_sum = #0.0 in
          for g_i = 0 to n_grp - 1 do
            let g_j = spin_factor_u (F.of_float (abs_float grp_aj.(g_i))) spin_u in
            let re = grp_g.(g_i) -. two_sin_sq in
            let im = grp_h.(g_i) +. sin_2phi in
            grp_sum <- F.add grp_sum (F.mul g_j (F.of_float ((re *. re) +. (im *. im))))
          done;
          s_el <- F.mul pi_over_k2_u (F.add pot_rem grp_sum))
        else (
          let pot_all = F.of_float (weight_l *. (4.0 *. sin_phi *. sin_phi)) in
          let mutable grp_sum = #0.0 in
          for g_i = 0 to n_grp - 1 do
            let g_j = spin_factor_u (F.of_float (abs_float grp_aj.(g_i))) spin_u in
            let gj_amp = grp_g.(g_i) in
            let hj_amp = grp_h.(g_i) in
            grp_sum
            <- F.add
                 grp_sum
                 (F.mul
                    g_j
                    (F.of_float
                       ((gj_amp *. gj_amp)
                        +. (hj_amp *. hj_amp)
                        -. (2.0 *. two_sin_sq *. gj_amp)
                        +. (2.0 *. sin_2phi *. hj_amp))))
          done;
          s_el <- F.mul pi_over_k2_u (F.add pot_all grp_sum));
        ob.(0) <- F.to_float s_el;
        ob.(1) <- F.to_float acc_cap;
        ob.(2) <- F.to_float acc_fis;
        None)))
;;

(** Evaluates one [l]-wave block in the Reich-Moore ([LRF = 3]) reduced R-matrix formalism
    (ENDF-6 Appendix D.1.3) directly into [scratch.out_buf] with zero per-energy
    allocation. *)
let reich_moore_l_wave_u
  ~(scratch : eval_scratch)
  ~(naps : int)
  ~(ap_tab : Endf_tab.tab1 option)
  (lw : l_wave)
  (ap_1e12cm : float#)
  (spin : float#)
  (e_ev_u : float#)
  : E.t option
  =
  let e_ev = F.to_float e_ev_u in
  if (not (Float.is_finite e_ev)) || e_ev <= 0.0
  then err_opt_non_pos e_ev
  else if (not (Float.is_finite lw.awri)) || lw.awri <= 0.0
  then err_opt_trunc "non-positive or non-finite AWRI"
  else if lw.l < 0
  then err_opt_bad_l lw.l
  else (
    let l = lw.l in
    let #(a_ch_u, a_sc_u) =
      resolve_radii_u
        ~naps
        ~ap_tab
        ~awri:lw.awri
        ~ap_1e12cm
        ~apl_override:lw.apl_1e12cm
        ~e_ev_u
    in
    let a_ch = F.to_float a_ch_u in
    let a_sc = F.to_float a_sc_u in
    let k_e = F.to_float (wave_number_u (F.of_float lw.awri) e_ev_u) in
    let ob = scratch.out_buf in
    if k_e <= 0.0
    then (
      ob.(0) <- 0.0;
      ob.(1) <- 0.0;
      ob.(2) <- 0.0;
      None)
    else (
      let p_e = F.to_float (penetrability_l_u l (F.of_float (k_e *. a_ch))) in
      let phi_e = F.to_float (phase_shift_l_u l (F.of_float (k_e *. a_sc))) in
      let k_coeff = k_constant *. (lw.awri /. (lw.awri +. 1.0)) *. a_ch in
      let pi_over_k2 = pi /. (k_e *. k_e) in
      let e2phi_re = cos (-2.0 *. phi_e) in
      let e2phi_im = sin (-2.0 *. phi_e) in
      let spin_u = spin in
      let res_arr = lw.resonances_rm in
      let n_res = Array.length res_arr in
      if n_res > Array.length scratch.res_next then ensure_res_next_scratch scratch n_res;
      let res_next = scratch.res_next in
      let mutable n_grp = 0 in
      for ri = 0 to n_res - 1 do
        let r = res_arr.(ri) in
        let j2 = int_of_float (Float.round (2.0 *. r.aj)) in
        let grp_j2 = scratch.grp_j2 in
        let mutable found = -1 in
        let mutable gi = 0 in
        while gi < n_grp && found < 0 do
          if grp_j2.(gi) = j2 then found <- gi;
          gi <- gi + 1
        done;
        let g_idx =
          if found >= 0
          then found
          else (
            if n_grp = Array.length scratch.grp_j2 then grow_grp_scratch scratch n_grp;
            let k = n_grp in
            scratch.grp_j2.(k) <- j2;
            scratch.grp_aj.(k) <- r.aj;
            scratch.grp_head.(k) <- -1;
            scratch.grp_has_fa.(k) <- false;
            scratch.grp_has_fb.(k) <- false;
            n_grp <- k + 1;
            k)
        in
        if r.gfa_ev <> 0.0 then scratch.grp_has_fa.(g_idx) <- true;
        if r.gfb_ev <> 0.0 then scratch.grp_has_fb.(g_idx) <- true;
        res_next.(ri) <- scratch.grp_head.(g_idx);
        scratch.grp_head.(g_idx) <- ri
      done;
      let grp_aj = scratch.grp_aj in
      let grp_head = scratch.grp_head in
      let grp_has_fa = scratch.grp_has_fa in
      let grp_has_fb = scratch.grp_has_fb in
      let r_re = scratch.r_re in
      let r_im = scratch.r_im in
      let m_re = scratch.m_re in
      let m_im = scratch.m_im in
      let w_re = scratch.w_re in
      let w_im = scratch.w_im in
      let amps_buf = scratch.amps_buf in
      let mutable sum_g = #0.0 in
      let mutable acc_el = #0.0 in
      let mutable acc_cap = #0.0 in
      let mutable acc_fis = #0.0 in
      let mutable err_opt : E.t option = None in
      let mutable gi = 0 in
      while gi < n_grp && Option.is_none err_opt do
        let g_j =
          F.to_float (spin_factor_u (F.of_float (abs_float grp_aj.(gi))) spin_u)
        in
        let has_fa = grp_has_fa.(gi) in
        let has_fb = grp_has_fb.(gi) in
        let dim = 1 + (if has_fa then 1 else 0) + if has_fb then 1 else 0 in
        let nn = dim * dim in
        for k = 0 to nn - 1 do
          r_re.(k) <- 0.0;
          r_im.(k) <- 0.0
        done;
        let mutable ri = grp_head.(gi) in
        while ri >= 0 && Option.is_none err_opt do
          let r = res_arr.(ri) in
          let er_raw = Units.to_float r.er_ev in
          let er_abs = abs_float er_raw in
          if (not (Float.is_finite er_raw)) || er_abs <= 0.0
          then err_opt <- err_opt_non_pos er_raw
          else (
            let p_er =
              F.to_float (penetrability_l_u l (F.of_float (k_coeff *. sqrt er_abs)))
            in
            if p_er <= 0.0
            then err_opt <- err_opt_non_pos er_abs
            else (
              let gn_e = r.gn_ev *. (p_e /. p_er) in
              amps_buf.(0) <- sqrt (0.5 *. Float.max 0.0 gn_e);
              let mutable next_a = 1 in
              if has_fa
              then (
                amps_buf.(next_a)
                <- Float.copy_sign (sqrt (0.5 *. abs_float r.gfa_ev)) r.gfa_ev;
                next_a <- next_a + 1);
              if has_fb
              then
                amps_buf.(next_a)
                <- Float.copy_sign (sqrt (0.5 *. abs_float r.gfb_ev)) r.gfb_ev;
              let diff = er_raw -. e_ev in
              let half_gg = 0.5 *. r.gg_ev in
              let denom = (diff *. diff) +. (half_gg *. half_gg) in
              if denom > 0.0
              then (
                let inv_re = diff /. denom in
                let inv_im = half_gg /. denom in
                for a = 0 to dim - 1 do
                  let aa = amps_buf.(a) in
                  let row_off = a * dim in
                  for b = 0 to dim - 1 do
                    let prod = aa *. amps_buf.(b) in
                    let idx = row_off + b in
                    r_re.(idx) <- r_re.(idx) +. (prod *. inv_re);
                    r_im.(idx) <- r_im.(idx) +. (prod *. inv_im)
                  done
                done)));
          ri <- res_next.(ri)
        done;
        if Option.is_none err_opt
        then (
          (* M = I - i R: Re(M) = I + Im(R), Im(M) = -Re(R) *)
          for a = 0 to dim - 1 do
            let row_off = a * dim in
            for b = 0 to dim - 1 do
              let idx = row_off + b in
              m_re.(idx) <- (if a = b then 1.0 else 0.0) +. r_im.(idx);
              m_im.(idx) <- -.r_re.(idx)
            done
          done;
          if not (invert_complex_small_into dim m_re m_im w_re w_im)
          then err_opt <- err_opt_trunc "singular complex R-matrix"
          else (
            let z_re = (2.0 *. w_re.(0)) -. 1.0 in
            let z_im = 2.0 *. w_im.(0) in
            let u00_re = (e2phi_re *. z_re) -. (e2phi_im *. z_im) in
            let u00_im = (e2phi_re *. z_im) +. (e2phi_im *. z_re) in
            let one_m_re = 1.0 -. u00_re in
            let s_el_j =
              pi_over_k2 *. g_j *. ((one_m_re *. one_m_re) +. (u00_im *. u00_im))
            in
            (* Cancellation-free capture: 4 * Re(sum_{a,b} conj(W_{0a}) * Im(R_{ab}) * W_{0b}) *)
            let mutable cap_quad = #0.0 in
            for a = 0 to dim - 1 do
              let row_off = a * dim in
              for b = 0 to dim - 1 do
                let ir = r_im.(row_off + b) in
                if ir <> 0.0
                then
                  cap_quad
                  <- F.add
                       cap_quad
                       (F.of_float
                          (ir *. ((w_re.(a) *. w_re.(b)) +. (w_im.(a) *. w_im.(b)))))
              done
            done;
            let s_cap_j =
              pi_over_k2 *. g_j *. Float.max 0.0 (4.0 *. F.to_float cap_quad)
            in
            let mutable fis_sum = #0.0 in
            for c = 1 to dim - 1 do
              let wr = w_re.(c) in
              let wi = w_im.(c) in
              fis_sum <- F.add fis_sum (F.of_float (4.0 *. ((wr *. wr) +. (wi *. wi))))
            done;
            let s_fis_j = pi_over_k2 *. g_j *. F.to_float fis_sum in
            sum_g <- F.add sum_g (F.of_float g_j);
            acc_el <- F.add acc_el (F.of_float s_el_j);
            acc_cap <- F.add acc_cap (F.of_float s_cap_j);
            acc_fis <- F.add acc_fis (F.of_float s_fis_j)));
        gi <- gi + 1
      done;
      if Option.is_some err_opt
      then err_opt
      else (
        let weight_l = float_of_int ((2 * l) + 1) in
        let sin_phi = sin phi_e in
        let pot_rem =
          Float.max 0.0 (weight_l -. F.to_float sum_g)
          *. (4.0 *. pi_over_k2 *. sin_phi *. sin_phi)
        in
        ob.(0) <- pot_rem +. F.to_float acc_el;
        ob.(1) <- F.to_float acc_cap;
        ob.(2) <- F.to_float acc_fis;
        None)))
;;

(** Evaluates an R-Matrix Limited ([LRF = 7], [KRM = 3] Reich-Moore) resolved range
    directly into [scratch.out_buf] with zero per-energy allocation. *)
let eval_rml_range_u
  ~(scratch : eval_scratch)
  (rr : resolved_range)
  (rml : rml_data)
  (e_ev_u : float#)
  : E.t option
  =
  let e_ev = F.to_float e_ev_u in
  if rml.krm <> 3
  then err_opt_bad_formalism 7
  else (
    let n_pairs = Array.length rml.pairs in
    let mutable ip_inc = -1 in
    let mutable pi_i = 0 in
    while pi_i < n_pairs && ip_inc < 0 do
      if rml.pairs.(pi_i).mt = 2 then ip_inc <- pi_i;
      pi_i <- pi_i + 1
    done;
    if ip_inc < 0
    then err_opt_trunc "RML (LRF=7) missing incident elastic particle pair (MT=2)"
    else (
      let inc_pair = rml.pairs.(ip_inc) in
      let awri = if inc_pair.ma > 0.0 then inc_pair.mb /. inc_pair.ma else 1.0 in
      let k_e = F.to_float (wave_number_u (F.of_float awri) e_ev_u) in
      let ob = scratch.out_buf in
      if k_e <= 0.0
      then (
        ob.(0) <- 0.0;
        ob.(1) <- 0.0;
        ob.(2) <- 0.0;
        None)
      else (
        let pi_over_k2 = pi /. (k_e *. k_e) in
        let spin_u = F.of_float rr.spin in
        let n_sg = Array.length rml.spin_groups in
        let mutable acc_el = #0.0 in
        let mutable acc_cap = #0.0 in
        let mutable acc_fis = #0.0 in
        let mutable err_opt : E.t option = None in
        let mutable sg_idx = 0 in
        while sg_idx < n_sg && Option.is_none err_opt do
          let sg = rml.spin_groups.(sg_idx) in
          let g_j = F.to_float (spin_factor_u (F.of_float (abs_float sg.aj)) spin_u) in
          let nch = Array.length sg.channels in
          if nch > Array.length scratch.rml_parts then ensure_rml_ch_scratch scratch nch;
          let parts = scratch.rml_parts in
          let caps = scratch.rml_caps in
          let mutable m = 0 in
          let mutable n_cap = 0 in
          let mutable i_inc = -1 in
          for c = 0 to nch - 1 do
            let ppi = sg.channels.(c).ppi - 1 in
            if ppi >= 0 && ppi < n_pairs
            then
              if rml.pairs.(ppi).mt = 102
              then (
                caps.(n_cap) <- c;
                n_cap <- n_cap + 1)
              else (
                if ppi = ip_inc && i_inc < 0 then i_inc <- m;
                parts.(m) <- c;
                m <- m + 1)
          done;
          if i_inc >= 0
          then (
            let p_e_arr = scratch.rml_p_e in
            let phi_arr = scratch.rml_phi in
            let is_fis = scratch.rml_is_fis in
            let mutable ch_k = 0 in
            while ch_k < m && Option.is_none err_opt do
              let ch = sg.channels.(parts.(ch_k)) in
              let pair = rml.pairs.(ch.ppi - 1) in
              is_fis.(ch_k) <- pair.mt = 18 || pair.mt = 19;
              if pair.pnt = 0
              then (
                p_e_arr.(ch_k) <- 1.0;
                phi_arr.(ch_k) <- 0.0)
              else if ch.l < 0
              then err_opt <- err_opt_bad_l ch.l
              else (
                let a_ch = effective_radius awri ch.apt in
                let a_sc = effective_radius awri ch.ape in
                p_e_arr.(ch_k)
                <- F.to_float (penetrability_l_u ch.l (F.of_float (k_e *. a_ch)));
                phi_arr.(ch_k)
                <- F.to_float (phase_shift_l_u ch.l (F.of_float (k_e *. a_sc))));
              ch_k <- ch_k + 1
            done;
            if Option.is_none err_opt
            then (
              let mm = m * m in
              if mm > Array.length scratch.rml_r_re then ensure_rml_mat_scratch scratch mm;
              let r_re = scratch.rml_r_re in
              let r_im = scratch.rml_r_im in
              let amps = scratch.rml_amps in
              for k = 0 to mm - 1 do
                r_re.(k) <- 0.0;
                r_im.(k) <- 0.0
              done;
              let n_res = Array.length sg.resonances in
              let mutable r_idx = 0 in
              while r_idx < n_res && Option.is_none err_opt do
                let res = sg.resonances.(r_idx) in
                let er_raw = Units.to_float res.er_ev in
                let er_abs = abs_float er_raw in
                if (not (Float.is_finite er_raw)) || er_abs <= 0.0
                then err_opt <- err_opt_non_pos er_raw
                else (
                  let mutable gg = #0.0 in
                  for ci = 0 to n_cap - 1 do
                    gg <- F.add gg (F.of_float (abs_float res.gammas.(caps.(ci))))
                  done;
                  let mutable k = 0 in
                  while k < m && Option.is_none err_opt do
                    let p_idx = parts.(k) in
                    let ch = sg.channels.(p_idx) in
                    let pair = rml.pairs.(ch.ppi - 1) in
                    let gval = res.gammas.(p_idx) in
                    if pair.pnt = 0
                    then amps.(k) <- Float.copy_sign (sqrt (0.5 *. abs_float gval)) gval
                    else if rml.ifg = 0
                    then amps.(k) <- gval *. sqrt (Float.max 0.0 p_e_arr.(k))
                    else if ch.l < 0
                    then err_opt <- err_opt_bad_l ch.l
                    else (
                      let a_ch = effective_radius awri ch.apt in
                      let k_er =
                        F.to_float (wave_number_u (F.of_float awri) (F.of_float er_abs))
                      in
                      let p_er =
                        F.to_float (penetrability_l_u ch.l (F.of_float (k_er *. a_ch)))
                      in
                      let ratio = if p_er > 0.0 then p_e_arr.(k) /. p_er else 1.0 in
                      amps.(k)
                      <- Float.copy_sign (sqrt (0.5 *. abs_float gval *. ratio)) gval);
                    k <- k + 1
                  done;
                  if Option.is_none err_opt
                  then (
                    let diff = er_raw -. e_ev in
                    let half_gg = 0.5 *. F.to_float gg in
                    let denom = (diff *. diff) +. (half_gg *. half_gg) in
                    if denom > 0.0
                    then (
                      let inv_re = diff /. denom in
                      let inv_im = half_gg /. denom in
                      for a = 0 to m - 1 do
                        let aa = amps.(a) in
                        let row_off = a * m in
                        for b = 0 to m - 1 do
                          let prod = aa *. amps.(b) in
                          let idx = row_off + b in
                          r_re.(idx) <- r_re.(idx) +. (prod *. inv_re);
                          r_im.(idx) <- r_im.(idx) +. (prod *. inv_im)
                        done
                      done)));
                r_idx <- r_idx + 1
              done;
              if Option.is_none err_opt
              then (
                let m_re = scratch.rml_m_re in
                let m_im = scratch.rml_m_im in
                let a_re = scratch.rml_a_re in
                let a_im = scratch.rml_a_im in
                let w_re = scratch.rml_w_re in
                let w_im = scratch.rml_w_im in
                for a = 0 to m - 1 do
                  let row_off = a * m in
                  for b = 0 to m - 1 do
                    let idx = row_off + b in
                    m_re.(idx) <- (if a = b then 1.0 else 0.0) +. r_im.(idx);
                    m_im.(idx) <- -.r_re.(idx)
                  done
                done;
                if not (invert_complex_matrix_into m m_re m_im a_re a_im w_re w_im)
                then
                  err_opt
                  <- err_opt_trunc
                       (if m = 1
                        then "singular 1x1 complex R-matrix"
                        else "singular complex R-matrix")
                else (
                  let phi_i = phi_arr.(i_inc) in
                  let mutable fis_sq = #0.0 in
                  let mutable s_el_j = 0.0 in
                  for c = 0 to m - 1 do
                    let ph = -.(phi_i +. phi_arr.(c)) in
                    let er = cos ph in
                    let ei = sin ph in
                    let delta = if c = i_inc then 1.0 else 0.0 in
                    let idx = (i_inc * m) + c in
                    let zr = (2.0 *. w_re.(idx)) -. delta in
                    let zi = 2.0 *. w_im.(idx) in
                    let ur = (er *. zr) -. (ei *. zi) in
                    let ui = (er *. zi) +. (ei *. zr) in
                    let mag2 = (ur *. ur) +. (ui *. ui) in
                    if is_fis.(c) then fis_sq <- F.add fis_sq (F.of_float mag2);
                    if c = i_inc
                    then (
                      let d_re = 1.0 -. ur in
                      s_el_j <- pi_over_k2 *. g_j *. ((d_re *. d_re) +. (ui *. ui)))
                  done;
                  (* Cancellation-free capture: 4 * Re(W_{i,*}^H Im(R) W_{i,*}) *)
                  let mutable cap_quad = #0.0 in
                  for a = 0 to m - 1 do
                    let ia = (i_inc * m) + a in
                    let row_off = a * m in
                    for b = 0 to m - 1 do
                      let ib = (i_inc * m) + b in
                      let ir = r_im.(row_off + b) in
                      if ir <> 0.0
                      then
                        cap_quad
                        <- F.add
                             cap_quad
                             (F.of_float
                                (ir
                                 *. ((w_re.(ia) *. w_re.(ib)) +. (w_im.(ia) *. w_im.(ib)))
                                ))
                    done
                  done;
                  let s_fis_j = pi_over_k2 *. g_j *. F.to_float fis_sq in
                  let s_cap_j =
                    pi_over_k2 *. g_j *. Float.max 0.0 (4.0 *. F.to_float cap_quad)
                  in
                  acc_el <- F.add acc_el (F.of_float s_el_j);
                  acc_cap <- F.add acc_cap (F.of_float s_cap_j);
                  acc_fis <- F.add acc_fis (F.of_float s_fis_j)))));
          sg_idx <- sg_idx + 1
        done;
        if Option.is_some err_opt
        then err_opt
        else (
          ob.(0) <- F.to_float acc_el;
          ob.(1) <- F.to_float acc_cap;
          ob.(2) <- F.to_float acc_fis;
          None))))
;;

let eval_resolved_range_u
  ~(scratch : eval_scratch)
  (rr : resolved_range)
  (e_ev_u : float#)
  : E.t option
  =
  let e_ev = F.to_float e_ev_u in
  if (not (Float.is_finite e_ev)) || e_ev <= 0.0
  then err_opt_non_pos e_ev
  else (
    let elo = Units.to_float rr.e_lo_ev in
    let ehi = Units.to_float rr.e_hi_ev in
    let ob = scratch.out_buf in
    if e_ev < elo || e_ev > ehi
    then (
      ob.(0) <- 0.0;
      ob.(1) <- 0.0;
      ob.(2) <- 0.0;
      None)
    else (
      match rr.formalism with
      | Rml ->
        (match rr.rml with
         | Some rml -> eval_rml_range_u ~scratch rr rml e_ev_u
         | None -> err_opt_trunc "RML resolved range missing rml_data payload")
      | Slbw | Mlbw | Reich_moore ->
        let n = Array.length rr.l_waves in
        let ap_u = F.of_float rr.ap_1e12cm in
        let spin_u = F.of_float rr.spin in
        let mutable a_el = #0.0 in
        let mutable a_cap = #0.0 in
        let mutable a_fis = #0.0 in
        let mutable err_opt = None in
        let mutable i = 0 in
        while i < n && Option.is_none err_opt do
          let lw = rr.l_waves.(i) in
          let lw_err =
            match rr.formalism with
            | Slbw ->
              slbw_l_wave_u ~scratch ~naps:rr.naps ~ap_tab:rr.ap_tab lw ap_u spin_u e_ev_u
            | Mlbw ->
              mlbw_l_wave_u ~scratch ~naps:rr.naps ~ap_tab:rr.ap_tab lw ap_u spin_u e_ev_u
            | Reich_moore ->
              reich_moore_l_wave_u
                ~scratch
                ~naps:rr.naps
                ~ap_tab:rr.ap_tab
                lw
                ap_u
                spin_u
                e_ev_u
            | Rml -> None
          in
          match lw_err with
          | Some e -> err_opt <- Some e
          | None ->
            a_el <- F.add a_el (F.of_float ob.(0));
            a_cap <- F.add a_cap (F.of_float ob.(1));
            a_fis <- F.add a_fis (F.of_float ob.(2));
            i <- i + 1
        done;
        if Option.is_none err_opt
        then (
          ob.(0) <- F.to_float a_el;
          ob.(1) <- F.to_float a_cap;
          ob.(2) <- F.to_float a_fis);
        err_opt))
;;

let eval_section_into_arr
  (scratch : eval_scratch)
  (sec : mf2_section)
  (e_ev_u : float#)
  (out : float array)
  ~(offset : int)
  : E.t option
  =
  let e_ev = F.to_float e_ev_u in
  if (not (Float.is_finite e_ev)) || e_ev <= 0.0
  then err_opt_non_pos e_ev
  else (
    let n = Array.length sec.resolved in
    let ob = scratch.out_buf in
    let mutable a_el = #0.0 in
    let mutable a_cap = #0.0 in
    let mutable a_fis = #0.0 in
    let mutable err_opt = None in
    let mutable i = 0 in
    while i < n && Option.is_none err_opt do
      match eval_resolved_range_u ~scratch sec.resolved.(i) e_ev_u with
      | Some e -> err_opt <- Some e
      | None ->
        a_el <- F.add a_el (F.of_float ob.(0));
        a_cap <- F.add a_cap (F.of_float ob.(1));
        a_fis <- F.add a_fis (F.of_float ob.(2));
        i <- i + 1
    done;
    if Option.is_none err_opt
    then (
      out.(offset) <- F.to_float a_el;
      out.(offset + 1) <- F.to_float a_cap;
      out.(offset + 2) <- F.to_float a_fis);
    err_opt)
;;

let eval_section_into (scratch : eval_scratch) (sec : mf2_section) (e_ev : float)
  : E.t option
  =
  let ob = scratch.out_buf in
  match eval_section_into_arr scratch sec (F.of_float e_ev) ob ~offset:0 with
  | Some _ as e -> e
  | None ->
    scratch.out_el <- ob.(0);
    scratch.out_cap <- ob.(1);
    scratch.out_fis <- ob.(2);
    None
;;

let eval_section (sec : mf2_section) (e_ev : float) : (float * float * float, E.t) result =
  let scratch = make_eval_scratch () in
  match eval_section_into scratch sec e_ev with
  | Some e -> Error e
  | None -> Ok (scratch.out_el, scratch.out_cap, scratch.out_fis)
;;

(* - prepared SoA resonance engine section - *)

let prepare_bw_groups
  ~(l : int)
  ~(k_coeff : float)
  ~(spin_u : float#)
  (res_arr : bw_resonance array)
  : (prepared_bw_group iarray * float, E.t) result
  =
  let n = Array.length res_arr in
  if n = 0
  then Ok (Iarray.of_array [||], 0.0)
  else (
    let grp_j2 = Array.make 16 0 in
    let grp_aj = Array.make 16 0.0 in
    let grp_cnt = Array.make 16 0 in
    let grp_res_idx = Array.make n 0 in
    let mutable grp_j2_cur = grp_j2 in
    let mutable grp_aj_cur = grp_aj in
    let mutable grp_cnt_cur = grp_cnt in
    let mutable n_grp = 0 in
    let mutable err_opt : E.t option = None in
    let mutable i = 0 in
    while i < n && Option.is_none err_opt do
      let res = res_arr.(i) in
      let er_raw = Units.to_float res.er_ev in
      let er_abs = abs_float er_raw in
      if (not (Float.is_finite er_raw)) || er_abs <= 0.0
      then err_opt <- err_opt_non_pos er_raw
      else (
        let r_ch_er = k_coeff *. sqrt er_abs in
        let p_er = F.to_float (penetrability_l_u l (F.of_float r_ch_er)) in
        if p_er <= 0.0
        then err_opt <- err_opt_non_pos er_abs
        else (
          let j2 = int_of_float (Float.round (2.0 *. res.aj)) in
          let mutable found = -1 in
          let mutable gi = 0 in
          while gi < n_grp && found < 0 do
            if grp_j2_cur.(gi) = j2 then found <- gi;
            gi <- gi + 1
          done;
          let g_idx =
            if found >= 0
            then found
            else (
              if n_grp = Array.length grp_j2_cur
              then (
                let nc = n_grp * 2 in
                let nj = Array.make nc 0 in
                let na = Array.make nc 0.0 in
                let nct = Array.make nc 0 in
                Array.blit grp_j2_cur 0 nj 0 n_grp;
                Array.blit grp_aj_cur 0 na 0 n_grp;
                Array.blit grp_cnt_cur 0 nct 0 n_grp;
                grp_j2_cur <- nj;
                grp_aj_cur <- na;
                grp_cnt_cur <- nct);
              let k = n_grp in
              grp_j2_cur.(k) <- j2;
              grp_aj_cur.(k) <- res.aj;
              grp_cnt_cur.(k) <- 0;
              n_grp <- k + 1;
              k)
          in
          grp_res_idx.(i) <- g_idx;
          grp_cnt_cur.(g_idx) <- grp_cnt_cur.(g_idx) + 1));
      i <- i + 1
    done;
    match err_opt with
    | Some e -> Error e
    | None ->
      let grp_cnt = grp_cnt_cur in
      let grp_aj = grp_aj_cur in
      let er_a = Array.init n_grp (fun g -> Array.make grp_cnt.(g) 0.0) in
      let gop_a = Array.init n_grp (fun g -> Array.make grp_cnt.(g) 0.0) in
      let shc_a = Array.init n_grp (fun g -> Array.make grp_cnt.(g) 0.0) in
      let go2p_a = Array.init n_grp (fun g -> Array.make grp_cnt.(g) 0.0) in
      let gg_a = Array.init n_grp (fun g -> Array.make grp_cnt.(g) 0.0) in
      let gf_a = Array.init n_grp (fun g -> Array.make grp_cnt.(g) 0.0) in
      let ggpf_a = Array.init n_grp (fun g -> Array.make grp_cnt.(g) 0.0) in
      let pos = Array.make n_grp 0 in
      for ri = 0 to n - 1 do
        let g = grp_res_idx.(ri) in
        let p = pos.(g) in
        let res = res_arr.(ri) in
        let er_raw = Units.to_float res.er_ev in
        let r_ch_er = k_coeff *. sqrt (abs_float er_raw) in
        let p_er = F.to_float (penetrability_l_u l (F.of_float r_ch_er)) in
        let s_er = F.to_float (shift_factor_l_u l (F.of_float r_ch_er)) in
        let inv_per = 1.0 /. p_er in
        let gn_over_per = res.gn_ev *. inv_per in
        let gn_over_2per = 0.5 *. gn_over_per in
        let shift_const = er_raw +. (s_er *. gn_over_2per) in
        er_a.(g).(p) <- er_raw;
        gop_a.(g).(p) <- gn_over_per;
        shc_a.(g).(p) <- shift_const;
        go2p_a.(g).(p) <- gn_over_2per;
        gg_a.(g).(p) <- res.gg_ev;
        gf_a.(g).(p) <- res.gf_ev;
        ggpf_a.(g).(p) <- res.gg_ev +. res.gf_ev;
        pos.(g) <- p + 1
      done;
      let sum_g_arr = Array.make 1 0.0 in
      let groups =
        Array.init n_grp (fun g ->
          let aj = grp_aj.(g) in
          let g_j = F.to_float (spin_factor_u (F.of_float (abs_float aj)) spin_u) in
          sum_g_arr.(0) <- sum_g_arr.(0) +. g_j;
          { aj
          ; g_j
          ; er = Iarray.of_array er_a.(g)
          ; gn_over_per = Iarray.of_array gop_a.(g)
          ; shift_const = Iarray.of_array shc_a.(g)
          ; gn_over_2per = Iarray.of_array go2p_a.(g)
          ; gg = Iarray.of_array gg_a.(g)
          ; gf = Iarray.of_array gf_a.(g)
          ; gg_plus_gf = Iarray.of_array ggpf_a.(g)
          })
      in
      Ok (Iarray.of_array groups, sum_g_arr.(0)))
;;

let prepare_rm_groups
  ~(l : int)
  ~(k_coeff : float)
  ~(spin_u : float#)
  (res_arr : rm_resonance array)
  : (prepared_rm_group iarray * float, E.t) result
  =
  let n = Array.length res_arr in
  if n = 0
  then Ok (Iarray.of_array [||], 0.0)
  else (
    let mutable grp_j2_cur = Array.make 16 0 in
    let mutable grp_aj_cur = Array.make 16 0.0 in
    let mutable grp_cnt_cur = Array.make 16 0 in
    let mutable grp_fa_cur = Array.make 16 false in
    let mutable grp_fb_cur = Array.make 16 false in
    let grp_res_idx = Array.make n 0 in
    let mutable n_grp = 0 in
    let mutable err_opt : E.t option = None in
    let mutable i = 0 in
    while i < n && Option.is_none err_opt do
      let r = res_arr.(i) in
      let er_raw = Units.to_float r.er_ev in
      let er_abs = abs_float er_raw in
      if (not (Float.is_finite er_raw)) || er_abs <= 0.0
      then err_opt <- err_opt_non_pos er_raw
      else (
        let p_er =
          F.to_float (penetrability_l_u l (F.of_float (k_coeff *. sqrt er_abs)))
        in
        if p_er <= 0.0
        then err_opt <- err_opt_non_pos er_abs
        else (
          let j2 = int_of_float (Float.round (2.0 *. r.aj)) in
          let mutable found = -1 in
          let mutable gi = 0 in
          while gi < n_grp && found < 0 do
            if grp_j2_cur.(gi) = j2 then found <- gi;
            gi <- gi + 1
          done;
          let g_idx =
            if found >= 0
            then found
            else (
              if n_grp = Array.length grp_j2_cur
              then (
                let nc = n_grp * 2 in
                let nj = Array.make nc 0 in
                let na = Array.make nc 0.0 in
                let nct = Array.make nc 0 in
                let nfa = Array.make nc false in
                let nfb = Array.make nc false in
                Array.blit grp_j2_cur 0 nj 0 n_grp;
                Array.blit grp_aj_cur 0 na 0 n_grp;
                Array.blit grp_cnt_cur 0 nct 0 n_grp;
                Array.blit grp_fa_cur 0 nfa 0 n_grp;
                Array.blit grp_fb_cur 0 nfb 0 n_grp;
                grp_j2_cur <- nj;
                grp_aj_cur <- na;
                grp_cnt_cur <- nct;
                grp_fa_cur <- nfa;
                grp_fb_cur <- nfb);
              let k = n_grp in
              grp_j2_cur.(k) <- j2;
              grp_aj_cur.(k) <- r.aj;
              grp_cnt_cur.(k) <- 0;
              grp_fa_cur.(k) <- false;
              grp_fb_cur.(k) <- false;
              n_grp <- k + 1;
              k)
          in
          if r.gfa_ev <> 0.0 then grp_fa_cur.(g_idx) <- true;
          if r.gfb_ev <> 0.0 then grp_fb_cur.(g_idx) <- true;
          grp_res_idx.(i) <- g_idx;
          grp_cnt_cur.(g_idx) <- grp_cnt_cur.(g_idx) + 1));
      i <- i + 1
    done;
    match err_opt with
    | Some e -> Error e
    | None ->
      let grp_cnt = grp_cnt_cur in
      let grp_aj = grp_aj_cur in
      let grp_fa = grp_fa_cur in
      let grp_fb = grp_fb_cur in
      let er_a = Array.init n_grp (fun g -> Array.make grp_cnt.(g) 0.0) in
      let sh_gn_a = Array.init n_grp (fun g -> Array.make grp_cnt.(g) 0.0) in
      let fa_a = Array.init n_grp (fun g -> Array.make grp_cnt.(g) 0.0) in
      let fb_a = Array.init n_grp (fun g -> Array.make grp_cnt.(g) 0.0) in
      let hgg_a = Array.init n_grp (fun g -> Array.make grp_cnt.(g) 0.0) in
      let pos = Array.make n_grp 0 in
      for ri = 0 to n - 1 do
        let g = grp_res_idx.(ri) in
        let p = pos.(g) in
        let r = res_arr.(ri) in
        let er_raw = Units.to_float r.er_ev in
        let p_er =
          F.to_float
            (penetrability_l_u l (F.of_float (k_coeff *. sqrt (abs_float er_raw))))
        in
        er_a.(g).(p) <- er_raw;
        sh_gn_a.(g).(p) <- sqrt (0.5 *. Float.max 0.0 (r.gn_ev /. p_er));
        fa_a.(g).(p) <- Float.copy_sign (sqrt (0.5 *. abs_float r.gfa_ev)) r.gfa_ev;
        fb_a.(g).(p) <- Float.copy_sign (sqrt (0.5 *. abs_float r.gfb_ev)) r.gfb_ev;
        hgg_a.(g).(p) <- 0.5 *. r.gg_ev;
        pos.(g) <- p + 1
      done;
      let sum_g_arr = Array.make 1 0.0 in
      let groups =
        Array.init n_grp (fun g ->
          let g_j =
            F.to_float (spin_factor_u (F.of_float (abs_float grp_aj.(g))) spin_u)
          in
          let has_fa = grp_fa.(g) in
          let has_fb = grp_fb.(g) in
          let dim = 1 + (if has_fa then 1 else 0) + if has_fb then 1 else 0 in
          sum_g_arr.(0) <- sum_g_arr.(0) +. g_j;
          { g_j
          ; has_fa
          ; has_fb
          ; dim
          ; er = Iarray.of_array er_a.(g)
          ; sqrt_half_gn_over_per = Iarray.of_array sh_gn_a.(g)
          ; amp_fa = Iarray.of_array fa_a.(g)
          ; amp_fb = Iarray.of_array fb_a.(g)
          ; half_gg = Iarray.of_array hgg_a.(g)
          })
      in
      Ok (Iarray.of_array groups, sum_g_arr.(0)))
;;

let prepare_rml (rr : resolved_range) (rml : rml_data) : (prepared_rml, E.t) result =
  if rml.krm <> 3
  then err_unsupported_formalism 7
  else (
    let n_pairs = Array.length rml.pairs in
    let mutable ip_inc = -1 in
    let mutable pi_i = 0 in
    while pi_i < n_pairs && ip_inc < 0 do
      if rml.pairs.(pi_i).mt = 2 then ip_inc <- pi_i;
      pi_i <- pi_i + 1
    done;
    if ip_inc < 0
    then err_truncated "RML (LRF=7) missing incident elastic particle pair (MT=2)"
    else (
      let inc_pair = rml.pairs.(ip_inc) in
      let awri = if inc_pair.ma > 0.0 then inc_pair.mb /. inc_pair.ma else 1.0 in
      let k_scale = k_constant *. (awri /. (awri +. 1.0)) in
      let spin_u = F.of_float rr.spin in
      let n_sg = Array.length rml.spin_groups in
      let sg_buf = Array.make n_sg None in
      let mutable err_opt : E.t option = None in
      let mutable sg_idx = 0 in
      while sg_idx < n_sg && Option.is_none err_opt do
        let sg = rml.spin_groups.(sg_idx) in
        let g_j = F.to_float (spin_factor_u (F.of_float (abs_float sg.aj)) spin_u) in
        let nch = Array.length sg.channels in
        let parts = Array.make nch 0 in
        let caps = Array.make nch 0 in
        let mutable m = 0 in
        let mutable n_cap = 0 in
        let mutable i_inc = -1 in
        for c = 0 to nch - 1 do
          let ppi = sg.channels.(c).ppi - 1 in
          if ppi >= 0 && ppi < n_pairs
          then
            if rml.pairs.(ppi).mt = 102
            then (
              caps.(n_cap) <- c;
              n_cap <- n_cap + 1)
            else (
              if ppi = ip_inc && i_inc < 0 then i_inc <- m;
              parts.(m) <- c;
              m <- m + 1)
        done;
        let ch_arr =
          Array.make m { l = 0; pnt = 0; is_fis = false; a_ch = 0.0; a_sc = 0.0 }
        in
        let mutable ch_k = 0 in
        while ch_k < m && Option.is_none err_opt do
          let ch = sg.channels.(parts.(ch_k)) in
          let pair = rml.pairs.(ch.ppi - 1) in
          if pair.pnt <> 0 && ch.l < 0
          then err_opt <- err_opt_bad_l ch.l
          else
            ch_arr.(ch_k)
            <- { l = ch.l
               ; pnt = pair.pnt
               ; is_fis = pair.mt = 18 || pair.mt = 19
               ; a_ch = effective_radius awri ch.apt
               ; a_sc = effective_radius awri ch.ape
               };
          ch_k <- ch_k + 1
        done;
        if Option.is_none err_opt
        then (
          let n_res = Array.length sg.resonances in
          let empty_r =
            { er = 0.0
            ; half_gg = 0.0
            ; amp_const = Iarray.of_array [||]
            ; amp_use_sqrt_pe = Iarray.of_array [||]
            }
          in
          let res_out = Array.make n_res empty_r in
          let mutable r_idx = 0 in
          while r_idx < n_res && Option.is_none err_opt do
            let res = sg.resonances.(r_idx) in
            let er_raw = Units.to_float res.er_ev in
            let er_abs = abs_float er_raw in
            if (not (Float.is_finite er_raw)) || er_abs <= 0.0
            then err_opt <- err_opt_non_pos er_raw
            else (
              let mutable gg = 0.0 in
              for ci = 0 to n_cap - 1 do
                gg <- gg +. abs_float res.gammas.(caps.(ci))
              done;
              let amp_c = Array.make m 0.0 in
              let use_pe = Array.make m false in
              let k_er = k_scale *. sqrt er_abs in
              for k = 0 to m - 1 do
                let p_idx = parts.(k) in
                let pc = ch_arr.(k) in
                let gval = res.gammas.(p_idx) in
                if pc.pnt = 0
                then (
                  amp_c.(k) <- Float.copy_sign (sqrt (0.5 *. abs_float gval)) gval;
                  use_pe.(k) <- false)
                else if rml.ifg = 0
                then (
                  amp_c.(k) <- gval;
                  use_pe.(k) <- true)
                else (
                  let p_er =
                    F.to_float (penetrability_l_u pc.l (F.of_float (k_er *. pc.a_ch)))
                  in
                  if p_er > 0.0
                  then (
                    amp_c.(k)
                    <- Float.copy_sign (sqrt (0.5 *. abs_float gval /. p_er)) gval;
                    use_pe.(k) <- true)
                  else (
                    amp_c.(k) <- Float.copy_sign (sqrt (0.5 *. abs_float gval)) gval;
                    use_pe.(k) <- false))
              done;
              res_out.(r_idx)
              <- { er = er_raw
                 ; half_gg = 0.5 *. gg
                 ; amp_const = Iarray.of_array amp_c
                 ; amp_use_sqrt_pe = Iarray.of_array use_pe
                 });
            r_idx <- r_idx + 1
          done;
          if Option.is_none err_opt
          then
            sg_buf.(sg_idx)
            <- Some
                 { g_j
                 ; i_inc
                 ; channels = Iarray.of_array ch_arr
                 ; resonances = Iarray.of_array res_out
                 });
        sg_idx <- sg_idx + 1
      done;
      match err_opt with
      | Some e -> Error e
      | None ->
        let spin_groups =
          Array.init n_sg (fun i ->
            match sg_buf.(i) with
            | Some g -> g
            | None -> assert false)
        in
        Ok { ifg = rml.ifg; k_scale; spin_groups = Iarray.of_array spin_groups }))
;;

let prepare_section (sec : mf2_section) : (prepared_section, E.t) result =
  let n_rr = Array.length sec.resolved in
  let empty_range =
    { e_lo = 0.0
    ; e_hi = 0.0
    ; formalism = Slbw
    ; l_waves = Iarray.of_array [||]
    ; rml = None
    }
  in
  let ranges_buf = Array.make n_rr empty_range in
  let mutable err_opt : E.t option = None in
  let mutable ri = 0 in
  while ri < n_rr && Option.is_none err_opt do
    let rr = sec.resolved.(ri) in
    let e_lo = Units.to_float rr.e_lo_ev in
    let e_hi = Units.to_float rr.e_hi_ev in
    (match rr.formalism with
     | Rml ->
       (match rr.rml with
        | None -> err_opt <- err_opt_trunc "RML resolved range missing rml_data payload"
        | Some rml ->
          (match prepare_rml rr rml with
           | Error e -> err_opt <- Some e
           | Ok prml ->
             ranges_buf.(ri)
             <- { e_lo
                ; e_hi
                ; formalism = Rml
                ; l_waves = Iarray.of_array [||]
                ; rml = Some prml
                }))
     | Slbw | Mlbw | Reich_moore ->
       let n_lw = Array.length rr.l_waves in
       let ap_tab_x, ap_tab_y =
         match rr.ap_tab with
         | None -> Iarray.of_array [||], Iarray.of_array [||]
         | Some tab -> Iarray.of_array tab.Endf_tab.x, Iarray.of_array tab.Endf_tab.y
       in
       let empty_lw =
         { l = 0
         ; awri = 1.0
         ; naps = 0
         ; k_scale = 0.0
         ; a_ch = 0.0
         ; a_sc = 0.0
         ; ap_tab_x = Iarray.of_array [||]
         ; ap_tab_y = Iarray.of_array [||]
         ; use_ap_tab_for_sc = false
         ; weight_l = 1.0
         ; sum_g = 0.0
         ; bw_groups = Iarray.of_array [||]
         ; rm_groups = Iarray.of_array [||]
         }
       in
       let lw_buf = Array.make n_lw empty_lw in
       let spin_u = F.of_float rr.spin in
       let mutable li = 0 in
       while li < n_lw && Option.is_none err_opt do
         let lw = rr.l_waves.(li) in
         if (not (Float.is_finite lw.awri)) || lw.awri <= 0.0
         then err_opt <- err_opt_trunc "non-positive or non-finite AWRI"
         else if lw.l < 0
         then err_opt <- err_opt_bad_l lw.l
         else (
           let k_scale = k_constant *. (lw.awri /. (lw.awri +. 1.0)) in
           let a_ch = channel_radius rr.naps lw.awri rr.ap_1e12cm in
           let use_ap_tab_for_sc =
             Iarray.length ap_tab_x > 0
             &&
             match rr.formalism with
             | Reich_moore -> lw.apl_1e12cm <= 0.0
             | Slbw | Mlbw | Rml -> true
           in
           let ap_sc =
             match rr.formalism with
             | Reich_moore when lw.apl_1e12cm > 0.0 -> lw.apl_1e12cm
             | _ -> rr.ap_1e12cm
           in
           let a_sc = effective_radius lw.awri ap_sc in
           let k_coeff = k_scale *. a_ch in
           let weight_l = float_of_int ((2 * lw.l) + 1) in
           match rr.formalism with
           | Reich_moore ->
             (match prepare_rm_groups ~l:lw.l ~k_coeff ~spin_u lw.resonances_rm with
              | Error e -> err_opt <- Some e
              | Ok (rm_groups, sum_g) ->
                lw_buf.(li)
                <- { l = lw.l
                   ; awri = lw.awri
                   ; naps = rr.naps
                   ; k_scale
                   ; a_ch
                   ; a_sc
                   ; ap_tab_x
                   ; ap_tab_y
                   ; use_ap_tab_for_sc
                   ; weight_l
                   ; sum_g
                   ; bw_groups = Iarray.of_array [||]
                   ; rm_groups
                   })
           | Slbw | Mlbw | Rml ->
             (match prepare_bw_groups ~l:lw.l ~k_coeff ~spin_u lw.resonances_bw with
              | Error e -> err_opt <- Some e
              | Ok (bw_groups, sum_g) ->
                lw_buf.(li)
                <- { l = lw.l
                   ; awri = lw.awri
                   ; naps = rr.naps
                   ; k_scale
                   ; a_ch
                   ; a_sc
                   ; ap_tab_x
                   ; ap_tab_y
                   ; use_ap_tab_for_sc
                   ; weight_l
                   ; sum_g
                   ; bw_groups
                   ; rm_groups = Iarray.of_array [||]
                   }));
         li <- li + 1
       done;
       if Option.is_none err_opt
       then
         ranges_buf.(ri)
         <- { e_lo
            ; e_hi
            ; formalism = rr.formalism
            ; l_waves = Iarray.of_array lw_buf
            ; rml = None
            });
    ri <- ri + 1
  done;
  match err_opt with
  | Some e -> Error e
  | None -> Ok { zai = sec.zai; awr = sec.awr; ranges = Iarray.of_array ranges_buf }
;;

let[@zero_alloc] slbw_prepared_l_wave_u
  (ob : float array)
  (lw : prepared_l_wave)
  (e_ev_u : float#)
  : unit
  =
  let e_ev = F.to_float e_ev_u in
  let k = lw.k_scale *. sqrt e_ev in
  if k <= 0.0
  then (
    ob.(0) <- 0.0;
    ob.(1) <- 0.0;
    ob.(2) <- 0.0)
  else (
    let l = lw.l in
    let has_ap_tab = Iarray.length lw.ap_tab_x > 0 in
    let ap_e =
      if has_ap_tab
      then F.to_float (eval_iarray_ap_u lw.ap_tab_x lw.ap_tab_y e_ev_u)
      else 0.0
    in
    let a_sc_e = if lw.use_ap_tab_for_sc && ap_e > 0.0 then ap_e else lw.a_sc in
    let a_ch_e = if has_ap_tab && lw.naps = 1 && ap_e > 0.0 then ap_e else lw.a_ch in
    let phi_e = F.to_float (phase_shift_l_u l (F.of_float (k *. a_sc_e))) in
    let sin_phi = sin phi_e in
    let sin_sq_phi = sin_phi *. sin_phi in
    let pi_over_k2 = pi /. (k *. k) in
    let sigma_pot = lw.weight_l *. (4.0 *. pi_over_k2) *. sin_sq_phi in
    let rho_ch = F.of_float (k *. a_ch_e) in
    let p_e = penetrability_l_u l rho_ch in
    let s_e = shift_factor_l_u l rho_ch in
    let sin_2phi_u = F.of_float (sin (2.0 *. phi_e)) in
    let two_sin_sq_u = F.of_float (2.0 *. sin_sq_phi) in
    let pi_over_k2_u = F.of_float pi_over_k2 in
    let mutable acc_el = #0.0 in
    let mutable acc_cap = #0.0 in
    let mutable acc_fis = #0.0 in
    let groups = lw.bw_groups in
    let n_grp = Iarray.length groups in
    for gi = 0 to n_grp - 1 do
      let grp = Iarray.get groups gi in
      let g_pref = F.mul pi_over_k2_u (F.of_float grp.g_j) in
      let gop_arr = grp.gn_over_per in
      let shc_arr = grp.shift_const in
      let go2p_arr = grp.gn_over_2per in
      let gg_arr = grp.gg in
      let gf_arr = grp.gf in
      let ggpf_arr = grp.gg_plus_gf in
      let n_res = Iarray.length gop_arr in
      for ri = 0 to n_res - 1 do
        let gn_e = F.mul p_e (F.of_float (Iarray.get gop_arr ri)) in
        let gt_e = F.add gn_e (F.of_float (Iarray.get ggpf_arr ri)) in
        let er_shifted =
          F.sub
            (F.of_float (Iarray.get shc_arr ri))
            (F.mul s_e (F.of_float (Iarray.get go2p_arr ri)))
        in
        let diff = F.sub e_ev_u er_shifted in
        let denom = F.add (F.mul diff diff) (F.mul #0.25 (F.mul gt_e gt_e)) in
        if F.to_float denom > 0.0
        then (
          let pref = F.div g_pref denom in
          let pg = F.mul pref gn_e in
          let el_num =
            F.add
              (F.sub (F.mul gn_e gn_e) (F.mul two_sin_sq_u (F.mul gn_e gt_e)))
              (F.mul #2.0 (F.mul gn_e (F.mul diff sin_2phi_u)))
          in
          acc_el <- F.add acc_el (F.mul pref el_num);
          acc_cap <- F.add acc_cap (F.mul pg (F.of_float (Iarray.get gg_arr ri)));
          acc_fis <- F.add acc_fis (F.mul pg (F.of_float (Iarray.get gf_arr ri))))
      done
    done;
    ob.(0) <- sigma_pot +. F.to_float acc_el;
    ob.(1) <- F.to_float acc_cap;
    ob.(2) <- F.to_float acc_fis)
;;

let[@zero_alloc] mlbw_prepared_l_wave_u
  (ob : float array)
  (lw : prepared_l_wave)
  (e_ev_u : float#)
  : unit
  =
  let e_ev = F.to_float e_ev_u in
  let k = lw.k_scale *. sqrt e_ev in
  if k <= 0.0
  then (
    ob.(0) <- 0.0;
    ob.(1) <- 0.0;
    ob.(2) <- 0.0)
  else (
    let l = lw.l in
    let has_ap_tab = Iarray.length lw.ap_tab_x > 0 in
    let ap_e =
      if has_ap_tab
      then F.to_float (eval_iarray_ap_u lw.ap_tab_x lw.ap_tab_y e_ev_u)
      else 0.0
    in
    let a_sc_e = if lw.use_ap_tab_for_sc && ap_e > 0.0 then ap_e else lw.a_sc in
    let a_ch_e = if has_ap_tab && lw.naps = 1 && ap_e > 0.0 then ap_e else lw.a_ch in
    let phi_e = F.to_float (phase_shift_l_u l (F.of_float (k *. a_sc_e))) in
    let pi_over_k2 = pi /. (k *. k) in
    let pi_over_k2_u = F.of_float pi_over_k2 in
    let rho_ch = F.of_float (k *. a_ch_e) in
    let p_e = penetrability_l_u l rho_ch in
    let s_e = shift_factor_l_u l rho_ch in
    let sin_phi = sin phi_e in
    let two_sin_sq = 2.0 *. sin_phi *. sin_phi in
    let sin_2phi = sin (2.0 *. phi_e) in
    let rem = lw.weight_l -. lw.sum_g in
    let use_rem = rem >= -1e-12 in
    let mutable acc_cap = #0.0 in
    let mutable acc_fis = #0.0 in
    let mutable grp_sum = #0.0 in
    let groups = lw.bw_groups in
    let n_grp = Iarray.length groups in
    for gi = 0 to n_grp - 1 do
      let grp = Iarray.get groups gi in
      let g_j_u = F.of_float grp.g_j in
      let g_pref = F.mul pi_over_k2_u g_j_u in
      let gop_arr = grp.gn_over_per in
      let shc_arr = grp.shift_const in
      let go2p_arr = grp.gn_over_2per in
      let gg_arr = grp.gg in
      let gf_arr = grp.gf in
      let ggpf_arr = grp.gg_plus_gf in
      let n_res = Iarray.length gop_arr in
      let mutable g_acc = #0.0 in
      let mutable h_acc = #0.0 in
      for ri = 0 to n_res - 1 do
        let gn_e = F.mul p_e (F.of_float (Iarray.get gop_arr ri)) in
        let gt_e = F.add gn_e (F.of_float (Iarray.get ggpf_arr ri)) in
        let er_shifted =
          F.sub
            (F.of_float (Iarray.get shc_arr ri))
            (F.mul s_e (F.of_float (Iarray.get go2p_arr ri)))
        in
        let diff = F.sub e_ev_u er_shifted in
        let denom = F.add (F.mul diff diff) (F.mul #0.25 (F.mul gt_e gt_e)) in
        if F.to_float denom > 0.0
        then (
          let gn_d = F.div gn_e denom in
          let pg = F.mul g_pref gn_d in
          acc_cap <- F.add acc_cap (F.mul pg (F.of_float (Iarray.get gg_arr ri)));
          acc_fis <- F.add acc_fis (F.mul pg (F.of_float (Iarray.get gf_arr ri)));
          g_acc <- F.add g_acc (F.mul #0.5 (F.mul gn_d gt_e));
          h_acc <- F.add h_acc (F.mul gn_d diff))
      done;
      let gj_f = F.to_float g_acc in
      let hj_f = F.to_float h_acc in
      if use_rem
      then (
        let re = gj_f -. two_sin_sq in
        let im = hj_f +. sin_2phi in
        grp_sum <- F.add grp_sum (F.mul g_j_u (F.of_float ((re *. re) +. (im *. im)))))
      else
        grp_sum
        <- F.add
             grp_sum
             (F.mul
                g_j_u
                (F.of_float
                   ((gj_f *. gj_f)
                    +. (hj_f *. hj_f)
                    -. (2.0 *. two_sin_sq *. gj_f)
                    +. (2.0 *. sin_2phi *. hj_f))))
    done;
    let pot =
      if use_rem
      then Float.max 0.0 rem *. (4.0 *. sin_phi *. sin_phi)
      else lw.weight_l *. (4.0 *. sin_phi *. sin_phi)
    in
    ob.(0) <- F.to_float (F.mul pi_over_k2_u (F.add (F.of_float pot) grp_sum));
    ob.(1) <- F.to_float acc_cap;
    ob.(2) <- F.to_float acc_fis)
;;

let[@zero_alloc] rm_prepared_l_wave_u
  (scratch : eval_scratch)
  (lw : prepared_l_wave)
  (e_ev_u : float#)
  : bool
  =
  let ob = scratch.out_buf in
  let e_ev = F.to_float e_ev_u in
  let k_e = lw.k_scale *. sqrt e_ev in
  if k_e <= 0.0
  then (
    ob.(0) <- 0.0;
    ob.(1) <- 0.0;
    ob.(2) <- 0.0;
    true)
  else (
    let l = lw.l in
    let has_ap_tab = Iarray.length lw.ap_tab_x > 0 in
    let ap_e =
      if has_ap_tab
      then F.to_float (eval_iarray_ap_u lw.ap_tab_x lw.ap_tab_y e_ev_u)
      else 0.0
    in
    let a_sc_e = if lw.use_ap_tab_for_sc && ap_e > 0.0 then ap_e else lw.a_sc in
    let a_ch_e = if has_ap_tab && lw.naps = 1 && ap_e > 0.0 then ap_e else lw.a_ch in
    let p_e_u = penetrability_l_u l (F.of_float (k_e *. a_ch_e)) in
    let sqrt_pe_u = F.of_float (sqrt (Float.max 0.0 (F.to_float p_e_u))) in
    let phi_e = F.to_float (phase_shift_l_u l (F.of_float (k_e *. a_sc_e))) in
    let pi_over_k2 = pi /. (k_e *. k_e) in
    let e2phi_re = cos (-2.0 *. phi_e) in
    let e2phi_im = sin (-2.0 *. phi_e) in
    let e2phi_re_u = F.of_float e2phi_re in
    let e2phi_im_u = F.of_float e2phi_im in
    let pi_over_k2_u = F.of_float pi_over_k2 in
    let r_re = scratch.r_re in
    let r_im = scratch.r_im in
    let m_re = scratch.m_re in
    let m_im = scratch.m_im in
    let w_re = scratch.w_re in
    let w_im = scratch.w_im in
    let amps_buf = scratch.amps_buf in
    let groups = lw.rm_groups in
    let n_grp = Iarray.length groups in
    let mutable acc_el = #0.0 in
    let mutable acc_cap = #0.0 in
    let mutable acc_fis = #0.0 in
    let mutable ok = true in
    let mutable gi = 0 in
    while gi < n_grp && ok do
      let grp = Iarray.get groups gi in
      let g_j_u = F.of_float grp.g_j in
      let pg_u = F.mul pi_over_k2_u g_j_u in
      let er_arr = grp.er in
      let sh_gn_arr = grp.sqrt_half_gn_over_per in
      let hgg_arr = grp.half_gg in
      let n_res = Iarray.length er_arr in
      if grp.dim = 1
      then (
        (* Scalar float# fast path for non-fissile nuclides (U-238, Fe-56, Na-23). *)
        let mutable rr = #0.0 in
        let mutable ri_im = #0.0 in
        for ri = 0 to n_res - 1 do
          let amp_n = F.mul sqrt_pe_u (F.of_float (Iarray.get sh_gn_arr ri)) in
          let amp_n2 = F.mul amp_n amp_n in
          let diff = F.sub (F.of_float (Iarray.get er_arr ri)) e_ev_u in
          let hgg = F.of_float (Iarray.get hgg_arr ri) in
          let denom = F.add (F.mul diff diff) (F.mul hgg hgg) in
          if F.to_float denom > 0.0
          then (
            let scale = F.div amp_n2 denom in
            rr <- F.add rr (F.mul scale diff);
            ri_im <- F.add ri_im (F.mul scale hgg))
        done;
        let mr = F.add #1.0 ri_im in
        let mi = F.neg rr in
        let mag2 = F.add (F.mul mr mr) (F.mul mi mi) in
        let mag2_f = F.to_float mag2 in
        if (not (Float.is_finite mag2_f)) || mag2_f <= 1e-300
        then ok <- false
        else (
          let inv = F.div #1.0 mag2 in
          let wr = F.mul mr inv in
          let wi = F.mul (F.neg mi) inv in
          let zr = F.sub (F.mul #2.0 wr) #1.0 in
          let zi = F.mul #2.0 wi in
          let u00_r = F.sub (F.mul e2phi_re_u zr) (F.mul e2phi_im_u zi) in
          let u00_i = F.add (F.mul e2phi_re_u zi) (F.mul e2phi_im_u zr) in
          let one_mr = F.sub #1.0 u00_r in
          let s_el_j = F.mul pg_u (F.add (F.mul one_mr one_mr) (F.mul u00_i u00_i)) in
          let cap_q = F.mul ri_im (F.add (F.mul wr wr) (F.mul wi wi)) in
          let cap_f = Float.max 0.0 (4.0 *. F.to_float cap_q) in
          acc_el <- F.add acc_el s_el_j;
          acc_cap <- F.add acc_cap (F.mul pg_u (F.of_float cap_f))))
      else if grp.dim = 2
      then (
        (* Scalar float# symmetric 2x2 fast path for single-fission-channel groups. *)
        let f_arr = if grp.has_fa then grp.amp_fa else grp.amp_fb in
        let mutable r00r = #0.0 in
        let mutable r00i = #0.0 in
        let mutable r01r = #0.0 in
        let mutable r01i = #0.0 in
        let mutable r11r = #0.0 in
        let mutable r11i = #0.0 in
        for ri = 0 to n_res - 1 do
          let a0 = F.mul sqrt_pe_u (F.of_float (Iarray.get sh_gn_arr ri)) in
          let a1 = F.of_float (Iarray.get f_arr ri) in
          let diff = F.sub (F.of_float (Iarray.get er_arr ri)) e_ev_u in
          let hgg = F.of_float (Iarray.get hgg_arr ri) in
          let denom = F.add (F.mul diff diff) (F.mul hgg hgg) in
          if F.to_float denom > 0.0
          then (
            let inv_re = F.div diff denom in
            let inv_im = F.div hgg denom in
            let p00 = F.mul a0 a0 in
            let p01 = F.mul a0 a1 in
            let p11 = F.mul a1 a1 in
            r00r <- F.add r00r (F.mul p00 inv_re);
            r00i <- F.add r00i (F.mul p00 inv_im);
            r01r <- F.add r01r (F.mul p01 inv_re);
            r01i <- F.add r01i (F.mul p01 inv_im);
            r11r <- F.add r11r (F.mul p11 inv_re);
            r11i <- F.add r11i (F.mul p11 inv_im))
        done;
        let a_r = F.add #1.0 r00i in
        let a_i = F.neg r00r in
        let b_r = r01i in
        let b_i = F.neg r01r in
        let d_r = F.add #1.0 r11i in
        let d_i = F.neg r11r in
        let det_r =
          F.sub
            (F.sub (F.mul a_r d_r) (F.mul a_i d_i))
            (F.sub (F.mul b_r b_r) (F.mul b_i b_i))
        in
        let det_i =
          F.sub (F.add (F.mul a_r d_i) (F.mul a_i d_r)) (F.mul #2.0 (F.mul b_r b_i))
        in
        let mag2 = F.add (F.mul det_r det_r) (F.mul det_i det_i) in
        let mag2_f = F.to_float mag2 in
        if (not (Float.is_finite mag2_f)) || mag2_f <= 1e-300
        then ok <- false
        else (
          let inv_r = F.div det_r mag2 in
          let inv_i = F.div (F.neg det_i) mag2 in
          let w0r = F.sub (F.mul d_r inv_r) (F.mul d_i inv_i) in
          let w0i = F.add (F.mul d_r inv_i) (F.mul d_i inv_r) in
          let w1r = F.add (F.mul (F.neg b_r) inv_r) (F.mul b_i inv_i) in
          let w1i = F.sub (F.mul (F.neg b_r) inv_i) (F.mul b_i inv_r) in
          let zr = F.sub (F.mul #2.0 w0r) #1.0 in
          let zi = F.mul #2.0 w0i in
          let u00_r = F.sub (F.mul e2phi_re_u zr) (F.mul e2phi_im_u zi) in
          let u00_i = F.add (F.mul e2phi_re_u zi) (F.mul e2phi_im_u zr) in
          let one_mr = F.sub #1.0 u00_r in
          let s_el_j = F.mul pg_u (F.add (F.mul one_mr one_mr) (F.mul u00_i u00_i)) in
          let cap_q =
            F.add
              (F.add
                 (F.mul r00i (F.add (F.mul w0r w0r) (F.mul w0i w0i)))
                 (F.mul r11i (F.add (F.mul w1r w1r) (F.mul w1i w1i))))
              (F.mul #2.0 (F.mul r01i (F.add (F.mul w0r w1r) (F.mul w0i w1i))))
          in
          let cap_f = Float.max 0.0 (4.0 *. F.to_float cap_q) in
          let s_fis_j = F.mul pg_u (F.mul #4.0 (F.add (F.mul w1r w1r) (F.mul w1i w1i))) in
          acc_el <- F.add acc_el s_el_j;
          acc_cap <- F.add acc_cap (F.mul pg_u (F.of_float cap_f));
          acc_fis <- F.add acc_fis s_fis_j))
      else (
        (* 3x3 Reich-Moore path for fissile nuclides with two fission channels. *)
        let fa_arr = grp.amp_fa in
        let fb_arr = grp.amp_fb in
        for k = 0 to 8 do
          r_re.(k) <- 0.0;
          r_im.(k) <- 0.0
        done;
        let sqrt_pe = F.to_float sqrt_pe_u in
        for ri = 0 to n_res - 1 do
          amps_buf.(0) <- sqrt_pe *. Iarray.get sh_gn_arr ri;
          amps_buf.(1) <- Iarray.get fa_arr ri;
          amps_buf.(2) <- Iarray.get fb_arr ri;
          let diff = Iarray.get er_arr ri -. e_ev in
          let hgg = Iarray.get hgg_arr ri in
          let denom = (diff *. diff) +. (hgg *. hgg) in
          if denom > 0.0
          then (
            let inv_re = diff /. denom in
            let inv_im = hgg /. denom in
            for a = 0 to 2 do
              let aa = amps_buf.(a) in
              let row_off = a * 3 in
              for b = 0 to 2 do
                let prod = aa *. amps_buf.(b) in
                let idx = row_off + b in
                r_re.(idx) <- r_re.(idx) +. (prod *. inv_re);
                r_im.(idx) <- r_im.(idx) +. (prod *. inv_im)
              done
            done)
        done;
        for a = 0 to 2 do
          let row_off = a * 3 in
          for b = 0 to 2 do
            let idx = row_off + b in
            m_re.(idx) <- (if a = b then 1.0 else 0.0) +. r_im.(idx);
            m_im.(idx) <- -.r_re.(idx)
          done
        done;
        if not (invert_complex_small_into 3 m_re m_im w_re w_im)
        then ok <- false
        else (
          let z_re = (2.0 *. w_re.(0)) -. 1.0 in
          let z_im = 2.0 *. w_im.(0) in
          let u00_re = (e2phi_re *. z_re) -. (e2phi_im *. z_im) in
          let u00_im = (e2phi_re *. z_im) +. (e2phi_im *. z_re) in
          let one_m_re = 1.0 -. u00_re in
          let pg_f = F.to_float pg_u in
          let s_el_j = pg_f *. ((one_m_re *. one_m_re) +. (u00_im *. u00_im)) in
          let mutable cap_quad = #0.0 in
          for a = 0 to 2 do
            let row_off = a * 3 in
            for b = 0 to 2 do
              let ir = r_im.(row_off + b) in
              if ir <> 0.0
              then
                cap_quad
                <- F.add
                     cap_quad
                     (F.of_float
                        (ir *. ((w_re.(a) *. w_re.(b)) +. (w_im.(a) *. w_im.(b)))))
            done
          done;
          let s_cap_j = pg_f *. Float.max 0.0 (4.0 *. F.to_float cap_quad) in
          let w1r = w_re.(1)
          and w1i = w_im.(1)
          and w2r = w_re.(2)
          and w2i = w_im.(2) in
          let fis_sum =
            4.0 *. ((w1r *. w1r) +. (w1i *. w1i) +. (w2r *. w2r) +. (w2i *. w2i))
          in
          let s_fis_j = pg_f *. fis_sum in
          acc_el <- F.add acc_el (F.of_float s_el_j);
          acc_cap <- F.add acc_cap (F.of_float s_cap_j);
          acc_fis <- F.add acc_fis (F.of_float s_fis_j)));
      gi <- gi + 1
    done;
    if not ok
    then false
    else (
      let sin_phi = sin phi_e in
      let pot_rem =
        Float.max 0.0 (lw.weight_l -. lw.sum_g)
        *. (4.0 *. pi_over_k2 *. sin_phi *. sin_phi)
      in
      ob.(0) <- pot_rem +. F.to_float acc_el;
      ob.(1) <- F.to_float acc_cap;
      ob.(2) <- F.to_float acc_fis;
      true))
;;

let eval_prepared_rml_range_u
  ~(scratch : eval_scratch)
  (rml : prepared_rml)
  (e_ev_u : float#)
  : E.t option
  =
  let e_ev = F.to_float e_ev_u in
  let k_e = rml.k_scale *. sqrt e_ev in
  let ob = scratch.out_buf in
  if k_e <= 0.0
  then (
    ob.(0) <- 0.0;
    ob.(1) <- 0.0;
    ob.(2) <- 0.0;
    None)
  else (
    let pi_over_k2 = pi /. (k_e *. k_e) in
    let spin_groups = rml.spin_groups in
    let n_sg = Iarray.length spin_groups in
    let mutable acc_el = #0.0 in
    let mutable acc_cap = #0.0 in
    let mutable acc_fis = #0.0 in
    let mutable err_opt : E.t option = None in
    let mutable sg_idx = 0 in
    while sg_idx < n_sg && Option.is_none err_opt do
      let sg = Iarray.get spin_groups sg_idx in
      let i_inc = sg.i_inc in
      if i_inc >= 0
      then (
        let chs = sg.channels in
        let m = Iarray.length chs in
        if m > Array.length scratch.rml_parts then ensure_rml_ch_scratch scratch m;
        let sqrt_pe_arr = scratch.rml_p_e in
        let phi_arr = scratch.rml_phi in
        for k = 0 to m - 1 do
          let ch = Iarray.get chs k in
          if ch.pnt = 0
          then (
            sqrt_pe_arr.(k) <- 1.0;
            phi_arr.(k) <- 0.0)
          else (
            let p_e = F.to_float (penetrability_l_u ch.l (F.of_float (k_e *. ch.a_ch))) in
            sqrt_pe_arr.(k) <- sqrt (Float.max 0.0 p_e);
            phi_arr.(k) <- F.to_float (phase_shift_l_u ch.l (F.of_float (k_e *. ch.a_sc))))
        done;
        let mm = m * m in
        if mm > Array.length scratch.rml_r_re then ensure_rml_mat_scratch scratch mm;
        let r_re = scratch.rml_r_re in
        let r_im = scratch.rml_r_im in
        let amps = scratch.rml_amps in
        for k = 0 to mm - 1 do
          r_re.(k) <- 0.0;
          r_im.(k) <- 0.0
        done;
        let res_arr = sg.resonances in
        let n_res = Iarray.length res_arr in
        for r_idx = 0 to n_res - 1 do
          let res = Iarray.get res_arr r_idx in
          let ac_arr = res.amp_const in
          let up_arr = res.amp_use_sqrt_pe in
          for k = 0 to m - 1 do
            let ac = Iarray.get ac_arr k in
            amps.(k) <- (if Iarray.get up_arr k then ac *. sqrt_pe_arr.(k) else ac)
          done;
          let diff = res.er -. e_ev in
          let hgg = res.half_gg in
          let denom = (diff *. diff) +. (hgg *. hgg) in
          if denom > 0.0
          then (
            let inv_re = diff /. denom in
            let inv_im = hgg /. denom in
            for a = 0 to m - 1 do
              let aa = amps.(a) in
              let row_off = a * m in
              for b = 0 to m - 1 do
                let prod = aa *. amps.(b) in
                let idx = row_off + b in
                r_re.(idx) <- r_re.(idx) +. (prod *. inv_re);
                r_im.(idx) <- r_im.(idx) +. (prod *. inv_im)
              done
            done)
        done;
        let m_re = scratch.rml_m_re in
        let m_im = scratch.rml_m_im in
        let a_re = scratch.rml_a_re in
        let a_im = scratch.rml_a_im in
        let w_re = scratch.rml_w_re in
        let w_im = scratch.rml_w_im in
        for a = 0 to m - 1 do
          let row_off = a * m in
          for b = 0 to m - 1 do
            let idx = row_off + b in
            m_re.(idx) <- (if a = b then 1.0 else 0.0) +. r_im.(idx);
            m_im.(idx) <- -.r_re.(idx)
          done
        done;
        if not (invert_complex_matrix_into m m_re m_im a_re a_im w_re w_im)
        then
          err_opt
          <- err_opt_trunc
               (if m = 1
                then "singular 1x1 complex R-matrix"
                else "singular complex R-matrix")
        else (
          let g_j = sg.g_j in
          let phi_i = phi_arr.(i_inc) in
          let mutable fis_sq = #0.0 in
          let mutable s_el_j = 0.0 in
          for c = 0 to m - 1 do
            let ph = -.(phi_i +. phi_arr.(c)) in
            let er = cos ph in
            let ei = sin ph in
            let delta = if c = i_inc then 1.0 else 0.0 in
            let idx = (i_inc * m) + c in
            let zr = (2.0 *. w_re.(idx)) -. delta in
            let zi = 2.0 *. w_im.(idx) in
            let ur = (er *. zr) -. (ei *. zi) in
            let ui = (er *. zi) +. (ei *. zr) in
            let mag2 = (ur *. ur) +. (ui *. ui) in
            if (Iarray.get chs c).is_fis then fis_sq <- F.add fis_sq (F.of_float mag2);
            if c = i_inc
            then (
              let d_re = 1.0 -. ur in
              s_el_j <- pi_over_k2 *. g_j *. ((d_re *. d_re) +. (ui *. ui)))
          done;
          let mutable cap_quad = #0.0 in
          for a = 0 to m - 1 do
            let ia = (i_inc * m) + a in
            let row_off = a * m in
            for b = 0 to m - 1 do
              let ib = (i_inc * m) + b in
              let ir = r_im.(row_off + b) in
              if ir <> 0.0
              then
                cap_quad
                <- F.add
                     cap_quad
                     (F.of_float
                        (ir *. ((w_re.(ia) *. w_re.(ib)) +. (w_im.(ia) *. w_im.(ib)))))
            done
          done;
          let s_fis_j = pi_over_k2 *. g_j *. F.to_float fis_sq in
          let s_cap_j = pi_over_k2 *. g_j *. Float.max 0.0 (4.0 *. F.to_float cap_quad) in
          acc_el <- F.add acc_el (F.of_float s_el_j);
          acc_cap <- F.add acc_cap (F.of_float s_cap_j);
          acc_fis <- F.add acc_fis (F.of_float s_fis_j)));
      sg_idx <- sg_idx + 1
    done;
    if Option.is_some err_opt
    then err_opt
    else (
      ob.(0) <- F.to_float acc_el;
      ob.(1) <- F.to_float acc_cap;
      ob.(2) <- F.to_float acc_fis;
      None))
;;

let eval_prepared_range_loop
  (scratch : eval_scratch)
  (sec : prepared_section)
  (e_ev_u : float#)
  ~(half_open_max : float)
  (out : float array)
  ~(offset : int)
  : E.t option
  =
  let e_ev = F.to_float e_ev_u in
  if (not (Float.is_finite e_ev)) || e_ev <= 0.0
  then err_opt_non_pos e_ev
  else (
    let ranges = sec.ranges in
    let n = Iarray.length ranges in
    let ob = scratch.out_buf in
    let mutable a_el = #0.0 in
    let mutable a_cap = #0.0 in
    let mutable a_fis = #0.0 in
    let mutable err_opt = None in
    let mutable i = 0 in
    while i < n && Option.is_none err_opt do
      let rr = Iarray.get ranges i in
      let in_range =
        if half_open_max > Float.neg_infinity
        then
          e_ev >= rr.e_lo
          && (e_ev < rr.e_hi || (e_ev = rr.e_hi && rr.e_hi >= half_open_max))
        else e_ev >= rr.e_lo && e_ev <= rr.e_hi
      in
      if in_range
      then (
        match rr.formalism with
        | Rml ->
          (match rr.rml with
           | None ->
             err_opt <- err_opt_trunc "RML resolved range missing rml_data payload"
           | Some rml ->
             (match eval_prepared_rml_range_u ~scratch rml e_ev_u with
              | Some e -> err_opt <- Some e
              | None ->
                a_el <- F.add a_el (F.of_float ob.(0));
                a_cap <- F.add a_cap (F.of_float ob.(1));
                a_fis <- F.add a_fis (F.of_float ob.(2))))
        | Slbw | Mlbw | Reich_moore ->
          let lws = rr.l_waves in
          let n_lw = Iarray.length lws in
          let mutable li = 0 in
          while li < n_lw && Option.is_none err_opt do
            let lw = Iarray.get lws li in
            let ok =
              match rr.formalism with
              | Slbw ->
                slbw_prepared_l_wave_u ob lw e_ev_u;
                true
              | Mlbw ->
                mlbw_prepared_l_wave_u ob lw e_ev_u;
                true
              | Reich_moore -> rm_prepared_l_wave_u scratch lw e_ev_u
              | Rml -> true
            in
            if not ok
            then err_opt <- err_opt_trunc "singular complex R-matrix"
            else (
              a_el <- F.add a_el (F.of_float ob.(0));
              a_cap <- F.add a_cap (F.of_float ob.(1));
              a_fis <- F.add a_fis (F.of_float ob.(2));
              li <- li + 1)
          done);
      i <- i + 1
    done;
    if Option.is_none err_opt
    then (
      out.(offset) <- F.to_float a_el;
      out.(offset + 1) <- F.to_float a_cap;
      out.(offset + 2) <- F.to_float a_fis);
    err_opt)
;;

let eval_prepared_into_arr
  (scratch : eval_scratch)
  (sec : prepared_section)
  (e_ev_u : float#)
  (out : float array)
  ~(offset : int)
  : E.t option
  =
  eval_prepared_range_loop
    scratch
    sec
    e_ev_u
    ~half_open_max:Float.neg_infinity
    out
    ~offset
;;

let eval_prepared_grid_into_arr
  (scratch : eval_scratch)
  (sec : prepared_section)
  (e_ev_u : float#)
  ~(e_max_grid : float)
  (out : float array)
  ~(offset : int)
  : E.t option
  =
  eval_prepared_range_loop scratch sec e_ev_u ~half_open_max:e_max_grid out ~offset
;;

(* - MF=2/MT=151 tape parser section - *)

let parse_l_wave_list ~(formalism : formalism) (tape : Endf_record.tape) (idx : int)
  : (l_wave * int, E.t) result
  =
  match Endf_record.read_list_tape tape idx with
  | Error e -> err_endf e
  | Ok (lr, next_idx) ->
    let head = lr.head in
    let awri = head.c1 in
    let c2 = head.c2 in
    let l = head.l1 in
    let nrs = head.n2 in
    if l < 0
    then err_unsupported_l l
    else if (not (Float.is_finite awri)) || awri <= 0.0
    then err_truncated "non-positive or non-finite AWRI in MF=2 l-wave LIST"
    else if nrs < 0
    then err_truncated "negative NRS in MF=2 l-wave LIST"
    else if Array.length lr.values < nrs * 6
    then
      err_truncated
        (Printf.sprintf
           "MF=2 l-wave LIST: expected %d values for NRS=%d, got %d"
           (nrs * 6)
           nrs
           (Array.length lr.values))
    else (
      match formalism with
      | Reich_moore ->
        let resonances_rm =
          Array.make
            nrs
            { er_ev = Units.ev 0.0
            ; aj = 0.0
            ; gn_ev = 0.0
            ; gg_ev = 0.0
            ; gfa_ev = 0.0
            ; gfb_ev = 0.0
            }
        in
        let rec fill i =
          if i >= nrs
          then
            Ok
              ( { l
                ; awri
                ; qx_ev = 0.0
                ; apl_1e12cm = c2
                ; resonances_bw = [||]
                ; resonances_rm
                }
              , next_idx )
          else (
            let base = i * 6 in
            let er = lr.values.(base) in
            let aj = lr.values.(base + 1) in
            let gn = lr.values.(base + 2) in
            let gg = lr.values.(base + 3) in
            let gfa = lr.values.(base + 4) in
            let gfb = lr.values.(base + 5) in
            if (not (Float.is_finite er)) || er = 0.0
            then err_non_positive_energy er
            else if not (Float.is_finite aj)
            then err_invalid_spin aj
            else if (not (Float.is_finite gn)) || gn < 0.0
            then err_negative_width ~idx:i ~width:gn
            else if (not (Float.is_finite gg)) || gg < 0.0
            then err_negative_width ~idx:i ~width:gg
            else if (not (Float.is_finite gfa)) || not (Float.is_finite gfb)
            then err_negative_width ~idx:i ~width:gfa
            else (
              resonances_rm.(i)
              <- { er_ev = Units.ev er
                 ; aj
                 ; gn_ev = gn
                 ; gg_ev = gg
                 ; gfa_ev = gfa
                 ; gfb_ev = gfb
                 };
              fill (i + 1)))
        in
        fill 0
      | Slbw | Mlbw | Rml ->
        let resonances_bw =
          Array.make
            nrs
            { er_ev = Units.ev 0.0
            ; aj = 0.0
            ; gt_ev = 0.0
            ; gn_ev = 0.0
            ; gg_ev = 0.0
            ; gf_ev = 0.0
            }
        in
        let rec fill i =
          if i >= nrs
          then
            Ok
              ( { l
                ; awri
                ; qx_ev = c2
                ; apl_1e12cm = 0.0
                ; resonances_bw
                ; resonances_rm = [||]
                }
              , next_idx )
          else (
            let base = i * 6 in
            let er = lr.values.(base) in
            let aj = lr.values.(base + 1) in
            let gt = lr.values.(base + 2) in
            let gn = lr.values.(base + 3) in
            let gg = lr.values.(base + 4) in
            let gf = lr.values.(base + 5) in
            if (not (Float.is_finite er)) || er = 0.0
            then err_non_positive_energy er
            else if not (Float.is_finite aj)
            then err_invalid_spin aj
            else if (not (Float.is_finite gt)) || gt < 0.0
            then err_negative_width ~idx:i ~width:gt
            else if (not (Float.is_finite gn)) || gn < 0.0
            then err_negative_width ~idx:i ~width:gn
            else if (not (Float.is_finite gg)) || gg < 0.0
            then err_negative_width ~idx:i ~width:gg
            else if (not (Float.is_finite gf)) || gf < 0.0
            then err_negative_width ~idx:i ~width:gf
            else (
              resonances_bw.(i)
              <- { er_ev = Units.ev er
                 ; aj
                 ; gt_ev = gt
                 ; gn_ev = gn
                 ; gg_ev = gg
                 ; gf_ev = gf
                 };
              fill (i + 1)))
        in
        fill 0)
;;

(** Parses an R-Matrix Limited ([LRF = 7]) resolved range body. *)
let parse_rml_range
  (tape : Endf_record.tape)
  (idx : int)
  (el : float)
  (eh : float)
  (naps : int)
  : (resolved_range * int, E.t) result
  =
  match Endf_record.parse_cont_tape tape idx with
  | Error e -> err_endf e
  | Ok ctrl ->
    let ifg = ctrl.l1 in
    let krm = ctrl.l2 in
    let njs = ctrl.n1 in
    let krl = ctrl.n2 in
    if krm <> 1 && krm <> 2 && krm <> 3
    then err_unsupported_formalism 7
    else if njs < 0
    then err_truncated "negative NJS in MF=2 LRF=7"
    else (
      match Endf_record.read_list_tape tape (idx + 1) with
      | Error e -> err_endf e
      | Ok (pp_lr, sg_start) ->
        let npp = pp_lr.head.l1 in
        if npp <= 0 || Array.length pp_lr.values < 12 * npp
        then err_truncated "truncated particle-pair LIST in MF=2 LRF=7"
        else (
          let pairs =
            Array.init npp (fun i ->
              let b = i * 12 in
              { ma = pp_lr.values.(b)
              ; mb = pp_lr.values.(b + 1)
              ; za = pp_lr.values.(b + 2)
              ; zb = pp_lr.values.(b + 3)
              ; ia = pp_lr.values.(b + 4)
              ; ib = pp_lr.values.(b + 5)
              ; q_ev = pp_lr.values.(b + 6)
              ; pnt = int_of_float (Float.round pp_lr.values.(b + 7))
              ; shf = int_of_float (Float.round pp_lr.values.(b + 8))
              ; mt = int_of_float (Float.round pp_lr.values.(b + 9))
              ; pa = pp_lr.values.(b + 10)
              ; pb = pp_lr.values.(b + 11)
              })
          in
          let rec read_sgs sg_i cur_idx acc =
            if sg_i >= njs
            then (
              let spin =
                if npp = 0
                then 0.0
                else (
                  match Array.find_opt (fun p -> p.mt = 2) pairs with
                  | Some p -> Float.max 0.0 p.ib
                  | None ->
                    (match
                       Array.find_opt (fun p -> abs_float (p.ma -. 1.0) < 0.1) pairs
                     with
                     | Some p -> Float.max 0.0 p.ib
                     | None -> Float.max 0.0 pairs.(0).ib))
              in
              let rml =
                { ifg; krm; krl; pairs; spin_groups = Array.of_list (List.rev acc) }
              in
              Ok
                ( { e_lo_ev = Units.ev el
                  ; e_hi_ev = Units.ev eh
                  ; formalism = Rml
                  ; naps
                  ; spin
                  ; ap_1e12cm = 0.0
                  ; ap_tab = None
                  ; l_waves = [||]
                  ; rml = Some rml
                  }
                , cur_idx ))
            else (
              match Endf_record.read_list_tape tape cur_idx with
              | Error e -> err_endf e
              | Ok (ch_lr, res_idx) ->
                let aj = ch_lr.head.c1 in
                let pj = ch_lr.head.c2 in
                let kbk = ch_lr.head.l1 in
                let kps = ch_lr.head.l2 in
                let nch = ch_lr.head.n2 in
                if kbk <> 0 || kps <> 0
                then
                  err_truncated
                    (Printf.sprintf "MF=2 LRF=7 unsupported KBK=%d KPS=%d" kbk kps)
                else if nch < 0 || Array.length ch_lr.values < 6 * nch
                then err_truncated "truncated channel LIST in MF=2 LRF=7"
                else (
                  let channels =
                    Array.init nch (fun c ->
                      let b = c * 6 in
                      { ppi = int_of_float (Float.round ch_lr.values.(b))
                      ; l = int_of_float (Float.round ch_lr.values.(b + 1))
                      ; sch = ch_lr.values.(b + 2)
                      ; bnd = ch_lr.values.(b + 3)
                      ; ape = ch_lr.values.(b + 4)
                      ; apt = ch_lr.values.(b + 5)
                      })
                  in
                  match Endf_record.read_list_tape tape res_idx with
                  | Error e -> err_endf e
                  | Ok (rs_lr, next_idx) ->
                    let nrs = rs_lr.head.l2 in
                    let stride = (nch + 6) / 6 * 6 in
                    if nrs < 0 || (nrs > 0 && Array.length rs_lr.values < nrs * stride)
                    then err_truncated "truncated resonance LIST in MF=2 LRF=7"
                    else (
                      let resonances =
                        if nrs = 0
                        then [||]
                        else
                          Array.init nrs (fun r ->
                            let b = r * stride in
                            let er = rs_lr.values.(b) in
                            let gammas =
                              Array.init nch (fun c -> rs_lr.values.(b + 1 + c))
                            in
                            { er_ev = Units.ev er; gammas })
                      in
                      read_sgs
                        (sg_i + 1)
                        next_idx
                        ({ aj; pj; channels; resonances } :: acc))))
          in
          read_sgs 0 sg_start []))
;;

let parse_resolved_range
  (tape : Endf_record.tape)
  (idx : int)
  (el : float)
  (eh : float)
  (lrf : int)
  (naps : int)
  ~(ap_tab : Endf_tab.tab1 option)
  : (resolved_range * int, E.t) result
  =
  let formalism_res =
    match lrf with
    | 1 -> Ok Slbw
    | 2 -> Ok Mlbw
    | 3 -> Ok Reich_moore
    | 7 -> Ok Rml
    | 4 -> err_unsupported_formalism lrf
    | _ -> err_invalid_lrf lrf
  in
  match formalism_res with
  | Error e -> Error e
  | Ok Rml ->
    if (not (Float.is_finite el)) || (not (Float.is_finite eh)) || not (el < eh)
    then err_truncated "invalid resolved-resonance range bounds (EL >= EH or non-finite)"
    else parse_rml_range tape idx el eh naps
  | Ok formalism ->
    if (not (Float.is_finite el)) || (not (Float.is_finite eh)) || not (el < eh)
    then err_truncated "invalid resolved-resonance range bounds (EL >= EH or non-finite)"
    else if naps <> 0 && naps <> 1 && naps <> 2
    then err_truncated "invalid NAPS flag in MF=2 resolved range (expected 0, 1, or 2)"
    else (
      match Endf_record.parse_cont_tape tape idx with
      | Error e -> err_endf e
      | Ok head ->
        let spin = head.c1 in
        let ap_1e12cm = head.c2 in
        let nls = head.n1 in
        if (not (Float.is_finite spin)) || spin < 0.0
        then err_invalid_spin spin
        else if (not (Float.is_finite ap_1e12cm)) || ap_1e12cm < 0.0
        then err_truncated "negative or non-finite AP in MF=2 resolved range"
        else if nls < 0
        then err_truncated "negative NLS in MF=2 resolved range"
        else (
          let l_waves =
            Array.make
              nls
              { l = 0
              ; awri = 0.0
              ; qx_ev = 0.0
              ; apl_1e12cm = 0.0
              ; resonances_bw = [||]
              ; resonances_rm = [||]
              }
          in
          let rec read_l_waves i cur_idx =
            if i >= nls
            then
              Ok
                ( { e_lo_ev = Units.ev el
                  ; e_hi_ev = Units.ev eh
                  ; formalism
                  ; naps
                  ; spin
                  ; ap_1e12cm
                  ; ap_tab
                  ; l_waves
                  ; rml = None
                  }
                , cur_idx )
            else (
              match parse_l_wave_list ~formalism tape cur_idx with
              | Error e -> Error e
              | Ok (lw, next_idx) ->
                l_waves.(i) <- lw;
                read_l_waves (i + 1) next_idx)
          in
          read_l_waves 0 (idx + 1)))
;;

(** Parses an unresolved resonance range ([LRU = 2]) body into structured
    [unresolved_range] data (supports [LRF=1] with [LFW=0/1], and [LRF=2]). *)
let parse_unresolved_range
  (tape : Endf_record.tape)
  (idx : int)
  (el : float)
  (eh : float)
  ~(lfw : int)
  ~(lrf : int)
  : (unresolved_range * int, E.t) result
  =
  let build_range lssf spin ap_1e12cm (groups : urr_j_group list) =
    let points =
      match groups with
      | [] -> [||]
      | g0 :: _ -> g0.points
    in
    { e_lo_ev = Units.ev el
    ; e_hi_ev = Units.ev eh
    ; lrf
    ; lssf
    ; spin
    ; ap_1e12cm
    ; points
    ; groups = Array.of_list (List.rev groups)
    }
  in
  match lrf with
  | 1 when lfw = 0 ->
    (match Endf_record.parse_cont_tape tape idx with
     | Error e -> err_endf e
     | Ok head ->
       let spin = head.c1 in
       let ap = head.c2 in
       let lssf = head.l1 in
       let nls = head.n1 in
       if nls < 0
       then err_truncated "negative NLS in MF=2 LRU=2/LRF=1/LFW=0"
       else (
         let rec read_l li cur_idx acc =
           if li >= nls
           then Ok (build_range lssf spin ap acc, cur_idx)
           else (
             match Endf_record.read_list_tape tape cur_idx with
             | Error e -> err_endf e
             | Ok (lr, next_idx) ->
               let awri = lr.head.c1 in
               let l = lr.head.l1 in
               let njs = lr.head.n2 in
               if njs < 0 || Array.length lr.values < 6 * njs
               then err_truncated "truncated J-group LIST in LRU=2/LRF=1/LFW=0"
               else (
                 let rec add_j ji g_acc =
                   if ji >= njs
                   then read_l (li + 1) next_idx g_acc
                   else (
                     let b = ji * 6 in
                     let d_ev = lr.values.(b) in
                     let aj = lr.values.(b + 1) in
                     let amun = lr.values.(b + 2) in
                     let gn_ev = lr.values.(b + 3) in
                     let gg_ev = lr.values.(b + 4) in
                     let pt =
                       { energy_ev = Units.ev (0.5 *. (el +. eh))
                       ; d_ev
                       ; gx_ev = 0.0
                       ; gn_ev
                       ; gg_ev
                       ; gf_ev = 0.0
                       }
                     in
                     let grp =
                       { l
                       ; aj
                       ; awri
                       ; amux = 0.0
                       ; amun
                       ; amug = 0.0
                       ; amuf = 0.0
                       ; interp = Endf_tab.Histogram
                       ; points = [| pt |]
                       }
                     in
                     add_j (ji + 1) (grp :: g_acc))
                 in
                 add_j 0 acc))
         in
         read_l 0 (idx + 1) []))
  | 1 when lfw = 1 ->
    (match Endf_record.read_list_tape tape idx with
     | Error e -> err_endf e
     | Ok (lr, next_idx) ->
       let spin = lr.head.c1 in
       let ap = lr.head.c2 in
       let lssf = lr.head.l1 in
       let ne = lr.head.n1 in
       let nls = lr.head.n2 in
       if ne < 0 || nls < 0 || Array.length lr.values < ne
       then err_truncated "truncated header LIST in LRU=2/LRF=1/LFW=1"
       else (
         let es = Array.sub lr.values 0 ne in
         let rec read_l li cur_idx acc =
           if li >= nls
           then Ok (build_range lssf spin ap acc, cur_idx)
           else (
             match Endf_record.parse_cont_tape tape cur_idx with
             | Error e -> err_endf e
             | Ok lh ->
               let awri = lh.c1 in
               let l = lh.l1 in
               let njs = lh.n1 in
               let rec read_j ji j_idx g_acc =
                 if ji >= njs
                 then read_l (li + 1) j_idx g_acc
                 else (
                   match Endf_record.read_list_tape tape j_idx with
                   | Error e -> err_endf e
                   | Ok (jlr, next_j) ->
                     if Array.length jlr.values < 6 + ne
                     then err_truncated "truncated J-group LIST in LRU=2/LRF=1/LFW=1"
                     else (
                       let d_ev = jlr.values.(0) in
                       let aj = jlr.values.(1) in
                       let amun = jlr.values.(2) in
                       let gn_ev = jlr.values.(3) in
                       let gg_ev = jlr.values.(4) in
                       let pts =
                         Array.init ne (fun k ->
                           { energy_ev = Units.ev es.(k)
                           ; d_ev
                           ; gx_ev = 0.0
                           ; gn_ev
                           ; gg_ev
                           ; gf_ev = jlr.values.(6 + k)
                           })
                       in
                       let grp =
                         { l
                         ; aj
                         ; awri
                         ; amux = 0.0
                         ; amun
                         ; amug = 0.0
                         ; amuf = float_of_int jlr.head.l2
                         ; interp = Endf_tab.Lin_lin
                         ; points = pts
                         }
                       in
                       read_j (ji + 1) next_j (grp :: g_acc)))
               in
               read_j 0 (cur_idx + 1) acc)
         in
         read_l 0 next_idx []))
  | 2 ->
    (match Endf_record.parse_cont_tape tape idx with
     | Error e -> err_endf e
     | Ok head ->
       let spin = head.c1 in
       let ap = head.c2 in
       let lssf = head.l1 in
       let nls = head.n1 in
       if nls < 0
       then err_truncated "negative NLS in MF=2 LRU=2/LRF=2"
       else (
         let rec read_l li cur_idx acc =
           if li >= nls
           then Ok (build_range lssf spin ap acc, cur_idx)
           else (
             match Endf_record.parse_cont_tape tape cur_idx with
             | Error e -> err_endf e
             | Ok lh ->
               let awri = lh.c1 in
               let l = lh.l1 in
               let njs = lh.n1 in
               let rec read_j ji j_idx g_acc =
                 if ji >= njs
                 then read_l (li + 1) j_idx g_acc
                 else (
                   match Endf_record.read_list_tape tape j_idx with
                   | Error e -> err_endf e
                   | Ok (jlr, next_j) ->
                     let aj = jlr.head.c1 in
                     let interp =
                       match Endf_tab.law_of_int jlr.head.l1 with
                       | Some law -> law
                       | None -> Endf_tab.Lin_lin
                     in
                     let ne = jlr.head.n2 in
                     if ne < 0 || Array.length jlr.values < 6 + (6 * ne)
                     then err_truncated "truncated J-group LIST in LRU=2/LRF=2"
                     else (
                       let amux = jlr.values.(2) in
                       let amun = jlr.values.(3) in
                       let amug = jlr.values.(4) in
                       let amuf = jlr.values.(5) in
                       let pts =
                         Array.init ne (fun k ->
                           let b = 6 + (6 * k) in
                           { energy_ev = Units.ev jlr.values.(b)
                           ; d_ev = jlr.values.(b + 1)
                           ; gx_ev = jlr.values.(b + 2)
                           ; gn_ev = jlr.values.(b + 3)
                           ; gg_ev = jlr.values.(b + 4)
                           ; gf_ev = jlr.values.(b + 5)
                           })
                       in
                       let grp =
                         { l; aj; awri; amux; amun; amug; amuf; interp; points = pts }
                       in
                       read_j (ji + 1) next_j (grp :: g_acc)))
               in
               read_j 0 (cur_idx + 1) acc)
         in
         read_l 0 (idx + 1) []))
  | 1 -> err_truncated "invalid LFW flag in MF=2 LRU=2/LRF=1 (expected 0 or 1)"
  | _ -> err_invalid_lrf lrf
;;

let parse_tape (tape : Endf_record.tape) : (mf2_section list, E.t) result =
  let n = Endf_record.tape_length tape in
  let parse_ranges zai awr abn lfw ner start_idx =
    let rec loop range_idx rng_idx acc_resolved acc_unresolved =
      if range_idx >= ner
      then
        Ok
          ( { zai
            ; awr
            ; abn
            ; resolved = Array.of_list (List.rev acc_resolved)
            ; unresolved = Array.of_list (List.rev acc_unresolved)
            }
          , rng_idx )
      else (
        match Endf_record.parse_cont_tape tape rng_idx with
        | Error e -> err_endf e
        | Ok range_head ->
          let el = range_head.c1 in
          let eh = range_head.c2 in
          let lru = range_head.l1 in
          let lrf = range_head.l2 in
          let nro = range_head.n1 in
          let naps = range_head.n2 in
          let ap_tab_res =
            if nro = 0
            then Ok (None, rng_idx + 1)
            else if nro = 1
            then (
              match Endf_tab.parse_tab1_tape tape (rng_idx + 1) with
              | Error e -> Error (E.Endf_tab_error e)
              | Ok (tab, next_idx) -> Ok (Some tab, next_idx))
            else err_unsupported_nro nro
          in
          (match ap_tab_res with
           | Error e -> Error e
           | Ok (ap_tab, body_idx) ->
             if lru = 0
             then (
               match Endf_record.parse_cont_tape tape body_idx with
               | Error e -> err_endf e
               | Ok _ -> loop (range_idx + 1) (body_idx + 1) acc_resolved acc_unresolved)
             else if lru = 1
             then (
               match parse_resolved_range tape body_idx el eh lrf naps ~ap_tab with
               | Error e -> Error e
               | Ok (rr, next_idx) ->
                 loop (range_idx + 1) next_idx (rr :: acc_resolved) acc_unresolved)
             else if lru = 2
             then (
               match parse_unresolved_range tape body_idx el eh ~lfw ~lrf with
               | Error e -> Error e
               | Ok (ur, next_idx) ->
                 let ur =
                   match ap_tab with
                   | Some tab when ur.ap_1e12cm = 0.0 ->
                     let v = eval_ap_tab_clamped tab (0.5 *. (el +. eh)) in
                     if v > 0.0 then { ur with ap_1e12cm = v } else ur
                   | _ -> ur
                 in
                 loop (range_idx + 1) next_idx acc_resolved (ur :: acc_unresolved))
             else err_invalid_lru lru))
    in
    loop 0 start_idx [] []
  in
  let parse_isotopes awr nis start_idx =
    let rec loop iso_idx cur_idx acc =
      if iso_idx >= nis
      then Ok (List.rev acc, cur_idx)
      else (
        match Endf_record.parse_cont_tape tape cur_idx with
        | Error e -> err_endf e
        | Ok iso_head ->
          let zai_float = iso_head.c1 in
          let abn = iso_head.c2 in
          let lfw = iso_head.l2 in
          let ner = iso_head.n1 in
          let zai_int = int_of_float (Float.round zai_float) in
          let z = zai_int / 1000 in
          let a = zai_int mod 1000 in
          (match Nuclide_id.make ~z ~a ~isomer:0 with
           | Error e -> err_endf (R.Invalid_nuclide e)
           | Ok zai ->
             (match parse_ranges zai awr abn lfw ner (cur_idx + 1) with
              | Error e -> Error e
              | Ok (section, next_idx) -> loop (iso_idx + 1) next_idx (section :: acc))))
    in
    loop 0 start_idx []
  in
  let rec find_sections i acc =
    if i >= n
    then Ok (List.rev acc)
    else if tape.mf.(i) = 2 && tape.mt.(i) = 151
    then (
      match Endf_record.parse_cont_tape tape i with
      | Error e -> err_endf e
      | Ok head ->
        let awr = head.c2 in
        let nis = head.n1 in
        (match parse_isotopes awr nis (i + 1) with
         | Error e -> Error e
         | Ok (sections, next_idx) ->
           find_sections next_idx (List.rev_append sections acc)))
    else find_sections (i + 1) acc
  in
  find_sections 0 []
;;

let parse_string (s : string) : (mf2_section list, E.t) result =
  match Endf_record.read_tape s with
  | Error e -> err_endf e
  | Ok tape -> parse_tape tape
;;

let parse_file (path : string) : (mf2_section list, E.t) result =
  parse_string (Endf_record.read_file_string path)
;;
