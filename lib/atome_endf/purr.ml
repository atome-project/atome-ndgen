(* SPDX-License-Identifier: MIT *)

open Atome_units
module F = Stdlib_upstream_compatible.Float_u
module I64 = Stdlib_upstream_compatible.Int64_u
module E = Atome_error.Purr

(* - constants section - *)

let pi = 4.0 *. atan 1.0
let two_pi = 2.0 *. pi
let inv_sqrt_pi = 1.0 /. sqrt pi
let k_boltzmann_ev_per_k = 8.617333262e-5
let voigt_half_n = 16
let voigt_dt = 6.0 /. float_of_int voigt_half_n

(* Precomputed 16-point symmetric midpoint quadrature nodes (2*t) and weights (exp(-t^2) *
   dt) on [0, 6] for [voigt_psi_u]. Stored as immutable [float iarray] so portable worker
   domains read them concurrently without copying or synchronization. *)
let voigt_two_t : float iarray =
  Iarray.init voigt_half_n (fun i -> 2.0 *. (float_of_int i +. 0.5) *. voigt_dt)
;;

let voigt_w : float iarray =
  Iarray.init voigt_half_n (fun i ->
    let t = (float_of_int i +. 0.5) *. voigt_dt in
    exp (-.(t *. t)) *. voigt_dt)
;;

(* - SplitMix64 section - *)

(** Allocation-free unboxed [SplitMix64] finalizer using [int64_u] (avoids 16-byte heap
    boxes for intermediate 64-bit words inside inner ladder-sampling loops). *)
let[@inline] [@zero_alloc] splitmix64_u (x : int64_u) : int64_u =
  let z = I64.add x #0x9E3779B97F4A7C15L in
  let z = I64.mul (I64.logxor z (I64.shift_right_logical z 30)) #0xBF58476D1CE4E5B9L in
  let z = I64.mul (I64.logxor z (I64.shift_right_logical z 27)) #0x94D049BB133111EBL in
  I64.logxor z (I64.shift_right_logical z 31)
;;

let[@inline] splitmix64 (x : int64) : int64 = I64.to_int64 (splitmix64_u (I64.of_int64 x))

(** Allocation-free counter-based random word using [int64_u]. *)
let[@inline] [@zero_alloc] draw_word_u (seed : int64_u) (counter : int64_u) : int64_u =
  splitmix64_u (I64.logxor (splitmix64_u seed) counter)
;;

let[@inline] draw_word (seed : int64) (counter : int64) : int64 =
  I64.to_int64 (draw_word_u (I64.of_int64 seed) (I64.of_int64 counter))
;;

(** Allocation-free uniform [[0, 1)] variate (53 random bits) using [int64_u] -> [float#]. *)
let[@inline] [@zero_alloc] uniform_draw_u (seed : int64_u) (counter : int64_u) : float# =
  let top53 = I64.shift_right_logical (draw_word_u seed counter) 11 in
  F.mul (F.of_float (I64.to_float top53)) (F.of_float (1.0 /. 9_007_199_254_740_992.0))
;;

let[@inline] uniform_draw (seed : int64) (counter : int64) : float =
  F.to_float (uniform_draw_u (I64.of_int64 seed) (I64.of_int64 counter))
;;

(* - internal helpers section - *)

(** Standard normal draw via Box-Muller using two consecutive [int64_u] counter slots. *)
let[@inline] [@zero_alloc] normal_draw_u (seed : int64_u) (counter : int64_u) : float# =
  let u1 = F.max (F.of_float 1e-15) (uniform_draw_u seed counter) in
  let u2 = uniform_draw_u seed (I64.add counter #1L) in
  F.mul
    (F.of_float (sqrt (-2.0 *. log (F.to_float u1))))
    (F.of_float (cos (two_pi *. F.to_float u2)))
;;

(** Wigner nearest-neighbor level spacing [s = d_bar * sqrt((-4/pi) * ln(1 - u))]. *)
let[@inline] [@zero_alloc] wigner_spacing_u (d_bar : float#) (u : float#) : float# =
  let one_minus_u = F.max (F.of_float 1e-15) (F.sub #1.0 u) in
  F.mul d_bar (F.of_float (sqrt (-4.0 /. pi *. log (F.to_float one_minus_u))))
;;

(** Symmetric Voigt profile [psi(xi, x)] via precomputed 32-point symmetric midpoint
    quadrature (exact Lorentzian limit when [xi <= 0] or [xi > 50]). Keeps [acc] in an
    unboxed FP register via [let mutable acc = #0.0] under [[@zero_alloc]]. *)
let[@inline] [@zero_alloc] voigt_psi_u (xi : float#) (x : float#) : float# =
  let xif = F.to_float xi in
  if xif <= 0.0 || (not (xif < Float.infinity)) || xif > 50.0
  then F.div #1.0 (F.add #1.0 (F.mul x x))
  else (
    let inv_xi = F.div #1.0 xi in
    let mutable acc = #0.0 in
    for i = 0 to voigt_half_n - 1 do
      let two_t = F.of_float (Iarray.get voigt_two_t i) in
      let w = F.of_float (Iarray.get voigt_w i) in
      let shift = F.mul two_t inv_xi in
      let d1 = F.sub x shift in
      let d2 = F.add x shift in
      let l1 = F.div #1.0 (F.add #1.0 (F.mul d1 d1)) in
      let l2 = F.div #1.0 (F.add #1.0 (F.mul d2 d2)) in
      acc <- F.add acc (F.mul w (F.add l1 l2))
    done;
    F.mul (F.of_float inv_sqrt_pi) acc)
;;

(** Interpolates average URR parameters inside one [(l, J)] group at [energy_ev]. *)
let interp_urr_group (grp : Mf2_resonance.urr_j_group) (energy_ev : float) =
  let pts = grp.points in
  let n = Array.length pts in
  if n = 0
  then None
  else if n = 1 || energy_ev <= Units.to_float pts.(0).energy_ev
  then Some pts.(0)
  else if energy_ev >= Units.to_float pts.(n - 1).energy_ev
  then Some pts.(n - 1)
  else (
    let rec find lo hi =
      if hi - lo <= 1
      then lo
      else (
        let mid = (lo + hi) lsr 1 in
        if Units.to_float pts.(mid).energy_ev <= energy_ev
        then find mid hi
        else find lo mid)
    in
    let i = find 0 (n - 1) in
    let p0 = pts.(i) in
    let p1 = pts.(i + 1) in
    let e0 = Units.to_float p0.energy_ev in
    let e1 = Units.to_float p1.energy_ev in
    let t = if e1 > e0 then (energy_ev -. e0) /. (e1 -. e0) else 0.0 in
    let lerp a b = a +. (t *. (b -. a)) in
    Some
      { Mf2_resonance.energy_ev = Units.ev energy_ev
      ; d_ev = lerp p0.d_ev p1.d_ev
      ; gx_ev = lerp p0.gx_ev p1.gx_ev
      ; gn_ev = lerp p0.gn_ev p1.gn_ev
      ; gg_ev = lerp p0.gg_ev p1.gg_ev
      ; gf_ev = lerp p0.gf_ev p1.gf_ev
      })
;;

let[@inline] [@zero_alloc] derive_ladder_seed_u
  ~(base : int64_u)
  ~(zai : Nuclide_id.t)
  ~(temp_idx : int)
  ~(e_idx : int)
  ~(ladder_idx : int)
  : int64_u
  =
  let s = splitmix64_u (I64.logxor base (I64.of_int (Nuclide_id.to_int zai))) in
  let s = splitmix64_u (I64.logxor s (I64.of_int temp_idx)) in
  let s = splitmix64_u (I64.logxor s (I64.of_int e_idx)) in
  splitmix64_u (I64.logxor s (I64.of_int ladder_idx))
;;

let[@inline] [@zero_alloc] draw_chi2_k_u
  (seed : int64_u)
  (c : int64_u)
  (k : int)
  (mean : float#)
  : #(float# * int64_u)
  =
  if F.to_float mean <= 0.0
  then #(#0.0, c)
  else (
    let mutable cur = c in
    let mutable acc = #0.0 in
    for _ = 0 to k - 1 do
      let z = normal_draw_u seed cur in
      cur <- I64.add cur #2L;
      acc <- F.add acc (F.mul z z)
    done;
    #(F.div (F.mul mean acc) (F.of_float (float_of_int k)), cur))
;;

(* - probability-table generation section - *)

let generate_table
  ~(zai : Nuclide_id.t)
  ~(temp_idx : int)
  ~(e_idx : int)
  ~(temp_k : float)
  ~(energy_ev : float)
  ~(cfg : Njoy_pipeline.purr_config)
  (ur : Mf2_resonance.unresolved_range)
  : (Njoy_pipeline.prob_table, E.t) result
  =
  if cfg.n_bins <= 0 || cfg.n_ladders <= 0
  then Error (E.Invalid_config "n_bins and n_ladders must be > 0")
  else if (not (Float.is_finite temp_k)) || temp_k < 0.0
  then Error (E.Invalid_temperature (F.of_float temp_k))
  else if (not (Float.is_finite energy_ev)) || energy_ev <= 0.0
  then Error (E.Invalid_urr_params "energy_ev must be finite and > 0")
  else if Array.length ur.groups = 0
  then Error (E.Invalid_urr_params "unresolved range has no (l, J) groups")
  else (
    let n_lad = cfg.n_ladders in
    let s_tot = Array.make n_lad 0.0 in
    let s_el_arr = Array.make n_lad 0.0 in
    let s_fis_arr = Array.make n_lad 0.0 in
    let s_cap_arr = Array.make n_lad 0.0 in
    let n_res_side = 8 in
    let n_groups = Array.length ur.groups in
    (* Hoist potential scattering and per-group energy/temperature invariants outside the
       ladder loop. Use a bitmask for l < 62 instead of allocating a Hashtbl. *)
    let mutable seen_l_mask = 0 in
    let mutable seen_l_extra : int list = [] in
    let mutable pot_el = 0.0 in
    let grp_four_pi_gj = Array.make n_groups 0.0 in
    let grp_doppler = Array.make n_groups 0.0 in
    let grp_d_ev = Array.make n_groups 0.0 in
    let grp_gn_base = Array.make n_groups 0.0 in
    let grp_gg = Array.make n_groups 0.0 in
    let grp_gf = Array.make n_groups 0.0 in
    let grp_gx = Array.make n_groups 0.0 in
    let grp_kn = Array.make n_groups 0 in
    let grp_kg = Array.make n_groups 0 in
    let grp_kf = Array.make n_groups 0 in
    let grp_kx = Array.make n_groups 0 in
    let sqrt_e = sqrt energy_ev in
    for g_idx = 0 to n_groups - 1 do
      let grp = ur.groups.(g_idx) in
      let awri = if grp.awri > 0.0 then grp.awri else 238.0 in
      let k_e = Mf2_resonance.wave_number awri energy_ev in
      let pi_over_k2 = if k_e > 0.0 then pi /. (k_e *. k_e) else 0.0 in
      let l_seen =
        if grp.l >= 0 && grp.l < 62
        then seen_l_mask land (1 lsl grp.l) <> 0
        else List.mem grp.l seen_l_extra
      in
      if not l_seen
      then (
        if grp.l >= 0 && grp.l < 62
        then seen_l_mask <- seen_l_mask lor (1 lsl grp.l)
        else seen_l_extra <- grp.l :: seen_l_extra;
        let a_sc = Mf2_resonance.effective_radius awri ur.ap_1e12cm in
        let phi =
          match Mf2_resonance.phase_shift grp.l (k_e *. a_sc) with
          | Ok p -> p
          | Error _ -> k_e *. a_sc
        in
        let sp = sin phi in
        pot_el
        <- pot_el +. (float_of_int ((2 * grp.l) + 1) *. 4.0 *. pi_over_k2 *. sp *. sp));
      match interp_urr_group grp energy_ev with
      | None -> ()
      | Some pt ->
        if pt.d_ev > 0.0
        then (
          let g_j = Mf2_resonance.spin_factor (abs_float grp.aj) ur.spin in
          let a_ch = Mf2_resonance.channel_radius 0 awri ur.ap_1e12cm in
          let rho = k_e *. a_ch in
          let v_l =
            if grp.l = 0 || rho <= 0.0
            then 1.0
            else (
              match Mf2_resonance.penetrability grp.l rho with
              | Ok p -> p /. rho
              | Error _ -> 1.0)
          in
          grp_four_pi_gj.(g_idx) <- 4.0 *. pi_over_k2 *. g_j;
          grp_doppler.(g_idx)
          <- (if temp_k > 0.0
              then sqrt (4.0 *. k_boltzmann_ev_per_k *. temp_k *. energy_ev /. awri)
              else 0.0);
          grp_d_ev.(g_idx) <- pt.d_ev;
          grp_gn_base.(g_idx) <- pt.gn_ev *. sqrt_e *. v_l;
          grp_gg.(g_idx) <- pt.gg_ev;
          grp_gf.(g_idx) <- pt.gf_ev;
          grp_gx.(g_idx) <- pt.gx_ev;
          grp_kn.(g_idx) <- max 1 (int_of_float (Float.round (Float.max 1.0 grp.amun)));
          (* ENDF-6 §2.3.1: AMUG/AMUF/AMUX = 0 denotes constant width (no fluctuation). *)
          grp_kg.(g_idx)
          <- (if grp.amug <= 0.0 then 0 else int_of_float (Float.round grp.amug));
          grp_kf.(g_idx)
          <- (if grp.amuf <= 0.0 then 0 else int_of_float (Float.round grp.amuf));
          grp_kx.(g_idx)
          <- (if grp.amux <= 0.0 then 0 else int_of_float (Float.round grp.amux)))
    done;
    let seed_base_u = I64.of_int64 cfg.seed_base in
    let energy_u = F.of_float energy_ev in
    let pot_el_u = F.of_float pot_el in
    for l_idx = 0 to n_lad - 1 do
      let seed =
        derive_ladder_seed_u ~base:seed_base_u ~zai ~temp_idx ~e_idx ~ladder_idx:l_idx
      in
      let mutable c_cur = #0L in
      let mutable s_el = pot_el_u in
      let mutable s_fis = #0.0 in
      let mutable s_cap = #0.0 in
      for g_idx = 0 to n_groups - 1 do
        let d_ev_f = grp_d_ev.(g_idx) in
        if d_ev_f > 0.0
        then (
          let d_ev = F.of_float d_ev_f in
          let four_pi_gj = F.of_float grp_four_pi_gj.(g_idx) in
          let doppler_f = grp_doppler.(g_idx) in
          let doppler_delta = F.of_float doppler_f in
          let gn_base = F.of_float grp_gn_base.(g_idx) in
          let gg_mean = F.of_float grp_gg.(g_idx) in
          let gf_mean = F.of_float grp_gf.(g_idx) in
          let gx_mean = F.of_float grp_gx.(g_idx) in
          let kn = grp_kn.(g_idx) in
          let kg = grp_kg.(g_idx) in
          let kf = grp_kf.(g_idx) in
          let kx = grp_kx.(g_idx) in
          let u0 = uniform_draw_u seed c_cur in
          c_cur <- I64.add c_cur #1L;
          let mutable e_pos = F.add energy_u (F.mul u0 d_ev) in
          for side = 0 to 1 do
            let sign = if side = 0 then #1.0 else -#1.0 in
            if side = 1 then e_pos <- F.sub energy_u (F.mul (F.sub #1.0 u0) d_ev);
            for _ = 0 to n_res_side - 1 do
              let #(gn, c1) = draw_chi2_k_u seed c_cur kn gn_base in
              let #(gg, c2) =
                if kg <= 0 || F.to_float gg_mean <= 0.0
                then #(gg_mean, c1)
                else draw_chi2_k_u seed c1 kg gg_mean
              in
              let #(gf, c3) =
                if kf <= 0 || F.to_float gf_mean <= 0.0
                then #(gf_mean, c2)
                else draw_chi2_k_u seed c2 kf gf_mean
              in
              let #(gx, c4) =
                if kx <= 0 || F.to_float gx_mean <= 0.0
                then #(gx_mean, c3)
                else draw_chi2_k_u seed c3 kx gx_mean
              in
              c_cur <- c4;
              let gt = F.add (F.add gn gg) (F.add gf gx) in
              if F.to_float gt > 0.0
              then (
                let x = F.div (F.mul #2.0 (F.sub energy_u e_pos)) gt in
                let xi = if doppler_f > 0.0 then F.div gt doppler_delta else #0.0 in
                let psi = voigt_psi_u xi x in
                let peak_scale = F.mul (F.div (F.mul four_pi_gj gn) (F.mul gt gt)) psi in
                s_el <- F.add s_el (F.mul peak_scale gn);
                s_cap <- F.add s_cap (F.mul peak_scale gg);
                s_fis <- F.add s_fis (F.mul peak_scale gf));
              let u = uniform_draw_u seed c_cur in
              c_cur <- I64.add c_cur #1L;
              e_pos <- F.add e_pos (F.mul sign (wigner_spacing_u d_ev u))
            done
          done)
      done;
      let el = F.max #0.0 s_el in
      let fis = F.max #0.0 s_fis in
      let cap = F.max #0.0 s_cap in
      s_tot.(l_idx) <- F.to_float (F.add (F.add el fis) cap);
      s_el_arr.(l_idx) <- F.to_float el;
      s_fis_arr.(l_idx) <- F.to_float fis;
      s_cap_arr.(l_idx) <- F.to_float cap
    done;
    let order = Array.init n_lad (fun i -> i) in
    Array.sort (fun i j -> Float.compare s_tot.(i) s_tot.(j)) order;
    let n_bins = min cfg.n_bins n_lad in
    let bands =
      Array.init n_bins (fun b ->
        let lo = b * n_lad / n_bins in
        let hi = (b + 1) * n_lad / n_bins in
        let cnt = hi - lo in
        let mutable acc_el = #0.0 in
        let mutable acc_fis = #0.0 in
        let mutable acc_cap = #0.0 in
        for k = lo to hi - 1 do
          let idx = order.(k) in
          acc_el <- F.add acc_el (F.of_float s_el_arr.(idx));
          acc_fis <- F.add acc_fis (F.of_float s_fis_arr.(idx));
          acc_cap <- F.add acc_cap (F.of_float s_cap_arr.(idx))
        done;
        let inv_cnt =
          if cnt > 0 then F.div #1.0 (F.of_float (float_of_int cnt)) else #0.0
        in
        let ela = F.mul acc_el inv_cnt in
        let fis = F.mul acc_fis inv_cnt in
        let cap = F.mul acc_cap inv_cnt in
        let tot = F.add (F.add ela fis) cap in
        let prob = float_of_int cnt /. float_of_int n_lad in
        { Njoy_pipeline.prob
        ; tot_b = Units.barn (F.to_float tot)
        ; ela_b = Units.barn (F.to_float ela)
        ; fis_b = Units.barn (F.to_float fis)
        ; cap_b = Units.barn (F.to_float cap)
        })
    in
    Ok { Njoy_pipeline.energy_ev = Units.ev energy_ev; bands })
;;

let generate_urr_tables
  ~(zai : Nuclide_id.t)
  ~(temp_idx : int)
  ~(temp_k : float)
  ~(cfg : Njoy_pipeline.purr_config)
  (ur : Mf2_resonance.unresolved_range)
  : (Njoy_pipeline.prob_table array, E.t) result
  =
  let es =
    if Array.length ur.points > 0
    then
      Array.map
        (fun (p : Mf2_resonance.urr_energy_point) -> Units.to_float p.energy_ev)
        ur.points
    else [| Units.to_float ur.e_lo_ev; Units.to_float ur.e_hi_ev |]
  in
  let n = Array.length es in
  let out = Array.make n { Njoy_pipeline.energy_ev = Units.ev 0.0; bands = [||] } in
  let mutable err_opt : E.t option = None in
  let mutable i = 0 in
  while i < n && Option.is_none err_opt do
    match generate_table ~zai ~temp_idx ~e_idx:i ~temp_k ~energy_ev:es.(i) ~cfg ur with
    | Error e -> err_opt <- Some e
    | Ok tbl ->
      out.(i) <- tbl;
      i <- i + 1
  done;
  match err_opt with
  | Some e -> Error e
  | None -> Ok out
;;

let[@zero_alloc] bondarenko_shielded_u
  (tbl : Njoy_pipeline.prob_table)
  ~(sigma0_b : float#)
  : #(float# * float# * float# * float#)
  =
  let bands = tbl.bands in
  let mutable w_sum = #0.0 in
  let mutable tot_num = #0.0 in
  let mutable ela_num = #0.0 in
  let mutable fis_num = #0.0 in
  let mutable cap_num = #0.0 in
  for i = 0 to Array.length bands - 1 do
    let b = bands.(i) in
    let t = F.of_float (Units.to_float b.tot_b) in
    let w = F.div (F.of_float b.prob) (F.add t sigma0_b) in
    w_sum <- F.add w_sum w;
    tot_num <- F.add tot_num (F.mul w t);
    ela_num <- F.add ela_num (F.mul w (F.of_float (Units.to_float b.ela_b)));
    fis_num <- F.add fis_num (F.mul w (F.of_float (Units.to_float b.fis_b)));
    cap_num <- F.add cap_num (F.mul w (F.of_float (Units.to_float b.cap_b)))
  done;
  if F.to_float w_sum <= 0.0
  then #(#0.0, #0.0, #0.0, #0.0)
  else (
    let inv = F.div #1.0 w_sum in
    #(F.mul tot_num inv, F.mul ela_num inv, F.mul fis_num inv, F.mul cap_num inv))
;;

let bondarenko_shielded (tbl : Njoy_pipeline.prob_table) ~(sigma0_b : float) =
  let #(tot, ela, fis, cap) = bondarenko_shielded_u tbl ~sigma0_b:(F.of_float sigma0_b) in
  F.to_float tot, F.to_float ela, F.to_float fis, F.to_float cap
;;
