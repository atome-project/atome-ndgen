(* SPDX-License-Identifier: MIT *)

open Atome_units
module F = Stdlib_upstream_compatible.Float_u
module E = Atome_error.Groupr

(* - types section - *)

type temp_inputs =
  { temp_k : Units.kelvin Units.qty
  ; xs : Reconr.reconstructed_nuclide
  ; urr_tables : Njoy_pipeline.prob_table array
  }

type nuclide_inputs =
  { zai : Nuclide_id.t
  ; awr : float
  ; temps : temp_inputs array
  ; nubars : Mf1_nubar.nubar_section list
  ; mf4 : Mf4_angle.mf4_section list
  ; mf5 : Mf5_energy.mf5_section list
  ; mf6 : Mf6_correlated.mf6_section list
  }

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
    let mutable i_top = -1 in
    for i = 0 to n - 1 do
      if energies_ev.(i) <= fehi_ev then i_top <- i
    done;
    let e_hi_cut = fehi_ev /. alpha_clamped in
    let mutable i_hi_src = n - 1 in
    let mutable found_hi = false in
    for i = 0 to n - 1 do
      if (not found_hi) && energies_ev.(i) >= e_hi_cut
      then (
        i_hi_src <- i;
        found_hi <- true)
    done;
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

(* - CSR helper section - *)

let csr_of_dense_slice ~keep_diag ~g ~off (dense : float array) : Gendf.csr_scatter =
  let indptr = Array.make (g + 1) 0 in
  let mutable nnz = 0 in
  for dst = 0 to g - 1 do
    let row_off = off + (dst * g) in
    for src = 0 to g - 1 do
      if (keep_diag && dst = src) || abs_float dense.(row_off + src) > 0.0
      then nnz <- nnz + 1
    done
  done;
  let idx_arr = Array.make nnz 0 in
  let val_arr = Array.make nnz 0.0 in
  let mutable pos = 0 in
  for dst = 0 to g - 1 do
    indptr.(dst) <- pos;
    let row_off = off + (dst * g) in
    for src = 0 to g - 1 do
      let v = dense.(row_off + src) in
      if (keep_diag && dst = src) || abs_float v > 0.0
      then (
        idx_arr.(pos) <- src;
        val_arr.(pos) <- v;
        pos <- pos + 1)
    done
  done;
  indptr.(g) <- pos;
  { Gendf.n_rows = g; n_cols = g; indptr; indices = idx_arr; values = val_arr }
;;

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

let neutron_prod_opt (s : Mf6_correlated.mf6_section) : Mf6_correlated.product option =
  Array.find_opt
    (fun (p : Mf6_correlated.product) -> abs_float (p.zap -. 1.0) < 1e-6)
    s.products
;;

let eval_mf6_law2_pdf
  ~(lang : int)
  ~(entries : (float * float array) array)
  ~(e_ev : float)
  ~(mu : float)
  : float
  =
  let ne = Array.length entries in
  if ne = 0
  then 0.5
  else (
    let eval_entry (coeffs : float array) : float =
      let nc = Array.length coeffs in
      if lang = 0
      then (
        let mu_u = F.of_float mu in
        let mutable sum = 1.0 in
        for k = 0 to nc - 1 do
          let l = k + 1 in
          let pl = F.to_float (Mf4_angle.legendre_p_u l mu_u) in
          sum <- sum +. (float_of_int ((2 * l) + 1) *. coeffs.(k) *. pl)
        done;
        Float.max 0.0 (0.5 *. sum))
      else if (lang = 12 || lang = 14) && nc >= 4
      then (
        let np = nc / 2 in
        if mu <= coeffs.(0)
        then Float.max 0.0 coeffs.(1)
        else if mu >= coeffs.((np - 1) * 2)
        then Float.max 0.0 coeffs.(((np - 1) * 2) + 1)
        else (
          let mutable lo = 0 in
          let mutable hi = np - 1 in
          while hi - lo > 1 do
            let mid = (lo + hi) lsr 1 in
            if coeffs.(mid * 2) <= mu then lo <- mid else hi <- mid
          done;
          let m0 = coeffs.(lo * 2) in
          let m1 = coeffs.(hi * 2) in
          let p0 = coeffs.((lo * 2) + 1) in
          let p1 = coeffs.((hi * 2) + 1) in
          let t = if m1 > m0 then (mu -. m0) /. (m1 -. m0) else 0.0 in
          Float.max 0.0 (p0 +. (t *. (p1 -. p0)))))
      else 0.5
    in
    let e0, c0 = entries.(0) in
    if ne = 1 || e_ev <= e0
    then eval_entry c0
    else (
      let e_last, c_last = entries.(ne - 1) in
      if e_ev >= e_last
      then eval_entry c_last
      else (
        let mutable lo = 0 in
        let mutable hi = ne - 1 in
        while hi - lo > 1 do
          let mid = (lo + hi) lsr 1 in
          let em, _ = entries.(mid) in
          if em <= e_ev then lo <- mid else hi <- mid
        done;
        let el, cl = entries.(lo) in
        let eh, ch = entries.(hi) in
        let t = if eh > el then (e_ev -. el) /. (eh -. el) else 0.0 in
        let p0 = eval_entry cl in
        let p1 = eval_entry ch in
        Float.max 0.0 (((1.0 -. t) *. p0) +. (t *. p1)))))
;;

let transfer_csr_with_s1
  ?(allow_upscatter = false)
  ?(za = 0)
  ~(awr : float)
  ~(max_l : int)
  ~(bounds_ev : float array)
  ~(flux : float array)
  ~(sigma_el : Reconr.pointwise_xs)
  ~(mf4_el : Mf4_angle.mf4_section option)
  ?(mf6_sections : Mf6_correlated.mf6_section list = [])
  ?(sigma_other : Reconr.pointwise_xs option)
  ?(mf3 : Mf3_xs.mf3_section list = [])
  ?(iwt4 : Njoy_pipeline.iwt4_params = Njoy_pipeline.default_iwt4_params)
  ?(mf4 : Mf4_angle.mf4_section list = [])
  ?(mf5 : Mf5_energy.mf5_section list = [])
  ?(urr_tables : Njoy_pipeline.prob_table array = [||])
  ?(urr_el_inf : float array = [||])
  ?(urr_lssf = 0)
  ()
  : Gendf.csr_scatter array * float array * float array
  =
  let g = Array.length bounds_ev - 1 in
  let n_l = max 0 max_l + 1 in
  let g2 = g * g in
  let dense = Array.make (n_l * g2) 0.0 in
  let s1_el_inf = Array.make g 0.0 in
  let s1_nonel_inf = Array.make g 0.0 in
  let a = Float.max 1.0 awr in
  let ap1_sq = (a +. 1.0) *. (a +. 1.0) in
  let alpha =
    let r = (a -. 1.0) /. (a +. 1.0) in
    Float.max 1e-12 (r *. r)
  in
  let a2p1 = (a *. a) +. 1.0 in
  let inv_2a = 0.5 /. a in
  let n_urr = Array.length urr_tables in
  let eval_urr_el_add e =
    if urr_lssf = 0 && n_urr > 0 && Array.length urr_el_inf = n_urr
    then (
      let n = n_urr in
      let e_first = Units.to_float urr_tables.(0).energy_ev in
      let e_last = Units.to_float urr_tables.(n - 1).energy_ev in
      if e < e_first || e > e_last
      then 0.0
      else if n = 1
      then urr_el_inf.(0)
      else (
        let mutable lo = 0 in
        let mutable hi = n - 1 in
        while hi - lo > 1 do
          let mid = (lo + hi) lsr 1 in
          if Units.to_float urr_tables.(mid).energy_ev <= e then lo <- mid else hi <- mid
        done;
        let el = Units.to_float urr_tables.(lo).energy_ev in
        let eh = Units.to_float urr_tables.(hi).energy_ev in
        let t = if eh > el then (e -. el) /. (eh -. el) else 0.0 in
        ((1.0 -. t) *. urr_el_inf.(lo)) +. (t *. urr_el_inf.(hi))))
    else 0.0
  in
  let iw_eb = Units.to_float iwt4.eb_ev in
  let iw_inv_tb = 1.0 /. Units.to_float iwt4.tb_ev in
  let iw_ec = Units.to_float iwt4.ec_ev in
  let iw_inv_tc = 1.0 /. Units.to_float iwt4.tc_ev in
  let iw_c_th = 1.0 /. iw_eb /. (iw_eb *. exp (-.iw_eb *. iw_inv_tb)) in
  let iw_c_fis = 1.0 /. iw_ec /. (sqrt iw_ec *. exp (-.iw_ec *. iw_inv_tc)) in
  let iw_eb_u = F.of_float iw_eb in
  let iw_inv_tb_u = F.of_float iw_inv_tb in
  let iw_c_th_u = F.of_float iw_c_th in
  let iw_ec_u = F.of_float iw_ec in
  let iw_inv_tc_u = F.of_float iw_inv_tc in
  let iw_c_fis_u = F.of_float iw_c_fis in
  let eval_phi e =
    F.to_float
      (eval_iwt4_precomputed_u
         ~eb:iw_eb_u
         ~inv_tb:iw_inv_tb_u
         ~c_th:iw_c_th_u
         ~ec:iw_ec_u
         ~inv_tc:iw_inv_tc_u
         ~c_fis:iw_c_fis_u
         (F.of_float e))
  in
  let cont_mf6 =
    List.filter_map
      (fun (s : Mf6_correlated.mf6_section) ->
        if s.mt = 4
           || s.mt = 5
           || s.mt = 16
           || s.mt = 17
           || (s.mt >= 22 && s.mt <= 45 && s.mt <> 38)
           || (s.mt >= 51 && s.mt <= 91)
        then (
          match neutron_prod_opt s with
          | Some p ->
            (match p.data with
             | Mf6_correlated.Continuum_law1 { entries; _ } ->
               let own_mf3 =
                 List.find_opt (fun (m : Mf3_xs.mf3_section) -> m.mt = s.mt) mf3
               in
               let extra_es =
                 Array.map
                   (fun (en : Mf6_correlated.cont_energy_entry) -> en.e_in_ev)
                   entries
               in
               Some (s, own_mf3, extra_es)
             | Mf6_correlated.N_body_law6 _ | Mf6_correlated.Lab_table_law7 _ ->
               let own_mf3 =
                 List.find_opt (fun (m : Mf3_xs.mf3_section) -> m.mt = s.mt) mf3
               in
               Some (s, own_mf3, [||])
             | _ -> None)
          | None -> None)
        else None)
      mf6_sections
  in
  let mf6_discrete =
    List.filter_map
      (fun (s : Mf6_correlated.mf6_section) ->
        if s.mt >= 51 && s.mt <= 90
        then (
          match neutron_prod_opt s with
          | Some p ->
            (match p.data with
             | Mf6_correlated.Two_body_law2 _ | Mf6_correlated.Isotropic_two_body_law3 ->
               Some (s.mt, p.data)
             | _ -> None)
          | None -> None)
        else None)
      mf6_sections
  in
  let cont_mf6_mts =
    List.map (fun ((s6 : Mf6_correlated.mf6_section), _, _) -> s6.mt) cont_mf6
  in
  let has_cont_mf6 mt = List.mem mt cont_mf6_mts in
  let has_any_51_91_mf3 =
    List.exists (fun (m : Mf3_xs.mf3_section) -> m.mt >= 51 && m.mt <= 91) mf3
  in
  let discrete_inel =
    List.filter_map
      (fun (m : Mf3_xs.mf3_section) ->
        if m.mt >= 51 && m.mt <= 90 && (not (has_cont_mf6 m.mt)) && not (has_cont_mf6 4)
        then (
          let m4 = List.find_opt (fun (s : Mf4_angle.mf4_section) -> s.mt = m.mt) mf4 in
          let m6_ang = List.assoc_opt m.mt mf6_discrete in
          Some (m, Units.to_float m.qi_ev, m4, m6_ang))
        else None)
      mf3
  in
  let cont_mf5 =
    List.filter_map
      (fun (s5 : Mf5_energy.mf5_section) ->
        let take =
          (s5.mt = 91 || s5.mt = 16 || s5.mt = 17 || (s5.mt = 4 && not has_any_51_91_mf3))
          && (not (has_cont_mf6 s5.mt))
          && not (s5.mt = 91 && has_cont_mf6 4)
        in
        if not take
        then None
        else (
          match List.find_opt (fun (m : Mf3_xs.mf3_section) -> m.mt = s5.mt) mf3 with
          | None -> None
          | Some m ->
            let mult = if s5.mt = 16 then 2.0 else if s5.mt = 17 then 3.0 else 1.0 in
            let extra_es =
              Array.to_list s5.subsections
              |> List.filter_map (fun (sub : Mf5_energy.subsection) ->
                match sub.law with
                | Mf5_energy.Tabulated_lf1 tab2 -> Some tab2.Endf_tab.z
                | _ -> None)
              |> Array.concat
            in
            Some (s5, m, mult, extra_es)))
      mf5
  in
  let iter_cont_quad
    ~e_lo
    ~e_hi
    ~(mf3_opt : Mf3_xs.mf3_section option)
    ~(extra_es : float array)
    ~(f : float -> float -> unit)
    =
    let a_start, b_end =
      match mf3_opt with
      | Some sec ->
        let tx = sec.Mf3_xs.table.Endf_tab.x in
        let nt = Array.length tx in
        if nt >= 2 then Float.max e_lo tx.(0), Float.min e_hi tx.(nt - 1) else e_lo, e_hi
      | None -> e_lo, e_hi
    in
    if b_end > a_start
    then (
      let mutable bps = [] in
      (match mf3_opt with
       | Some sec ->
         let tx = sec.Mf3_xs.table.Endf_tab.x in
         for i = 0 to Array.length tx - 1 do
           let x = tx.(i) in
           if x > a_start && x < b_end then bps <- x :: bps
         done
       | None -> ());
      for i = 0 to Array.length extra_es - 1 do
        let x = extra_es.(i) in
        if x > a_start && x < b_end then bps <- x :: bps
      done;
      let sorted = List.sort Float.compare bps in
      let tol = 1e-12 *. Float.max 1.0 b_end in
      let uniq_rev, _ =
        List.fold_left
          (fun (acc, prev) x ->
            if x -. prev > tol && b_end -. x > tol then x :: acc, x else acc, prev)
          ([ a_start ], a_start)
          sorted
      in
      let pts = Array.of_list (List.rev (b_end :: uniq_rev)) in
      let n_p = Array.length pts - 1 in
      let eval_gl2 u0 u1 =
        let du = u1 -. u0 in
        if du > 0.0
        then (
          let w = 0.5 *. du in
          f (u0 +. (gl2_a *. du)) w;
          f (u0 +. (gl2_b *. du)) w)
      in
      if n_p = 1
      then (
        let u0 = pts.(0) in
        let u1 = pts.(1) in
        let du = u1 -. u0 in
        let mid = 0.5 *. (u0 +. u1) in
        let half = 0.5 *. du in
        for ie = 0 to 7 do
          f (mid +. (half *. Iarray.get gl8_x ie)) (half *. Iarray.get gl8_w ie)
        done)
      else if n_p <= 4
      then
        for p = 0 to n_p - 1 do
          let u0 = pts.(p) in
          let u1 = pts.(p + 1) in
          let du = u1 -. u0 in
          if du > 0.0
          then (
            let mid = 0.5 *. (u0 +. u1) in
            let half = 0.5 *. du in
            for ie = 0 to 3 do
              f (mid +. (half *. Iarray.get gl4_x ie)) (half *. Iarray.get gl4_w ie)
            done)
        done
      else if n_p <= 24
      then
        for p = 0 to n_p - 1 do
          eval_gl2 pts.(p) pts.(p + 1)
        done
      else (
        let max_p = 24 in
        for p = 0 to max_p - 1 do
          let i0 = p * n_p / max_p in
          let i1 = (p + 1) * n_p / max_p in
          if i1 > i0 then eval_gl2 pts.(i0) pts.(i1)
        done))
  in
  (* Precompute energy-independent elastic kinematics and Legendre moments for all 8
     Gauss-Legendre CM cosine nodes once per nuclide. *)
  let n_mu = Iarray.length gl8_x in
  let kin_num = Array.make n_mu 0.0 in
  let pl_tbl = Array.make (n_mu * n_l) 0.0 in
  for im = 0 to n_mu - 1 do
    let mu_cm = Iarray.get gl8_x im in
    kin_num.(im) <- (a *. a) +. 1.0 +. (2.0 *. a *. mu_cm);
    let mu_lab =
      let den = sqrt (Float.max 1e-30 (1.0 +. (a *. a) +. (2.0 *. a *. mu_cm))) in
      (1.0 +. (a *. mu_cm)) /. den
    in
    let mu_lab_u = F.of_float mu_lab in
    let base = im * n_l in
    for l = 0 to n_l - 1 do
      pl_tbl.(base + l) <- F.to_float (Mf4_angle.legendre_p_u l mu_lab_u)
    done
  done;
  let el_es = sigma_el.energies_ev in
  let el_ss = sigma_el.sigma_b in
  let n_el = Array.length el_es in
  let num_dense = Array.make (n_l * g) 0.0 in
  let add_elastic_pt ~src ~e_lo ~e ~w_e ~phi_e ~sig_e_raw ~denom_ref =
    denom_ref.(0) <- denom_ref.(0) +. (w_e *. phi_e);
    let sig_e = sig_e_raw +. eval_urr_el_add e in
    if sig_e > 0.0
    then (
      let base_w = w_e *. phi_e *. sig_e in
      if alpha *. e >= e_lo
      then
        for im = 0 to n_mu - 1 do
          let mu_cm = Iarray.get gl8_x im in
          let w_mu = Iarray.get gl8_w im in
          let p_mu =
            match mf4_el with
            | None -> 0.5
            | Some s -> Mf4_angle.eval_pdf s ~e_ev:e ~mu:mu_cm
          in
          let contrib = base_w *. w_mu *. p_mu in
          let pl_off = im * n_l in
          for l = 0 to n_l - 1 do
            let idx = (l * g) + src in
            num_dense.(idx) <- num_dense.(idx) +. (contrib *. pl_tbl.(pl_off + l))
          done
        done
      else (
        let d_max =
          let di = find_group_idx bounds_ev (alpha *. e) in
          if di >= 0 then di else g - 1
        in
        let inv_e = 1.0 /. e in
        for dst = src to d_max do
          let e_dst_hi = bounds_ev.(dst) in
          let e_dst_lo = bounds_ev.(dst + 1) in
          let mu_lo =
            if dst = g - 1
            then -1.0
            else Float.max (-1.0) (((ap1_sq *. (e_dst_lo *. inv_e)) -. a2p1) *. inv_2a)
          in
          let mu_hi =
            Float.min 1.0 (((ap1_sq *. (e_dst_hi *. inv_e)) -. a2p1) *. inv_2a)
          in
          if mu_hi > mu_lo
          then (
            let half_dm = 0.5 *. (mu_hi -. mu_lo) in
            let mid_m = 0.5 *. (mu_hi +. mu_lo) in
            let d_clamped = clamp_dst ~allow_upscatter ~src dst in
            for im = 0 to 3 do
              let mu_cm = mid_m +. (half_dm *. Iarray.get gl4_x im) in
              let w_mu = half_dm *. Iarray.get gl4_w im in
              let p_mu =
                match mf4_el with
                | None -> 0.5
                | Some s -> Mf4_angle.eval_pdf s ~e_ev:e ~mu:mu_cm
              in
              let contrib = base_w *. w_mu *. p_mu in
              let kin = a2p1 +. (2.0 *. a *. mu_cm) in
              let mu_lab = (1.0 +. (a *. mu_cm)) /. sqrt (Float.max 1e-30 kin) in
              let mu_lab_u = F.of_float mu_lab in
              for l = 0 to n_l - 1 do
                let pl = F.to_float (Mf4_angle.legendre_p_u l mu_lab_u) in
                let idx = (l * g) + d_clamped in
                num_dense.(idx) <- num_dense.(idx) +. (contrib *. pl)
              done
            done)
        done))
  in
  let integrate_el_sub ~src ~e_lo ~e_down ~a_e ~b_e ~sig_at ~denom_ref =
    if b_e > a_e
    then (
      let n_log =
        if a_e > 0.0 && b_e -. a_e > 0.1 *. a_e
        then min 8 (max 1 (int_of_float (ceil (log (b_e /. a_e) /. 0.1))))
        else 1
      in
      let n_sub =
        if a_e < e_down && e_down > e_lo && b_e -. a_e > 0.25 *. (e_down -. e_lo)
        then max 4 n_log
        else n_log
      in
      if n_sub = 1
      then (
        let du = b_e -. a_e in
        let w = 0.5 *. du in
        let e1 = a_e +. (gl2_a *. du) in
        let e2 = a_e +. (gl2_b *. du) in
        add_elastic_pt
          ~src
          ~e_lo
          ~e:e1
          ~w_e:w
          ~phi_e:(eval_phi e1)
          ~sig_e_raw:(sig_at e1)
          ~denom_ref;
        add_elastic_pt
          ~src
          ~e_lo
          ~e:e2
          ~w_e:w
          ~phi_e:(eval_phi e2)
          ~sig_e_raw:(sig_at e2)
          ~denom_ref)
      else (
        let ratio = (b_e /. a_e) ** (1.0 /. float_of_int n_sub) in
        let mutable u0 = a_e in
        for s = 0 to n_sub - 1 do
          let u1 = if s = n_sub - 1 then b_e else u0 *. ratio in
          let du = u1 -. u0 in
          if du > 0.0
          then (
            let w = 0.5 *. du in
            let e1 = u0 +. (gl2_a *. du) in
            let e2 = u0 +. (gl2_b *. du) in
            add_elastic_pt
              ~src
              ~e_lo
              ~e:e1
              ~w_e:w
              ~phi_e:(eval_phi e1)
              ~sig_e_raw:(sig_at e1)
              ~denom_ref;
            add_elastic_pt
              ~src
              ~e_lo
              ~e:e2
              ~w_e:w
              ~phi_e:(eval_phi e2)
              ~sig_e_raw:(sig_at e2)
              ~denom_ref);
          u0 <- u1
        done))
  in
  let integrate_el_seg ~src ~e_lo ~e_down ~a_e ~b_e ~sig_at ~denom_ref =
    if a_e < e_down && e_down < b_e
    then (
      integrate_el_sub ~src ~e_lo ~e_down ~a_e ~b_e:e_down ~sig_at ~denom_ref;
      integrate_el_sub ~src ~e_lo ~e_down ~a_e:e_down ~b_e ~sig_at ~denom_ref)
    else integrate_el_sub ~src ~e_lo ~e_down ~a_e ~b_e ~sig_at ~denom_ref
  in
  let denom_ref = [| 0.0 |] in
  for src = 0 to g - 1 do
    let e_hi = bounds_ev.(src) in
    let e_lo = bounds_ev.(src + 1) in
    let e_down = Float.min e_hi (e_lo /. alpha) in
    let fl = flux.(src) in
    if e_hi > e_lo && fl > 0.0
    then (
      denom_ref.(0) <- 0.0;
      Array.fill num_dense 0 (n_l * g) 0.0;
      (* 1. Pointwise-integrated elastic (MT=2) transfer *)
      if n_el = 0
      then ()
      else if n_el = 1
      then
        integrate_el_seg
          ~src
          ~e_lo
          ~e_down
          ~a_e:e_lo
          ~b_e:e_hi
          ~sig_at:(fun _ -> el_ss.(0))
          ~denom_ref
      else (
        if e_lo < el_es.(0)
        then (
          let b_e = Float.min e_hi el_es.(0) in
          integrate_el_seg
            ~src
            ~e_lo
            ~e_down
            ~a_e:e_lo
            ~b_e
            ~sig_at:(fun _ -> el_ss.(0))
            ~denom_ref);
        let k_start = max 0 (find_first_gt el_es n_el e_lo - 1) in
        let mutable k = k_start in
        while k < n_el - 1 && el_es.(k) < e_hi do
          let ek0 = el_es.(k) in
          let ek1 = el_es.(k + 1) in
          let a_e = Float.max e_lo ek0 in
          let b_e = Float.min e_hi ek1 in
          if b_e > a_e && ek1 > ek0
          then (
            let s0 = el_ss.(k) in
            let slope = (el_ss.(k + 1) -. s0) /. (ek1 -. ek0) in
            integrate_el_seg
              ~src
              ~e_lo
              ~e_down
              ~a_e
              ~b_e
              ~sig_at:(fun e -> s0 +. (slope *. (e -. ek0)))
              ~denom_ref);
          k <- k + 1
        done;
        if e_hi > el_es.(n_el - 1)
        then (
          let a_e = Float.max e_lo el_es.(n_el - 1) in
          integrate_el_seg
            ~src
            ~e_lo
            ~e_down
            ~a_e
            ~b_e:e_hi
            ~sig_at:(fun _ -> el_ss.(n_el - 1))
            ~denom_ref));
      let mutable s1_el_num = 0.0 in
      if n_l >= 2
      then
        for dst = 0 to g - 1 do
          s1_el_num <- s1_el_num +. num_dense.(g + dst)
        done;
      (* 2. Non-elastic transfer (MF=6 continuum, MF=3/4/6 discrete inelastic, MF=5
         continuum) *)
      List.iter
        (fun ((s6 : Mf6_correlated.mf6_section), own_mf3, extra_es) ->
          let eval_sig e =
            match own_mf3 with
            | Some sec -> eval_mf3_fast sec e
            | None ->
              (match sigma_other with
               | Some sig_oth_tbl when mf3 = [] -> Reconr.eval_linear sig_oth_tbl e
               | _ -> 0.0)
          in
          let active =
            match own_mf3 with
            | Some _ -> true
            | None -> Option.is_some sigma_other && mf3 = []
          in
          if active
          then
            iter_cont_quad ~e_lo ~e_hi ~mf3_opt:own_mf3 ~extra_es ~f:(fun e w_e ->
              let sig_mt = eval_sig e in
              if sig_mt > 0.0
              then (
                let w_phi = w_e *. eval_phi e in
                let tm =
                  Mf6_correlated.transfer_moments ~za ~awr s6 ~e_in_ev:e ~bounds_ev ~max_l
                in
                let n_tm_l = min n_l (Array.length tm) in
                for l = 0 to n_tm_l - 1 do
                  let n_dst = min g (Array.length tm.(l)) in
                  let l_off = l * g in
                  for dst = 0 to n_dst - 1 do
                    let d_clamped = clamp_dst ~allow_upscatter ~src dst in
                    let idx = l_off + d_clamped in
                    num_dense.(idx) <- num_dense.(idx) +. (w_phi *. sig_mt *. tm.(l).(dst))
                  done
                done)))
        cont_mf6;
      List.iter
        (fun (s5, m3, mult, extra_es) ->
          iter_cont_quad ~e_lo ~e_hi ~mf3_opt:(Some m3) ~extra_es ~f:(fun e w_e ->
            let sig_mt = eval_mf3_fast m3 e in
            if sig_mt > 0.0
            then (
              let sp = Mf5_energy.group_spectrum s5 ~e_in_ev:e bounds_ev in
              let scale = w_e *. eval_phi e *. sig_mt *. mult in
              for dst = 0 to min g (Array.length sp) - 1 do
                let d_clamped = clamp_dst ~allow_upscatter ~src dst in
                num_dense.(d_clamped) <- num_dense.(d_clamped) +. (scale *. sp.(dst))
              done)))
        cont_mf5;
      if discrete_inel <> []
      then (
        let add_discrete_inel_pt ~m4_opt ~m6_ang_opt ~qi ~e ~w_e ~sig_mt =
          if sig_mt > 0.0
          then (
            let gam2 = 1.0 +. ((a +. 1.0) *. qi /. (a *. e)) in
            if gam2 > 0.0
            then (
              let w_phi = w_e *. eval_phi e *. sig_mt in
              let gam = sqrt gam2 in
              let ag = a *. gam in
              let ag2 = ag *. ag in
              let k_base = 1.0 +. ag2 in
              let inv_2ag = if ag > 0.0 then 0.5 /. ag else 0.0 in
              let e_min_out = e *. (1.0 -. ag) *. (1.0 -. ag) /. ap1_sq in
              let e_max_out = e *. (1.0 +. ag) *. (1.0 +. ag) /. ap1_sq in
              let d_min =
                let di = find_group_idx bounds_ev e_max_out in
                if di >= 0 then di else if e_max_out > bounds_ev.(0) then 0 else g - 1
              in
              let d_max =
                let di = find_group_idx bounds_ev e_min_out in
                if di >= 0 then di else g - 1
              in
              let law2_norm =
                match m6_ang_opt with
                | Some (Mf6_correlated.Two_body_law2 { lang; entries }) ->
                  let mutable p_sum = 0.0 in
                  for im = 0 to n_mu - 1 do
                    let mu_cm = Iarray.get gl8_x im in
                    let w_mu = Iarray.get gl8_w im in
                    p_sum
                    <- p_sum
                       +. (w_mu *. eval_mf6_law2_pdf ~lang ~entries ~e_ev:e ~mu:mu_cm)
                  done;
                  if p_sum > 0.0 then 1.0 /. p_sum else 0.0
                | _ -> 1.0
              in
              let eval_p_mu mu_cm =
                match m6_ang_opt with
                | Some (Mf6_correlated.Two_body_law2 { lang; entries }) ->
                  if law2_norm > 0.0
                  then law2_norm *. eval_mf6_law2_pdf ~lang ~entries ~e_ev:e ~mu:mu_cm
                  else 0.5
                | Some Mf6_correlated.Isotropic_two_body_law3 -> 0.5
                | _ ->
                  (match m4_opt with
                   | None -> 0.5
                   | Some s -> Mf4_angle.eval_pdf s ~e_ev:e ~mu:mu_cm)
              in
              for dst = d_min to d_max do
                let mu_lo, mu_hi =
                  if ag <= 0.0
                  then -1.0, 1.0
                  else (
                    let e_dst_hi = bounds_ev.(dst) in
                    let e_dst_lo = bounds_ev.(dst + 1) in
                    let lo =
                      if dst = g - 1
                      then -1.0
                      else
                        Float.max
                          (-1.0)
                          (((ap1_sq *. (e_dst_lo /. e)) -. k_base) *. inv_2ag)
                    in
                    let hi =
                      if dst = 0
                      then 1.0
                      else
                        Float.min 1.0 (((ap1_sq *. (e_dst_hi /. e)) -. k_base) *. inv_2ag)
                    in
                    lo, hi)
                in
                if mu_hi > mu_lo
                then (
                  let half_dm = 0.5 *. (mu_hi -. mu_lo) in
                  let mid_m = 0.5 *. (mu_hi +. mu_lo) in
                  let d_clamped = clamp_dst ~allow_upscatter ~src dst in
                  for im = 0 to 3 do
                    let mu_cm = mid_m +. (half_dm *. Iarray.get gl4_x im) in
                    let w_mu = half_dm *. Iarray.get gl4_w im in
                    let p_mu = eval_p_mu mu_cm in
                    let kin = k_base +. (2.0 *. ag *. mu_cm) in
                    let contrib = w_phi *. w_mu *. p_mu in
                    let mu_lab = (1.0 +. (ag *. mu_cm)) /. sqrt (Float.max 1e-30 kin) in
                    let mu_lab_u = F.of_float mu_lab in
                    for l = 0 to n_l - 1 do
                      let pl = F.to_float (Mf4_angle.legendre_p_u l mu_lab_u) in
                      let idx = (l * g) + d_clamped in
                      num_dense.(idx) <- num_dense.(idx) +. (contrib *. pl)
                    done
                  done)
              done))
        in
        List.iter
          (fun (m3, qi, m4_opt, m6_ang_opt) ->
            let tx = m3.Mf3_xs.table.Endf_tab.x in
            let nt = Array.length tx in
            let e_th = if qi < 0.0 then -.qi *. (a +. 1.0) /. a else 0.0 in
            let a_lvl = Float.max e_lo e_th in
            if nt >= 2
            then (
              let a_start = Float.max a_lvl tx.(0) in
              let b_end = Float.min e_hi tx.(nt - 1) in
              if b_end > a_start
              then (
                let k_start = max 0 (find_first_gt tx nt a_start - 1) in
                let mutable k = k_start in
                while k < nt - 1 && tx.(k) < b_end do
                  let seg_a = Float.max a_start tx.(k) in
                  let seg_b = Float.min b_end tx.(k + 1) in
                  if seg_b > seg_a
                  then (
                    let n_sub =
                      if seg_a > 0.0 && seg_b -. seg_a > 0.03 *. seg_a
                      then
                        min
                          16
                          (max 1 (int_of_float (ceil (log (seg_b /. seg_a) /. 0.03))))
                      else 1
                    in
                    let eval_sub u0 u1 =
                      let du = u1 -. u0 in
                      if du > 0.0
                      then (
                        let w_e = 0.5 *. du in
                        let e1 = u0 +. (gl2_a *. du) in
                        let e2 = u0 +. (gl2_b *. du) in
                        add_discrete_inel_pt
                          ~m4_opt
                          ~m6_ang_opt
                          ~qi
                          ~e:e1
                          ~w_e
                          ~sig_mt:(eval_mf3_fast m3 e1);
                        add_discrete_inel_pt
                          ~m4_opt
                          ~m6_ang_opt
                          ~qi
                          ~e:e2
                          ~w_e
                          ~sig_mt:(eval_mf3_fast m3 e2))
                    in
                    if n_sub = 1
                    then eval_sub seg_a seg_b
                    else (
                      let ratio = (seg_b /. seg_a) ** (1.0 /. float_of_int n_sub) in
                      let mutable u0 = seg_a in
                      for s = 0 to n_sub - 1 do
                        let u1 = if s = n_sub - 1 then seg_b else u0 *. ratio in
                        eval_sub u0 u1;
                        u0 <- u1
                      done));
                  k <- k + 1
                done))
            else if nt = 1 && e_hi > a_lvl
            then (
              let du = e_hi -. a_lvl in
              let w_e = 0.5 *. du in
              let e1 = a_lvl +. (gl2_a *. du) in
              let e2 = a_lvl +. (gl2_b *. du) in
              add_discrete_inel_pt
                ~m4_opt
                ~m6_ang_opt
                ~qi
                ~e:e1
                ~w_e
                ~sig_mt:(eval_mf3_fast m3 e1);
              add_discrete_inel_pt
                ~m4_opt
                ~m6_ang_opt
                ~qi
                ~e:e2
                ~w_e
                ~sig_mt:(eval_mf3_fast m3 e2)))
          discrete_inel);
      let denom_wf = denom_ref.(0) in
      if denom_wf > 0.0
      then (
        if n_l >= 2
        then (
          let mutable s1_tot_num = 0.0 in
          for dst = 0 to g - 1 do
            s1_tot_num <- s1_tot_num +. num_dense.(g + dst)
          done;
          s1_el_inf.(src) <- s1_el_num /. denom_wf;
          s1_nonel_inf.(src) <- (s1_tot_num -. s1_el_num) /. denom_wf);
        for l = 0 to n_l - 1 do
          let nd_off = l * g in
          let d_off = l * g2 in
          for dst = 0 to g - 1 do
            dense.(d_off + (dst * g) + src) <- num_dense.(nd_off + dst) /. denom_wf
          done
        done))
  done;
  if not allow_upscatter
  then
    for l = 0 to n_l - 1 do
      let d_off = l * g2 in
      for src = 0 to g - 1 do
        for dst = 0 to src - 1 do
          let up_idx = d_off + (dst * g) + src in
          let v = dense.(up_idx) in
          if v <> 0.0
          then (
            let diag_idx = d_off + (src * g) + src in
            dense.(diag_idx) <- dense.(diag_idx) +. v;
            dense.(up_idx) <- 0.0)
        done
      done
    done;
  let csr =
    Array.init n_l (fun l -> csr_of_dense_slice ~keep_diag:(l = 0) ~g ~off:(l * g2) dense)
  in
  csr, s1_el_inf, s1_nonel_inf
;;

let elastic_transfer_csr
  ~(awr : float)
  ~(max_l : int)
  ~(bounds_ev : float array)
  ~(flux : float array)
  ~(sigma_el : Reconr.pointwise_xs)
  ~(mf4_el : Mf4_angle.mf4_section option)
  ?(mf6_sections : Mf6_correlated.mf6_section list = [])
  ?(sigma_other : Reconr.pointwise_xs option)
  ?(mf3 : Mf3_xs.mf3_section list = [])
  ?(iwt4 : Njoy_pipeline.iwt4_params = Njoy_pipeline.default_iwt4_params)
  ?(mf4 : Mf4_angle.mf4_section list = [])
  ?(mf5 : Mf5_energy.mf5_section list = [])
  ()
  : Gendf.csr_scatter array
  =
  let csr, _, _ =
    transfer_csr_with_s1
      ~allow_upscatter:false
      ~awr
      ~max_l
      ~bounds_ev
      ~flux
      ~sigma_el
      ~mf4_el
      ~mf6_sections
      ?sigma_other
      ~mf3
      ~iwt4
      ~mf4
      ~mf5
      ()
  in
  csr
;;

(* - collapse section - *)

let validate_bounds bounds =
  let n = Array.length bounds in
  if n < 2
  then false
  else (
    let rec loop i =
      if i >= n
      then true
      else if (not (Float.is_finite bounds.(i)))
              || bounds.(i) <= 0.0
              || (i > 0 && not (bounds.(i) < bounds.(i - 1)))
      then false
      else loop (i + 1)
    in
    loop 0)
;;

let[@inline] [@zero_alloc] find_prob_table_bracket
  (tables : Njoy_pipeline.prob_table array)
  (e : float)
  : #(int * int * float#)
  =
  let n = Array.length tables in
  if n = 0
  then #(-1, -1, #0.0)
  else (
    let e_first = Units.to_float tables.(0).energy_ev in
    let e_last = Units.to_float tables.(n - 1).energy_ev in
    if e < e_first || e > e_last
    then #(-1, -1, #0.0)
    else if n = 1
    then #(0, 0, #0.0)
    else (
      let mutable lo = 0 in
      let mutable hi = n - 1 in
      while hi - lo > 1 do
        let mid = (lo + hi) lsr 1 in
        if Units.to_float tables.(mid).energy_ev <= e then lo <- mid else hi <- mid
      done;
      let el = Units.to_float tables.(lo).energy_ev in
      let eh = Units.to_float tables.(hi).energy_ev in
      let t = if eh > el then (e -. el) /. (eh -. el) else 0.0 in
      #(lo, hi, F.of_float t)))
;;

let eval_urr_shielded
  ~(urr_tables : Njoy_pipeline.prob_table array)
  ~(urr_tot_inf : float array)
  ~(urr_el_inf : float array)
  ~(urr_fs_inf : float array)
  ~(urr_cp_inf : float array)
  ~(lssf : int)
  ~(s0 : float)
  ~(s0_u : float#)
  ~(e : float)
  ~(el_mf3 : float)
  ~(cp_mf3 : float)
  ~(fs_mf3 : float)
  ~(ot_mf3 : float)
  : #(float# * float# * float# * float# * float# * float# * float# * bool)
  =
  let #(lo, hi, t_u) = find_prob_table_bracket urr_tables e in
  if lo < 0
  then (
    let st = F.of_float (el_mf3 +. cp_mf3 +. fs_mf3 +. ot_mf3) in
    let sel = F.of_float el_mf3 in
    #(st, sel, F.of_float cp_mf3, F.of_float fs_mf3, F.of_float ot_mf3, st, sel, false))
  else if lssf = 1 && s0 >= 1e9
  then (
    let st = F.of_float (el_mf3 +. cp_mf3 +. fs_mf3 +. ot_mf3) in
    let sel = F.of_float el_mf3 in
    #(st, sel, F.of_float cp_mf3, F.of_float fs_mf3, F.of_float ot_mf3, st, sel, true))
  else (
    let t = F.to_float t_u in
    let om = 1.0 -. t in
    let #(t0_u, el0_u, fs0_u, cp0_u) =
      Purr.bondarenko_shielded_u urr_tables.(lo) ~sigma0_b:s0_u
    in
    let tot_u, el_u, fs_u, cp_u, tot_i, el_i, fs_i, cp_i =
      if lo = hi
      then
        ( F.to_float t0_u
        , F.to_float el0_u
        , F.to_float fs0_u
        , F.to_float cp0_u
        , urr_tot_inf.(lo)
        , urr_el_inf.(lo)
        , urr_fs_inf.(lo)
        , urr_cp_inf.(lo) )
      else (
        let #(t1_u, el1_u, fs1_u, cp1_u) =
          Purr.bondarenko_shielded_u urr_tables.(hi) ~sigma0_b:s0_u
        in
        ( (om *. F.to_float t0_u) +. (t *. F.to_float t1_u)
        , (om *. F.to_float el0_u) +. (t *. F.to_float el1_u)
        , (om *. F.to_float fs0_u) +. (t *. F.to_float fs1_u)
        , (om *. F.to_float cp0_u) +. (t *. F.to_float cp1_u)
        , (om *. urr_tot_inf.(lo)) +. (t *. urr_tot_inf.(hi))
        , (om *. urr_el_inf.(lo)) +. (t *. urr_el_inf.(hi))
        , (om *. urr_fs_inf.(lo)) +. (t *. urr_fs_inf.(hi))
        , (om *. urr_cp_inf.(lo)) +. (t *. urr_cp_inf.(hi)) ))
    in
    let tot_p1_u, el_p1_u =
      if s0 >= 1e9
      then tot_u, el_u
      else (
        let #(tp0, ep0) = Purr.bondarenko_shielded_p1_u urr_tables.(lo) ~sigma0_b:s0_u in
        if lo = hi
        then F.to_float tp0, F.to_float ep0
        else (
          let #(tp1, ep1) =
            Purr.bondarenko_shielded_p1_u urr_tables.(hi) ~sigma0_b:s0_u
          in
          ( (om *. F.to_float tp0) +. (t *. F.to_float tp1)
          , (om *. F.to_float ep0) +. (t *. F.to_float ep1) )))
    in
    if lssf = 1
    then (
      let ratio u_v inf_v =
        if inf_v > 0.0 then Float.max 1e-6 (Float.min 1.0 (u_v /. inf_v)) else 1.0
      in
      let sel = el_mf3 *. ratio el_u el_i in
      let scp = cp_mf3 *. ratio cp_u cp_i in
      let sfs = fs_mf3 *. ratio fs_u fs_i in
      let sel_p1 = el_mf3 *. ratio el_p1_u el_i in
      let st_p1 = ((el_mf3 +. cp_mf3 +. fs_mf3) *. ratio tot_p1_u tot_i) +. ot_mf3 in
      #( F.of_float (sel +. scp +. sfs +. ot_mf3)
       , F.of_float sel
       , F.of_float scp
       , F.of_float sfs
       , F.of_float ot_mf3
       , F.of_float st_p1
       , F.of_float sel_p1
       , true ))
    else (
      let sel = el_u +. el_mf3 in
      let scp = cp_u +. cp_mf3 in
      let sfs = fs_u +. fs_mf3 in
      let sel_p1 = el_p1_u +. el_mf3 in
      let st_p1 = tot_p1_u +. el_mf3 +. cp_mf3 +. fs_mf3 +. ot_mf3 in
      #( F.of_float (sel +. scp +. sfs +. ot_mf3)
       , F.of_float sel
       , F.of_float scp
       , F.of_float sfs
       , F.of_float ot_mf3
       , F.of_float st_p1
       , F.of_float sel_p1
       , true )))
;;

let eval_nubar_clamped (nb : Mf1_nubar.nubar_section) e =
  match nb.data with
  | Mf1_nubar.Tabulated tab ->
    let n = Array.length tab.Endf_tab.x in
    if n = 0
    then 0.0
    else if e <= tab.x.(0)
    then Float.max 0.0 tab.y.(0)
    else if e >= tab.x.(n - 1)
    then Float.max 0.0 tab.y.(n - 1)
    else (
      match Mf1_nubar.eval_nubar nb e with
      | Ok v -> Float.max 0.0 v
      | Error _ -> 0.0)
  | Mf1_nubar.Polynomial _ ->
    (match Mf1_nubar.eval_nubar nb e with
     | Ok v -> Float.max 0.0 v
     | Error _ -> 0.0)
;;

let collapse_temp_block_inner
  ?(allow_upscatter = false)
  ?(thermal_csr : Gendf.csr_scatter array option)
  ?(mf3 : Mf3_xs.mf3_section list = [])
  ?(urr_lssf = 0)
  ~(p1_ref : (float array * float array * float array) option)
  ~(cfg : Njoy_pipeline.groupr_config)
  (ni : nuclide_inputs)
  (ti : temp_inputs)
  ~(is_lowest_temp : bool)
  : ( Gendf.gendf_temp_block * (float array * float array * float array) option
      , E.t )
      result
  =
  let bounds_f = Units.float_array_of_ev cfg.energy_bounds_ev in
  let g = Array.length bounds_f - 1 in
  if not (validate_bounds bounds_f)
  then Error E.Invalid_group_bounds
  else if cfg.legendre_order_max < 0
  then Error (E.Invalid_legendre_order cfg.legendre_order_max)
  else if Array.length cfg.sigma0_b = 0
  then Error (E.Invalid_weight_params "sigma0_b must be non-empty")
  else (
    let n_s0 = Array.length cfg.sigma0_b in
    let iz_inf = Gendf.index_of_max_sigma0 cfg.sigma0_b in
    let iwt4 =
      match cfg.weight_mode with
      | Njoy_pipeline.Iwt4_analytic p -> p
      | Njoy_pipeline.Iwt_neg4_slowing_down { iwt4; _ } -> iwt4
    in
    let iw_eb = Units.to_float iwt4.eb_ev in
    let iw_inv_tb = 1.0 /. Units.to_float iwt4.tb_ev in
    let iw_ec = Units.to_float iwt4.ec_ev in
    let iw_inv_tc = 1.0 /. Units.to_float iwt4.tc_ev in
    let iw_c_th = 1.0 /. iw_eb /. (iw_eb *. exp (-.iw_eb *. iw_inv_tb)) in
    let iw_c_fis = 1.0 /. iw_ec /. (sqrt iw_ec *. exp (-.iw_ec *. iw_inv_tc)) in
    let iw_eb_u = F.of_float iw_eb in
    let iw_inv_tb_u = F.of_float iw_inv_tb in
    let iw_c_th_u = F.of_float iw_c_th in
    let iw_ec_u = F.of_float iw_ec in
    let iw_inv_tc_u = F.of_float iw_inv_tc in
    let iw_c_fis_u = F.of_float iw_c_fis in
    let rx_by_mt = Hashtbl.create 8 in
    let rx_p1_by_mt = Hashtbl.create 8 in
    let flux_by_mt = Hashtbl.create 8 in
    let mk_arr () = Array.make (n_s0 * g) 0.0 in
    let tot_a = mk_arr () in
    let tot_p1_a = mk_arr () in
    let el_a = mk_arr () in
    let el_p1_a = mk_arr () in
    let cap_a = mk_arr () in
    let fis_a = mk_arr () in
    let oth_a = mk_arr () in
    let n2n_a = mk_arr () in
    let n3n_a = mk_arr () in
    let np_a = mk_arr () in
    let na_a = mk_arr () in
    let extra_abs_a = mk_arr () in
    let inel_a = mk_arr () in
    let s1_el_p1_a = mk_arr () in
    let flx_a = mk_arr () in
    let inv_v_a = mk_arr () in
    let mf4_el = List.find_opt (fun (s : Mf4_angle.mf4_section) -> s.mt = 2) ni.mf4 in
    let eval_mu1_lab_el : float -> float =
      let a = Float.max 1.0 ni.awr in
      let n_mu = Iarray.length gl8_x in
      let mu_lab_tbl =
        Array.init n_mu (fun im ->
          let mu_cm = Iarray.get gl8_x im in
          let den = sqrt (Float.max 1e-30 (1.0 +. (a *. a) +. (2.0 *. a *. mu_cm))) in
          (1.0 +. (a *. mu_cm)) /. den)
      in
      let mutable mu1_iso = 0.0 in
      for im = 0 to n_mu - 1 do
        mu1_iso <- mu1_iso +. (0.5 *. Iarray.get gl8_w im *. mu_lab_tbl.(im))
      done;
      let mu1_iso = mu1_iso in
      let mu1_at_e s e =
        let mutable acc = 0.0 in
        for im = 0 to n_mu - 1 do
          let mu_cm = Iarray.get gl8_x im in
          let w_mu = Iarray.get gl8_w im in
          acc <- acc +. (w_mu *. Mf4_angle.eval_pdf s ~e_ev:e ~mu:mu_cm *. mu_lab_tbl.(im))
        done;
        acc
      in
      match mf4_el with
      | None -> fun _ -> mu1_iso
      | Some s ->
        let es =
          match s.data with
          | Mf4_angle.Isotropic -> [||]
          | Mf4_angle.Legendre legs ->
            Array.map (fun (l : Mf4_angle.legendre_energy) -> l.energy_ev) legs
          | Mf4_angle.Tabulated tab2 -> tab2.Endf_tab.z
          | Mf4_angle.Mixed (legs, tab2) ->
            let n_l = Array.length legs in
            if n_l = 0
            then tab2.Endf_tab.z
            else (
              let e_split = legs.(n_l - 1).energy_ev in
              let z = tab2.Endf_tab.z in
              let n_z = Array.length z in
              let mutable n_hi = 0 in
              for i = 0 to n_z - 1 do
                if z.(i) > e_split then n_hi <- n_hi + 1
              done;
              let merged = Array.make (n_l + n_hi) 0.0 in
              for i = 0 to n_l - 1 do
                merged.(i) <- legs.(i).energy_ev
              done;
              let mutable pos = n_l in
              for i = 0 to n_z - 1 do
                if z.(i) > e_split
                then (
                  merged.(pos) <- z.(i);
                  pos <- pos + 1)
              done;
              merged)
        in
        let n_e = Array.length es in
        if n_e = 0
        then fun _ -> mu1_iso
        else (
          let vals = Array.map (mu1_at_e s) es in
          fun e ->
            if n_e = 1 || e <= es.(0)
            then vals.(0)
            else if e >= es.(n_e - 1)
            then vals.(n_e - 1)
            else (
              let mutable lo = 0 in
              let mutable hi = n_e - 1 in
              while hi - lo > 1 do
                let mid = (lo + hi) lsr 1 in
                if es.(mid) <= e then lo <- mid else hi <- mid
              done;
              let e0 = es.(lo) in
              let e1 = es.(hi) in
              let t = if e1 > e0 then (e -. e0) /. (e1 -. e0) else 0.0 in
              vals.(lo) +. (t *. (vals.(hi) -. vals.(lo)))))
    in
    let find_mf3 mt = List.find_opt (fun (s : Mf3_xs.mf3_section) -> s.mt = mt) mf3 in
    let mf3_16 = find_mf3 16 in
    let mf3_17 = find_mf3 17 in
    let mf3_103 = find_mf3 103 in
    let mf3_107 = find_mf3 107 in
    let mf3_extra_abs =
      List.filter
        (fun (s : Mf3_xs.mf3_section) ->
          (s.mt >= 104 && s.mt <= 106) || (s.mt >= 108 && s.mt <= 117))
        mf3
    in
    let mf3_4 = find_mf3 4 in
    let mf3_inel_levels =
      match mf3_4 with
      | Some _ -> []
      | None -> List.filter (fun (s : Mf3_xs.mf3_section) -> s.mt >= 51 && s.mt <= 91) mf3
    in
    let eval_mf3_opt opt e =
      match opt with
      | None -> 0.0
      | Some sec -> eval_mf3_fast sec e
    in
    let n_urr = Array.length ti.urr_tables in
    let urr_tot_inf = Array.make n_urr 0.0 in
    let urr_el_inf = Array.make n_urr 0.0 in
    let urr_fs_inf = Array.make n_urr 0.0 in
    let urr_cp_inf = Array.make n_urr 0.0 in
    let s0_inf_u = F.of_float 1.0e10 in
    for ui = 0 to n_urr - 1 do
      let #(tot_i, el_i, fs_i, cp_i) =
        Purr.bondarenko_shielded_u ti.urr_tables.(ui) ~sigma0_b:s0_inf_u
      in
      urr_tot_inf.(ui) <- F.to_float tot_i;
      urr_el_inf.(ui) <- F.to_float el_i;
      urr_fs_inf.(ui) <- F.to_float fs_i;
      urr_cp_inf.(ui) <- F.to_float cp_i
    done;
    let sd_sigpot_b =
      match cfg.weight_mode with
      | Njoy_pipeline.Iwt4_analytic _ -> 0.0
      | Njoy_pipeline.Iwt_neg4_slowing_down { sigpot_b; _ } -> Units.to_float sigpot_b
    in
    let nubars_arr = Array.of_list ni.nubars in
    let n_nb = Array.length nubars_arr in
    let nb_vals = Array.init n_nb (fun _ -> Array.make g 0.0) in
    let e_fis_cen =
      Array.init g (fun grp -> sqrt (bounds_f.(grp) *. bounds_f.(grp + 1)))
    in
    let xs_es = ti.xs.total.grid.energies_ev in
    let xs_el = ti.xs.elastic.sigma_b in
    let xs_cp = ti.xs.capture.sigma_b in
    let xs_fs = ti.xs.fission.sigma_b in
    let xs_ot = ti.xs.other.sigma_b in
    let n_xs = Array.length xs_es in
    (* Reusable 19-slot accumulator buffer: 0:w, 1:w1, 2:t, 3:t1, 4:el, 5:cap, 6:fis,
       7:oth, 8:n2n, 9:n3n, 10:np, 11:na, 12:inel, 13:iv, 14:nu_den, 15:e_fis_num,
       16:el_p1, 17:extra_abs, 18:s1_el_p1. *)
    let acc_buf = Array.make 19 0.0 in
    for iz = 0 to n_s0 - 1 do
      let s0 = Units.to_float cfg.sigma0_b.(iz) in
      let s0_u = F.of_float s0 in
      let sd_opt =
        match cfg.weight_mode with
        | Njoy_pipeline.Iwt4_analytic _ -> None
        | Njoy_pipeline.Iwt_neg4_slowing_down { iwt4 = iw; fehi_ev; sigpot_b; _ } ->
          let fehi = Units.to_float fehi_ev in
          let sd_phi =
            solve_slowing_down_flux
              ~awr:ni.awr
              ~sigma0_b:s0
              ~fehi_ev:fehi
              ~sigpot_b:(Units.to_float sigpot_b)
              ~iwt4:iw
              ~energies_ev:xs_es
              ~sigma_tot_b:ti.xs.total.grid.sigma_b
              ~sigma_el_b:xs_el
          in
          Some (sd_phi, fehi)
      in
      let is_inf = iz = iz_inf in
      for grp = 0 to g - 1 do
        let e_hi = bounds_f.(grp) in
        let e_lo = bounds_f.(grp + 1) in
        Array.fill acc_buf 0 19 0.0;
        let nu_num = if is_inf && n_nb > 0 then Array.make n_nb 0.0 else [||] in
        let nu_flx_num = if is_inf && n_nb > 0 then Array.make n_nb 0.0 else [||] in
        let eval_quad_pt ~e ~wq ~el_mf3 ~cp_mf3 ~fs_mf3 ~ot_mf3 ~sd_v =
          let phi_base =
            F.to_float
              (eval_iwt4_precomputed_u
                 ~eb:iw_eb_u
                 ~inv_tb:iw_inv_tb_u
                 ~c_th:iw_c_th_u
                 ~ec:iw_ec_u
                 ~inv_tc:iw_inv_tc_u
                 ~c_fis:iw_c_fis_u
                 (F.of_float e))
          in
          let #(st, sel, scp, sfs, sot, st_p1_u, sel_p1_u, in_urr) =
            if n_urr > 0
            then
              eval_urr_shielded
                ~urr_tables:ti.urr_tables
                ~urr_tot_inf
                ~urr_el_inf
                ~urr_fs_inf
                ~urr_cp_inf
                ~lssf:urr_lssf
                ~s0
                ~s0_u
                ~e
                ~el_mf3
                ~cp_mf3
                ~fs_mf3
                ~ot_mf3
            else (
              let st = F.of_float (el_mf3 +. cp_mf3 +. fs_mf3 +. ot_mf3) in
              let sel = F.of_float el_mf3 in
              #( st
               , sel
               , F.of_float cp_mf3
               , F.of_float fs_mf3
               , F.of_float ot_mf3
               , st
               , sel
               , false ))
          in
          let stf_raw = F.to_float st in
          let self = F.to_float sel in
          let scpf = F.to_float scp in
          let sfsf = F.to_float sfs in
          let sotf = F.to_float sot in
          let has_mf3 = mf3 <> [] in
          let s_n2n =
            if has_mf3 && Option.is_some mf3_16 then eval_mf3_opt mf3_16 e else 0.0
          in
          let s_n3n =
            if has_mf3 && Option.is_some mf3_17 then eval_mf3_opt mf3_17 e else 0.0
          in
          let s_np =
            if has_mf3 && Option.is_some mf3_103 then eval_mf3_opt mf3_103 e else 0.0
          in
          let s_na =
            if has_mf3 && Option.is_some mf3_107 then eval_mf3_opt mf3_107 e else 0.0
          in
          let s_ext =
            if has_mf3 && mf3_extra_abs <> []
            then
              List.fold_left (fun acc sec -> acc +. eval_mf3_fast sec e) 0.0 mf3_extra_abs
            else 0.0
          in
          let s_inel =
            if has_mf3
            then (
              match mf3_4 with
              | Some _ -> eval_mf3_opt mf3_4 e
              | None ->
                List.fold_left
                  (fun acc sec -> acc +. eval_mf3_fast sec e)
                  0.0
                  mf3_inel_levels)
            else 0.0
          in
          let ot_eff, stf =
            if has_mf3 && (not in_urr) && s_inel <= 0.0 && s_n2n <= 0.0 && s_n3n <= 0.0
            then (
              let s_abs_oth = s_np +. s_na +. s_ext in
              if s_abs_oth > 0.0
                 && abs_float (s_abs_oth -. sotf) <= 0.02 *. Float.max 1.0 sotf
              then s_abs_oth, self +. scpf +. sfsf +. s_abs_oth
              else sotf, stf_raw)
            else sotf, stf_raw
          in
          let finite_s0 = Float.is_finite s0 && s0 < 1e9 in
          let phi_nr_wt =
            if finite_s0 then (s0 +. sd_sigpot_b) /. Float.max 1e-12 (stf +. s0) else 1.0
          in
          let phi =
            if in_urr
            then if finite_s0 then phi_base *. phi_nr_wt else phi_base
            else if sd_v > 0.0
            then sd_v
            else if finite_s0
            then phi_base *. phi_nr_wt
            else phi_base
          in
          let w_val = wq *. phi in
          let stf_p1 = if in_urr then F.to_float st_p1_u else stf in
          let self_p1 = F.to_float sel_p1_u in
          let shield_wt_p1 =
            if finite_s0 then s0 /. Float.max 1e-12 (stf_p1 +. s0) else 1.0
          in
          acc_buf.(0) <- acc_buf.(0) +. w_val;
          acc_buf.(2) <- acc_buf.(2) +. (w_val *. stf);
          let w1 = if finite_s0 then w_val *. shield_wt_p1 else w_val in
          acc_buf.(1) <- acc_buf.(1) +. w1;
          acc_buf.(3) <- acc_buf.(3) +. (w1 *. stf_p1);
          acc_buf.(4) <- acc_buf.(4) +. (w_val *. self);
          acc_buf.(16) <- acc_buf.(16) +. (w1 *. self_p1);
          acc_buf.(18) <- acc_buf.(18) +. (w1 *. self_p1 *. eval_mu1_lab_el e);
          acc_buf.(5) <- acc_buf.(5) +. (w_val *. scpf);
          acc_buf.(6) <- acc_buf.(6) +. (w_val *. sfsf);
          acc_buf.(7) <- acc_buf.(7) +. (w_val *. ot_eff);
          if is_inf && n_nb > 0
          then (
            let fis_w = w_val *. sfsf in
            if fis_w > 0.0
            then (
              acc_buf.(14) <- acc_buf.(14) +. fis_w;
              acc_buf.(15) <- acc_buf.(15) +. (fis_w *. e));
            for ni_i = 0 to n_nb - 1 do
              let nu_v = eval_nubar_clamped nubars_arr.(ni_i) e in
              nu_flx_num.(ni_i) <- nu_flx_num.(ni_i) +. (w_val *. nu_v);
              if fis_w > 0.0 then nu_num.(ni_i) <- nu_num.(ni_i) +. (fis_w *. nu_v)
            done);
          if has_mf3
          then (
            if s_n2n > 0.0 then acc_buf.(8) <- acc_buf.(8) +. (w_val *. s_n2n);
            if s_n3n > 0.0 then acc_buf.(9) <- acc_buf.(9) +. (w_val *. s_n3n);
            if s_np > 0.0 then acc_buf.(10) <- acc_buf.(10) +. (w_val *. s_np);
            if s_na > 0.0 then acc_buf.(11) <- acc_buf.(11) +. (w_val *. s_na);
            if s_ext > 0.0 then acc_buf.(17) <- acc_buf.(17) +. (w_val *. s_ext);
            if s_inel > 0.0 then acc_buf.(12) <- acc_buf.(12) +. (w_val *. s_inel));
          let v_m_s = 1.38316e4 *. sqrt e in
          acc_buf.(13) <- acc_buf.(13) +. (w_val /. v_m_s)
        in
        let integrate_seg
          ~a_e
          ~b_e
          ~ek0
          ~inv_dek
          ~el0
          ~del
          ~cp0
          ~dcp
          ~fs0
          ~dfs
          ~ot0
          ~dot
          ~sd_info
          =
          if b_e > a_e
          then (
            let n_sub =
              if a_e > 0.0 && b_e -. a_e > 0.05 *. a_e
              then min 16 (max 1 (int_of_float (ceil (log (b_e /. a_e) /. 0.05))))
              else 1
            in
            let eval_sub u0 u1 =
              let du = u1 -. u0 in
              if du > 0.0
              then (
                let w = 0.5 *. du in
                let eval_one e =
                  let t = (e -. ek0) *. inv_dek in
                  let sd_v =
                    match sd_info with
                    | Some (sd_phi, k, fehi) when e <= fehi ->
                      if k < 0
                      then sd_phi.(0)
                      else if k >= n_xs - 1
                      then sd_phi.(n_xs - 1)
                      else sd_phi.(k) +. (t *. (sd_phi.(k + 1) -. sd_phi.(k)))
                    | _ -> 0.0
                  in
                  eval_quad_pt
                    ~e
                    ~wq:w
                    ~el_mf3:(el0 +. (t *. del))
                    ~cp_mf3:(cp0 +. (t *. dcp))
                    ~fs_mf3:(fs0 +. (t *. dfs))
                    ~ot_mf3:(ot0 +. (t *. dot))
                    ~sd_v
                in
                eval_one (u0 +. (gl2_a *. du));
                eval_one (u0 +. (gl2_b *. du)))
            in
            if n_sub = 1
            then eval_sub a_e b_e
            else (
              let ratio = (b_e /. a_e) ** (1.0 /. float_of_int n_sub) in
              let mutable u0 = a_e in
              for s = 0 to n_sub - 1 do
                let u1 = if s = n_sub - 1 then b_e else u0 *. ratio in
                eval_sub u0 u1;
                u0 <- u1
              done))
        in
        if n_xs = 0
        then ()
        else if n_xs = 1
        then (
          let sd_info =
            match sd_opt with
            | Some (sd_phi, fehi) -> Some (sd_phi, 0, fehi)
            | None -> None
          in
          integrate_seg
            ~a_e:e_lo
            ~b_e:e_hi
            ~ek0:xs_es.(0)
            ~inv_dek:0.0
            ~el0:xs_el.(0)
            ~del:0.0
            ~cp0:xs_cp.(0)
            ~dcp:0.0
            ~fs0:xs_fs.(0)
            ~dfs:0.0
            ~ot0:xs_ot.(0)
            ~dot:0.0
            ~sd_info)
        else (
          if e_lo < xs_es.(0)
          then (
            let b_e = Float.min e_hi xs_es.(0) in
            let sd_info =
              match sd_opt with
              | Some (sd_phi, fehi) -> Some (sd_phi, -1, fehi)
              | None -> None
            in
            integrate_seg
              ~a_e:e_lo
              ~b_e
              ~ek0:xs_es.(0)
              ~inv_dek:0.0
              ~el0:xs_el.(0)
              ~del:0.0
              ~cp0:xs_cp.(0)
              ~dcp:0.0
              ~fs0:xs_fs.(0)
              ~dfs:0.0
              ~ot0:xs_ot.(0)
              ~dot:0.0
              ~sd_info);
          let k_start = max 0 (find_first_gt xs_es n_xs e_lo - 1) in
          let mutable k = k_start in
          while k < n_xs - 1 && xs_es.(k) < e_hi do
            let ek0 = xs_es.(k) in
            let ek1 = xs_es.(k + 1) in
            let a_e = Float.max e_lo ek0 in
            let b_e = Float.min e_hi ek1 in
            if b_e > a_e && ek1 > ek0
            then (
              let sd_info =
                match sd_opt with
                | Some (sd_phi, fehi) -> Some (sd_phi, k, fehi)
                | None -> None
              in
              integrate_seg
                ~a_e
                ~b_e
                ~ek0
                ~inv_dek:(1.0 /. (ek1 -. ek0))
                ~el0:xs_el.(k)
                ~del:(xs_el.(k + 1) -. xs_el.(k))
                ~cp0:xs_cp.(k)
                ~dcp:(xs_cp.(k + 1) -. xs_cp.(k))
                ~fs0:xs_fs.(k)
                ~dfs:(xs_fs.(k + 1) -. xs_fs.(k))
                ~ot0:xs_ot.(k)
                ~dot:(xs_ot.(k + 1) -. xs_ot.(k))
                ~sd_info);
            k <- k + 1
          done;
          if e_hi > xs_es.(n_xs - 1)
          then (
            let last = n_xs - 1 in
            let a_e = Float.max e_lo xs_es.(last) in
            let sd_info =
              match sd_opt with
              | Some (sd_phi, fehi) -> Some (sd_phi, last, fehi)
              | None -> None
            in
            integrate_seg
              ~a_e
              ~b_e:e_hi
              ~ek0:xs_es.(last)
              ~inv_dek:0.0
              ~el0:xs_el.(last)
              ~del:0.0
              ~cp0:xs_cp.(last)
              ~dcp:0.0
              ~fs0:xs_fs.(last)
              ~dfs:0.0
              ~ot0:xs_ot.(last)
              ~dot:0.0
              ~sd_info));
        let idx = (iz * g) + grp in
        let wf = acc_buf.(0) in
        flx_a.(idx) <- wf;
        if wf > 0.0
        then (
          let inv = 1.0 /. wf in
          tot_a.(idx) <- acc_buf.(2) *. inv;
          let w1f = acc_buf.(1) in
          tot_p1_a.(idx) <- (if w1f > 0.0 then acc_buf.(3) /. w1f else tot_a.(idx));
          el_a.(idx) <- acc_buf.(4) *. inv;
          el_p1_a.(idx) <- (if w1f > 0.0 then acc_buf.(16) /. w1f else el_a.(idx));
          s1_el_p1_a.(idx) <- (if w1f > 0.0 then acc_buf.(18) /. w1f else 0.0);
          cap_a.(idx) <- acc_buf.(5) *. inv;
          fis_a.(idx) <- acc_buf.(6) *. inv;
          let oth_v = acc_buf.(7) *. inv in
          oth_a.(idx) <- oth_v;
          n2n_a.(idx) <- acc_buf.(8) *. inv;
          n3n_a.(idx) <- acc_buf.(9) *. inv;
          let np_v = acc_buf.(10) *. inv in
          let na_v = acc_buf.(11) *. inv in
          let ext_v = acc_buf.(17) *. inv in
          let abs_oth = np_v +. na_v +. ext_v in
          if abs_oth > oth_v && abs_oth > 0.0
          then (
            let sc = oth_v /. abs_oth in
            np_a.(idx) <- np_v *. sc;
            na_a.(idx) <- na_v *. sc;
            extra_abs_a.(idx) <- ext_v *. sc)
          else (
            np_a.(idx) <- np_v;
            na_a.(idx) <- na_v;
            extra_abs_a.(idx) <- ext_v);
          inel_a.(idx) <- acc_buf.(12) *. inv;
          inv_v_a.(idx) <- acc_buf.(13) *. inv;
          if is_inf && n_nb > 0
          then (
            let nu_den = acc_buf.(14) in
            if nu_den > 0.0 then e_fis_cen.(grp) <- acc_buf.(15) /. nu_den;
            for ni_i = 0 to n_nb - 1 do
              nb_vals.(ni_i).(grp)
              <- (if nu_den > 0.0
                  then nu_num.(ni_i) /. nu_den
                  else nu_flx_num.(ni_i) *. inv)
            done))
      done
    done;
    Hashtbl.replace rx_by_mt 1 tot_a;
    Hashtbl.replace rx_p1_by_mt 1 tot_p1_a;
    Hashtbl.replace rx_by_mt 2 el_a;
    Hashtbl.replace rx_by_mt 102 cap_a;
    Hashtbl.replace rx_by_mt 18 fis_a;
    if Array.exists (fun v -> v > 0.0) n2n_a then Hashtbl.replace rx_by_mt 16 n2n_a;
    if Array.exists (fun v -> v > 0.0) n3n_a then Hashtbl.replace rx_by_mt 17 n3n_a;
    if Array.exists (fun v -> v > 0.0) np_a then Hashtbl.replace rx_by_mt 103 np_a;
    if Array.exists (fun v -> v > 0.0) na_a then Hashtbl.replace rx_by_mt 107 na_a;
    if mf3_extra_abs <> [] && Array.exists (fun v -> v > 0.0) extra_abs_a
    then (
      let disapp_a = mk_arr () in
      for i = 0 to (n_s0 * g) - 1 do
        disapp_a.(i) <- cap_a.(i) +. np_a.(i) +. na_a.(i) +. extra_abs_a.(i)
      done;
      Hashtbl.replace rx_by_mt 101 disapp_a);
    if Array.exists (fun v -> v > 0.0) inel_a
    then Hashtbl.replace rx_by_mt 4 inel_a
    else if Array.exists (fun v -> v > 0.0) oth_a
    then Hashtbl.replace rx_by_mt 4 oth_a;
    Hashtbl.replace rx_by_mt 259 inv_v_a;
    Hashtbl.replace flux_by_mt 1 flx_a;
    (* Nubar MT=452, 455, 456 (fission-rate-weighted at infinite dilution) *)
    let mutable delayed_lambda_s_inv : float array option = None in
    let mutable nu_p_inf_opt : float array option = None in
    let mutable nu_t_inf_opt : float array option = None in
    for ni_i = 0 to n_nb - 1 do
      let nb = nubars_arr.(ni_i) in
      let arr = mk_arr () in
      for grp = 0 to g - 1 do
        let nu = nb_vals.(ni_i).(grp) in
        for iz = 0 to n_s0 - 1 do
          arr.((iz * g) + grp) <- nu
        done
      done;
      Hashtbl.replace rx_by_mt nb.mt arr;
      if nb.mt = 456 then nu_p_inf_opt <- Some nb_vals.(ni_i);
      if nb.mt = 452 then nu_t_inf_opt <- Some nb_vals.(ni_i);
      if nb.mt = 455 && Array.length nb.delayed_lambda_s_inv > 0
      then delayed_lambda_s_inv <- Some nb.delayed_lambda_s_inv
    done;
    let flux_inf = Array.sub flx_a (iz_inf * g) g in
    let fis_inf = Array.sub fis_a (iz_inf * g) g in
    let scatter_inf_csr, out_p1_ref =
      if is_lowest_temp
      then (
        match allow_upscatter, thermal_csr with
        | true, Some tcsr when Array.length tcsr > 0 ->
          let s1_el_inf = Array.make g 0.0 in
          if Array.length tcsr >= 2
          then (
            let c1 = tcsr.(1) in
            for dst = 0 to g - 1 do
              for k = c1.indptr.(dst) to c1.indptr.(dst + 1) - 1 do
                let src = c1.indices.(k) in
                s1_el_inf.(src) <- s1_el_inf.(src) +. c1.values.(k)
              done
            done);
          let s1_nonel_inf = Array.make g 0.0 in
          let el_inf_ref = Array.sub el_a (iz_inf * g) g in
          tcsr, Some (el_inf_ref, s1_el_inf, s1_nonel_inf)
        | _ ->
          let csr, s1_el_inf, s1_nonel_inf =
            transfer_csr_with_s1
              ~allow_upscatter
              ~za:(Nuclide_id.to_int ni.zai / 10)
              ~awr:ni.awr
              ~max_l:cfg.legendre_order_max
              ~bounds_ev:bounds_f
              ~flux:flux_inf
              ~sigma_el:ti.xs.elastic
              ~mf4_el
              ~mf6_sections:ni.mf6
              ~sigma_other:ti.xs.other
              ~mf3
              ~iwt4
              ~mf4:ni.mf4
              ~mf5:ni.mf5
              ~urr_tables:ti.urr_tables
              ~urr_el_inf
              ~urr_lssf
              ()
          in
          let el_inf_ref = Array.sub el_a (iz_inf * g) g in
          csr, Some (el_inf_ref, s1_el_inf, s1_nonel_inf))
      else [||], p1_ref
    in
    let p1_out_scatter = mk_arr () in
    let use_ratio_p1 = allow_upscatter && Option.is_some thermal_csr in
    (match out_p1_ref with
     | None -> ()
     | Some (el_inf_ref, s1_el_inf, s1_nonel_inf) ->
       for iz = 0 to n_s0 - 1 do
         for grp = 0 to g - 1 do
           let idx = (iz * g) + grp in
           if use_ratio_p1
           then (
             let el_ratio =
               if el_inf_ref.(grp) > 0.0 then el_p1_a.(idx) /. el_inf_ref.(grp) else 0.0
             in
             p1_out_scatter.(idx) <- (s1_el_inf.(grp) *. el_ratio) +. s1_nonel_inf.(grp))
           else p1_out_scatter.(idx) <- s1_el_p1_a.(idx) +. s1_nonel_inf.(grp)
         done
       done);
    let fission_mat_dst =
      match List.find_opt (fun (s : Mf5_energy.mf5_section) -> s.mt = 18) ni.mf5 with
      | None -> Array.make g 0.0
      | Some s ->
        let nu_src =
          match nu_p_inf_opt with
          | Some a -> a
          | None ->
            (match nu_t_inf_opt with
             | Some a -> a
             | None -> Array.make g 1.0)
        in
        let nb_prompt_opt =
          match
            List.find_opt (fun (nb : Mf1_nubar.nubar_section) -> nb.mt = 456) ni.nubars
          with
          | Some _ as some -> some
          | None ->
            List.find_opt (fun (nb : Mf1_nubar.nubar_section) -> nb.mt = 452) ni.nubars
        in
        let eval_phi_base e =
          F.to_float
            (eval_iwt4_precomputed_u
               ~eb:iw_eb_u
               ~inv_tb:iw_inv_tb_u
               ~c_th:iw_c_th_u
               ~ec:iw_ec_u
               ~inv_tc:iw_inv_tc_u
               ~c_fis:iw_c_fis_u
               (F.of_float e))
        in
        let accum = Array.make g 0.0 in
        let mutable w_tot = 0.0 in
        for src = 0 to g - 1 do
          if fis_inf.(src) > 0.0 && flux_inf.(src) > 0.0
          then (
            let e_hi = bounds_f.(src) in
            let e_lo = bounds_f.(src + 1) in
            let mutable used_gl4 = false in
            if e_hi >= 1.0e5 && e_hi > e_lo
            then (
              let de = e_hi -. e_lo in
              let mutable w_src_q = 0.0 in
              for iq = 0 to 3 do
                let e_q = 0.5 *. (e_hi +. e_lo +. (de *. Iarray.get gl4_x iq)) in
                let nu_q =
                  match nb_prompt_opt with
                  | Some nb -> eval_nubar_clamped nb e_q
                  | None -> 1.0
                in
                let sig_f_q = Reconr.eval_linear ti.xs.fission e_q in
                let w_q =
                  0.5 *. de *. Iarray.get gl4_w iq *. eval_phi_base e_q *. nu_q *. sig_f_q
                in
                if w_q > 0.0
                then (
                  let sp = Mf5_energy.group_spectrum s ~e_in_ev:e_q bounds_f in
                  for dst = 0 to min g (Array.length sp) - 1 do
                    accum.(dst) <- accum.(dst) +. (w_q *. sp.(dst))
                  done;
                  w_src_q <- w_src_q +. w_q)
              done;
              if w_src_q > 0.0
              then (
                w_tot <- w_tot +. w_src_q;
                used_gl4 <- true));
            if not used_gl4
            then (
              let w_src = nu_src.(src) *. fis_inf.(src) *. flux_inf.(src) in
              if w_src > 0.0
              then (
                let sp = Mf5_energy.group_spectrum s ~e_in_ev:e_fis_cen.(src) bounds_f in
                for dst = 0 to min g (Array.length sp) - 1 do
                  accum.(dst) <- accum.(dst) +. (w_src *. sp.(dst))
                done;
                w_tot <- w_tot +. w_src)))
        done;
        if w_tot > 0.0
        then (
          let inv_w = 1.0 /. w_tot in
          for dst = 0 to g - 1 do
            accum.(dst) <- accum.(dst) *. inv_w
          done;
          accum)
        else Mf5_energy.group_spectrum s ~e_in_ev:1.0e6 bounds_f
    in
    let chi_delayed_by_family, chi_delayed_abundances =
      match List.find_opt (fun (s : Mf5_energy.mf5_section) -> s.mt = 455) ni.mf5 with
      | None -> None, None
      | Some s ->
        let nk = Array.length s.subsections in
        if nk <= 1
        then Some (Mf5_energy.group_spectrum s ~e_in_ev:1.0e6 bounds_f), None
        else (
          let chi_flat = Array.make (nk * g) 0.0 in
          let abund = Array.make nk 0.0 in
          let mutable p_sum = 0.0 in
          for k = 0 to nk - 1 do
            let sub = s.subsections.(k) in
            let sub_sec = { Mf5_energy.mt = 455; subsections = [| sub |] } in
            let sp = Mf5_energy.group_spectrum sub_sec ~e_in_ev:1.0e6 bounds_f in
            Array.blit sp 0 chi_flat (k * g) g;
            let p_k =
              let tx = sub.p_e.Endf_tab.x in
              let ty = sub.p_e.Endf_tab.y in
              let tn = Array.length tx in
              if tn = 0
              then 1.0
              else if 1.0e6 <= tx.(0)
              then Float.max 0.0 ty.(0)
              else if 1.0e6 >= tx.(tn - 1)
              then Float.max 0.0 ty.(tn - 1)
              else (
                match Endf_tab.eval_tab1 sub.p_e 1.0e6 with
                | Ok v -> Float.max 0.0 v
                | Error _ -> 0.0)
            in
            abund.(k) <- p_k;
            p_sum <- p_sum +. p_k
          done;
          let total_p = p_sum in
          let norm_abund =
            if total_p > 0.0
            then Array.map (fun v -> v /. total_p) abund
            else Array.make nk (1.0 /. float_of_int nk)
          in
          Some chi_flat, Some norm_abund)
    in
    let za = Nuclide_id.to_int ni.zai / 10 in
    let mat = za in
    Ok
      ( { Gendf.mat
        ; za
        ; zai = ni.zai
        ; awr = ni.awr
        ; temp_k = ti.temp_k
        ; sigma0_b = cfg.sigma0_b
        ; energy_bounds_ev = cfg.energy_bounds_ev
        ; rx_by_mt
        ; rx_p1_by_mt
        ; flux_by_mt
        ; p1_out_scatter
        ; scatter_inf_csr
        ; fission_mat_dst
        ; fission_chi_buckets = [||]
        ; fission_chi_ig0 = Hashtbl.create 1
        ; delayed_lambda_s_inv
        ; nu_delayed_by_family = Hashtbl.create 1
        ; chi_delayed_by_family
        ; chi_delayed_abundances
        ; legendre_max = cfg.legendre_order_max
        }
      , out_p1_ref ))
;;

let collapse_temp_block
  ?(allow_upscatter = false)
  ?(thermal_csr : Gendf.csr_scatter array option)
  ?(mf3 : Mf3_xs.mf3_section list = [])
  ?(urr_lssf = 0)
  ~(cfg : Njoy_pipeline.groupr_config)
  (ni : nuclide_inputs)
  (ti : temp_inputs)
  ~(is_lowest_temp : bool)
  : (Gendf.gendf_temp_block, E.t) result
  =
  match
    collapse_temp_block_inner
      ~allow_upscatter
      ?thermal_csr
      ~mf3
      ~urr_lssf
      ~p1_ref:None
      ~cfg
      ni
      ti
      ~is_lowest_temp
  with
  | Error e -> Error e
  | Ok (blk, _) -> Ok blk
;;

let collapse_nuclide
  ?(log = Atome_log.noop)
  ?(allow_upscatter = false)
  ?(thermal_csr : Gendf.csr_scatter array option)
  ?(mf3 : Mf3_xs.mf3_section list = [])
  ?(urr_lssf = 0)
  ~(cfg : Njoy_pipeline.groupr_config)
  (ni : nuclide_inputs)
  : (Gendf.gendf_nuclide, E.t) result
  =
  let nt = Array.length ni.temps in
  if nt = 0
  then Error E.Empty_reaction_set
  else (
    let sorted = Array.copy ni.temps in
    Array.sort
      (fun a b -> Float.compare (Units.to_float a.temp_k) (Units.to_float b.temp_k))
      sorted;
    let rec build i p1_ref acc =
      if i >= nt
      then Ok (List.rev acc)
      else (
        match
          collapse_temp_block_inner
            ~allow_upscatter
            ?thermal_csr
            ~mf3
            ~urr_lssf
            ~p1_ref
            ~cfg
            ni
            sorted.(i)
            ~is_lowest_temp:(i = 0)
        with
        | Error e -> Error e
        | Ok (blk, next_p1_ref) -> build (i + 1) next_p1_ref (blk :: acc))
    in
    match build 0 None [] with
    | Error e -> Error e
    | Ok blocks ->
      (match Gendf.merge_temp_blocks ~log blocks with
       | Ok gn -> Ok gn
       | Error ge -> Error (E.Gendf_error ge)))
;;
