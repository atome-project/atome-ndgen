(* SPDX-License-Identifier: MIT *)

open Atome_units
open Groupr_weight
module F = Stdlib_upstream_compatible.Float_u

(* - CSR helpers section - *)

let csr_of_row_entries ~keep_diag ~g ~off (row_entries : (int * float) list array)
  : Gendf.csr_scatter
  =
  let indptr = Array.make (g + 1) 0 in
  let mutable nnz = 0 in
  for dst = 0 to g - 1 do
    let row = row_entries.(off + dst) in
    let cnt, has_diag =
      List.fold_left
        (fun (acc, hd) (src, v) ->
          let hd = hd || src = dst in
          let acc =
            if (keep_diag && src = dst) || abs_float v > 0.0 then acc + 1 else acc
          in
          acc, hd)
        (0, false)
        row
    in
    nnz <- (nnz + cnt + if keep_diag && not has_diag then 1 else 0)
  done;
  let idx_arr = Array.make nnz 0 in
  let val_arr = Array.make nnz 0.0 in
  let mutable pos = 0 in
  for dst = 0 to g - 1 do
    indptr.(dst) <- pos;
    let asc = List.rev row_entries.(off + dst) in
    let wrote_diag, next_pos =
      List.fold_left
        (fun (wd, p) (src, v) ->
          let wd, p =
            if keep_diag && (not wd) && src > dst
            then (
              idx_arr.(p) <- dst;
              val_arr.(p) <- 0.0;
              true, p + 1)
            else wd, p
          in
          if (keep_diag && src = dst) || abs_float v > 0.0
          then (
            idx_arr.(p) <- src;
            val_arr.(p) <- v;
            wd || src = dst, p + 1)
          else wd, p)
        (false, pos)
        asc
    in
    pos <- next_pos;
    if keep_diag && not wrote_diag
    then (
      idx_arr.(pos) <- dst;
      val_arr.(pos) <- 0.0;
      pos <- pos + 1)
  done;
  indptr.(g) <- pos;
  { Gendf.n_rows = g; n_cols = g; indptr; indices = idx_arr; values = val_arr }
;;

(* - non-elastic helpers section - *)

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

(* - transfer matrix section - *)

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
  let row_entries : (int * float) list array = Array.make (n_l * g) [] in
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
        let inv_denom = 1.0 /. denom_wf in
        for l = 0 to n_l - 1 do
          let nd_off = l * g in
          let r_off = l * g in
          if not allow_upscatter
          then (
            let mutable diag_extra = 0.0 in
            for dst = 0 to src - 1 do
              diag_extra <- diag_extra +. num_dense.(nd_off + dst)
            done;
            let v_diag = (num_dense.(nd_off + src) +. diag_extra) *. inv_denom in
            if abs_float v_diag > 0.0
            then row_entries.(r_off + src) <- (src, v_diag) :: row_entries.(r_off + src);
            for dst = src + 1 to g - 1 do
              let v = num_dense.(nd_off + dst) *. inv_denom in
              if abs_float v > 0.0
              then row_entries.(r_off + dst) <- (src, v) :: row_entries.(r_off + dst)
            done)
          else
            for dst = 0 to g - 1 do
              let v = num_dense.(nd_off + dst) *. inv_denom in
              if abs_float v > 0.0
              then row_entries.(r_off + dst) <- (src, v) :: row_entries.(r_off + dst)
            done
        done))
  done;
  let csr =
    Array.init n_l (fun l ->
      csr_of_row_entries ~keep_diag:(l = 0) ~g ~off:(l * g) row_entries)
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
