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
    for i = 0 to n - 1 do
      phi.(i)
      <- F.to_float
           (eval_iwt4_precomputed_u
              ~eb:eb_u
              ~inv_tb:inv_tb_u
              ~c_th:c_th_u
              ~ec:ec_u
              ~inv_tc:inv_tc_u
              ~c_fis:c_fis_u
              (F.of_float energies_ev.(i)))
    done;
    let a = Float.max 1.0 awr in
    let alpha = (a -. 1.0) /. (a +. 1.0) *. ((a -. 1.0) /. (a +. 1.0)) in
    let alpha_clamped = Float.max 1e-12 alpha in
    let one_m_alpha = Float.max 1e-12 (1.0 -. alpha) in
    let sig_eff = Float.max 0.0 sigma0_b in
    let c_src = sig_eff +. sigpot_b in
    (* Narrow-resonance downward sweep from highest energy below fehi_ev *)
    for i = n - 1 downto 0 do
      let e = energies_ev.(i) in
      if e <= fehi_ev && e > 0.0
      then (
        let w_e = phi.(i) in
        let e_max_src = e /. alpha_clamped in
        let mutable src_int = #0.0 in
        let mutable j = i in
        while j < n - 1 && energies_ev.(j) < e_max_src do
          let e0 = energies_ev.(j) in
          let e1 = energies_ev.(j + 1) in
          let e_hi = if e1 < e_max_src then e1 else e_max_src in
          let de = e_hi -. e0 in
          if de > 0.0
          then (
            let f0 = sigma_el_b.(j) *. phi.(j) /. e0 in
            let f1 = sigma_el_b.(j + 1) *. phi.(j + 1) /. e1 in
            src_int <- F.add src_int (F.of_float (0.5 *. (f0 +. f1) *. de)));
          j <- j + 1
        done;
        let denom = Float.max 1e-12 (sigma_tot_b.(i) +. sig_eff) in
        let nr =
          ((c_src *. w_e) +. (F.to_float src_int /. (one_m_alpha *. e))) /. denom
        in
        if Float.is_finite nr && nr > 0.0 then phi.(i) <- nr)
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
  (* Build properly ordered ascending (dst, src) CSR *)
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
  ()
  : Gendf.csr_scatter array
  =
  let g = Array.length bounds_ev - 1 in
  let n_l = max 0 max_l + 1 in
  let g2 = g * g in
  let dense = Array.make (n_l * g2) 0.0 in
  let a = Float.max 1.0 awr in
  let ap1_sq = (a +. 1.0) *. (a +. 1.0) in
  let cont_mf6 =
    List.filter_map
      (fun (s : Mf6_correlated.mf6_section) ->
        if s.mt = 4 || s.mt = 16 || s.mt = 17
        then (
          let own_mf3 = List.find_opt (fun (m : Mf3_xs.mf3_section) -> m.mt = s.mt) mf3 in
          Some (s, own_mf3))
        else None)
      mf6_sections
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
  (* Reuse one flat [n_l * g] scratch buffer across all source groups. *)
  let num_dense = Array.make (n_l * g) 0.0 in
  for src = 0 to g - 1 do
    let e_hi = bounds_ev.(src) in
    let e_lo = bounds_ev.(src + 1) in
    let fl = flux.(src) in
    if e_hi > e_lo && fl > 0.0
    then (
      let de = e_hi -. e_lo in
      let mutable denom_w = #0.0 in
      Array.fill num_dense 0 (n_l * g) 0.0;
      for ie = 0 to n_mu - 1 do
        let e = 0.5 *. (e_hi +. e_lo +. (de *. Iarray.get gl8_x ie)) in
        let eu = F.of_float e in
        let w_e = 0.5 *. de *. Iarray.get gl8_w ie in
        let sig_e = F.to_float (Reconr.eval_linear_u sigma_el eu) in
        let phi_e = fl /. e in
        denom_w <- F.add denom_w (F.of_float (w_e *. phi_e));
        if sig_e > 0.0
        then
          for im = 0 to n_mu - 1 do
            let mu_cm = Iarray.get gl8_x im in
            let w_mu = Iarray.get gl8_w im in
            let p_mu =
              match mf4_el with
              | None -> 0.5
              | Some s -> Mf4_angle.eval_pdf s ~e_ev:e ~mu:mu_cm
            in
            let e_out = e *. kin_num.(im) /. ap1_sq in
            let d_idx = find_group_idx bounds_ev e_out in
            let dst =
              if d_idx >= 0
              then if d_idx >= src then d_idx else src
              else if e_out > bounds_ev.(0)
              then src
              else g - 1
            in
            let contrib = w_e *. phi_e *. sig_e *. w_mu *. p_mu in
            let pl_off = im * n_l in
            for l = 0 to n_l - 1 do
              let idx = (l * g) + dst in
              num_dense.(idx) <- num_dense.(idx) +. (contrib *. pl_tbl.(pl_off + l))
            done
          done;
        match sigma_other, cont_mf6 with
        | _, [] -> ()
        | Some sig_oth_tbl, _ ->
          List.iter
            (fun ((s6 : Mf6_correlated.mf6_section), own_mf3) ->
              let sig_mt =
                match own_mf3 with
                | Some sec ->
                  (match Mf3_xs.eval_section_snapped sec ~tol:1e-12 e with
                   | Ok v -> Float.max 0.0 v
                   | Error _ -> 0.0)
                | None -> if mf3 = [] then Reconr.eval_linear sig_oth_tbl e else 0.0
              in
              if sig_mt > 0.0
              then (
                let tm =
                  Mf6_correlated.transfer_moments s6 ~e_in_ev:e ~bounds_ev ~max_l
                in
                let n_tm_l = min n_l (Array.length tm) in
                for l = 0 to n_tm_l - 1 do
                  let n_dst = min g (Array.length tm.(l)) in
                  let l_off = l * g in
                  for dst = 0 to n_dst - 1 do
                    let idx = l_off + dst in
                    num_dense.(idx)
                    <- num_dense.(idx) +. (w_e *. phi_e *. sig_mt *. tm.(l).(dst))
                  done
                done))
            cont_mf6
        | None, _ ->
          if mf3 <> []
          then
            List.iter
              (fun ((s6 : Mf6_correlated.mf6_section), own_mf3) ->
                match own_mf3 with
                | None -> ()
                | Some sec ->
                  let sig_mt =
                    match Mf3_xs.eval_section_snapped sec ~tol:1e-12 e with
                    | Ok v -> Float.max 0.0 v
                    | Error _ -> 0.0
                  in
                  if sig_mt > 0.0
                  then (
                    let tm =
                      Mf6_correlated.transfer_moments s6 ~e_in_ev:e ~bounds_ev ~max_l
                    in
                    let n_tm_l = min n_l (Array.length tm) in
                    for l = 0 to n_tm_l - 1 do
                      let n_dst = min g (Array.length tm.(l)) in
                      let l_off = l * g in
                      for dst = 0 to n_dst - 1 do
                        let idx = l_off + dst in
                        num_dense.(idx)
                        <- num_dense.(idx) +. (w_e *. phi_e *. sig_mt *. tm.(l).(dst))
                      done
                    done))
              cont_mf6
      done;
      let denom_wf = F.to_float denom_w in
      if denom_wf > 0.0
      then
        for l = 0 to n_l - 1 do
          let nd_off = l * g in
          let d_off = l * g2 in
          for dst = 0 to g - 1 do
            dense.(d_off + (dst * g) + src) <- num_dense.(nd_off + dst) /. denom_wf
          done
        done)
  done;
  Array.init n_l (fun l -> csr_of_dense_slice ~keep_diag:(l = 0) ~g ~off:(l * g2) dense)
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

let[@inline] [@zero_alloc] find_prob_table_idx
  (tables : Njoy_pipeline.prob_table array)
  (e : float)
  : int
  =
  let n = Array.length tables in
  if n = 0
  then -1
  else (
    let e_first = Units.to_float tables.(0).energy_ev in
    let e_last = Units.to_float tables.(n - 1).energy_ev in
    if e < e_first || e > e_last
    then -1
    else if n = 1
    then 0
    else (
      let mutable lo = 0 in
      let mutable hi = n - 1 in
      while hi - lo > 1 do
        let mid = (lo + hi) lsr 1 in
        if Units.to_float tables.(mid).energy_ev <= e then lo <- mid else hi <- mid
      done;
      let d_lo = abs_float (e -. Units.to_float tables.(lo).energy_ev) in
      let d_hi = abs_float (Units.to_float tables.(hi).energy_ev -. e) in
      if d_hi < d_lo then hi else lo))
;;

let collapse_temp_block
  ?(allow_upscatter = false)
  ?(thermal_csr : Gendf.csr_scatter array option)
  ?(mf3 : Mf3_xs.mf3_section list = [])
  ~(cfg : Njoy_pipeline.groupr_config)
  (ni : nuclide_inputs)
  (ti : temp_inputs)
  ~(is_lowest_temp : bool)
  : (Gendf.gendf_temp_block, E.t) result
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
    let el_a = mk_arr () in
    let cap_a = mk_arr () in
    let fis_a = mk_arr () in
    let oth_a = mk_arr () in
    let n2n_a = mk_arr () in
    let n3n_a = mk_arr () in
    let np_a = mk_arr () in
    let na_a = mk_arr () in
    let inel_a = mk_arr () in
    let flx_a = mk_arr () in
    let inv_v_a = mk_arr () in
    let find_mf3 mt = List.find_opt (fun (s : Mf3_xs.mf3_section) -> s.mt = mt) mf3 in
    let mf3_16 = find_mf3 16 in
    let mf3_17 = find_mf3 17 in
    let mf3_103 = find_mf3 103 in
    let mf3_107 = find_mf3 107 in
    let mf3_4 = find_mf3 4 in
    let mf3_inel_levels =
      match mf3_4 with
      | Some _ -> []
      | None -> List.filter (fun (s : Mf3_xs.mf3_section) -> s.mt >= 51 && s.mt <= 91) mf3
    in
    let eval_mf3_opt opt e =
      match opt with
      | None -> 0.0
      | Some sec ->
        (match Mf3_xs.eval_section_snapped sec ~tol:1e-12 e with
         | Ok v -> Float.max 0.0 v
         | Error _ -> 0.0)
    in
    for iz = 0 to n_s0 - 1 do
      let s0 = Units.to_float cfg.sigma0_b.(iz) in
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
              ~energies_ev:ti.xs.total.grid.energies_ev
              ~sigma_tot_b:ti.xs.total.grid.sigma_b
              ~sigma_el_b:ti.xs.elastic.sigma_b
          in
          Some
            ({ Reconr.energies_ev = ti.xs.total.grid.energies_ev; sigma_b = sd_phi }, fehi)
      in
      for grp = 0 to g - 1 do
        let e_hi = bounds_f.(grp) in
        let e_lo = bounds_f.(grp + 1) in
        let de = e_hi -. e_lo in
        let mutable w_sum = #0.0 in
        let mutable t_sum = #0.0 in
        let mutable el_sum = #0.0 in
        let mutable cap_sum = #0.0 in
        let mutable fis_sum = #0.0 in
        let mutable oth_sum = #0.0 in
        let mutable n2n_sum = #0.0 in
        let mutable n3n_sum = #0.0 in
        let mutable np_sum = #0.0 in
        let mutable na_sum = #0.0 in
        let mutable inel_sum = #0.0 in
        let mutable iv_sum = #0.0 in
        for q = 0 to Iarray.length gl8_x - 1 do
          let e = 0.5 *. (e_hi +. e_lo +. (de *. Iarray.get gl8_x q)) in
          let wq = 0.5 *. de *. Iarray.get gl8_w q in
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
          let eu = F.of_float e in
          let pt_idx = find_prob_table_idx ti.urr_tables e in
          let mutable st = #0.0 in
          let mutable sel = #0.0 in
          let mutable scp = #0.0 in
          let mutable sfs = #0.0 in
          let mutable sot = #0.0 in
          if pt_idx >= 0
          then (
            let #(tu, elu, fsu, cpu) =
              Purr.bondarenko_shielded_u ti.urr_tables.(pt_idx) ~sigma0_b:(F.of_float s0)
            in
            let otu = Reconr.eval_linear_u ti.xs.other eu in
            st <- F.add tu otu;
            sel <- elu;
            scp <- cpu;
            sfs <- fsu;
            sot <- otu)
          else (
            let elu = Reconr.eval_linear_u ti.xs.elastic eu in
            let cpu = Reconr.eval_linear_u ti.xs.capture eu in
            let fsu = Reconr.eval_linear_u ti.xs.fission eu in
            let otu = Reconr.eval_linear_u ti.xs.other eu in
            st <- F.add (F.add elu cpu) (F.add fsu otu);
            sel <- elu;
            scp <- cpu;
            sfs <- fsu;
            sot <- otu);
          let phi =
            match sd_opt with
            | Some (sd_grid, fehi) when e <= fehi ->
              let v = F.to_float (Reconr.eval_linear_u sd_grid eu) in
              if v > 0.0 then v else phi_base
            | _ ->
              if Float.is_finite s0 && s0 < 1e9
              then phi_base *. (s0 /. Float.max 1e-12 (F.to_float st +. s0))
              else phi_base
          in
          let wu = F.of_float (wq *. phi) in
          w_sum <- F.add w_sum wu;
          t_sum <- F.add t_sum (F.mul wu st);
          el_sum <- F.add el_sum (F.mul wu sel);
          cap_sum <- F.add cap_sum (F.mul wu scp);
          fis_sum <- F.add fis_sum (F.mul wu sfs);
          oth_sum <- F.add oth_sum (F.mul wu sot);
          if mf3 <> []
          then (
            if Option.is_some mf3_16
            then n2n_sum <- F.add n2n_sum (F.mul wu (F.of_float (eval_mf3_opt mf3_16 e)));
            if Option.is_some mf3_17
            then n3n_sum <- F.add n3n_sum (F.mul wu (F.of_float (eval_mf3_opt mf3_17 e)));
            if Option.is_some mf3_103
            then np_sum <- F.add np_sum (F.mul wu (F.of_float (eval_mf3_opt mf3_103 e)));
            if Option.is_some mf3_107
            then na_sum <- F.add na_sum (F.mul wu (F.of_float (eval_mf3_opt mf3_107 e)));
            let s_inel =
              match mf3_4 with
              | Some _ -> eval_mf3_opt mf3_4 e
              | None ->
                List.fold_left
                  (fun acc sec ->
                    acc
                    +.
                    match Mf3_xs.eval_section_snapped sec ~tol:1e-12 e with
                    | Ok v -> Float.max 0.0 v
                    | Error _ -> 0.0)
                  0.0
                  mf3_inel_levels
            in
            if s_inel > 0.0 then inel_sum <- F.add inel_sum (F.mul wu (F.of_float s_inel)));
          (* MT=259 in NJOY s/m (Gendf divides by 100 to convert to s/cm) *)
          let v_m_s = 1.38316e4 *. sqrt e in
          iv_sum <- F.add iv_sum (F.div wu (F.of_float v_m_s))
        done;
        let idx = (iz * g) + grp in
        let wf = F.to_float w_sum in
        flx_a.(idx) <- wf;
        if wf > 0.0
        then (
          let inv = 1.0 /. wf in
          tot_a.(idx) <- F.to_float t_sum *. inv;
          el_a.(idx) <- F.to_float el_sum *. inv;
          cap_a.(idx) <- F.to_float cap_sum *. inv;
          fis_a.(idx) <- F.to_float fis_sum *. inv;
          let oth_v = F.to_float oth_sum *. inv in
          oth_a.(idx) <- oth_v;
          n2n_a.(idx) <- F.to_float n2n_sum *. inv;
          n3n_a.(idx) <- F.to_float n3n_sum *. inv;
          let np_v = F.to_float np_sum *. inv in
          let na_v = F.to_float na_sum *. inv in
          let abs_oth = np_v +. na_v in
          if abs_oth > oth_v && abs_oth > 0.0
          then (
            let sc = oth_v /. abs_oth in
            np_a.(idx) <- np_v *. sc;
            na_a.(idx) <- na_v *. sc)
          else (
            np_a.(idx) <- np_v;
            na_a.(idx) <- na_v);
          inel_a.(idx) <- F.to_float inel_sum *. inv;
          inv_v_a.(idx) <- F.to_float iv_sum *. inv)
      done
    done;
    Hashtbl.replace rx_by_mt 1 tot_a;
    Hashtbl.replace rx_by_mt 2 el_a;
    Hashtbl.replace rx_by_mt 102 cap_a;
    Hashtbl.replace rx_by_mt 18 fis_a;
    if Array.exists (fun v -> v > 0.0) n2n_a then Hashtbl.replace rx_by_mt 16 n2n_a;
    if Array.exists (fun v -> v > 0.0) n3n_a then Hashtbl.replace rx_by_mt 17 n3n_a;
    if Array.exists (fun v -> v > 0.0) np_a then Hashtbl.replace rx_by_mt 103 np_a;
    if Array.exists (fun v -> v > 0.0) na_a then Hashtbl.replace rx_by_mt 107 na_a;
    if Array.exists (fun v -> v > 0.0) inel_a
    then Hashtbl.replace rx_by_mt 4 inel_a
    else if Array.exists (fun v -> v > 0.0) oth_a
    then Hashtbl.replace rx_by_mt 4 oth_a;
    Hashtbl.replace rx_by_mt 259 inv_v_a;
    Hashtbl.replace flux_by_mt 1 flx_a;
    (* Nubar MT=452, 455, 456 (clamp tabulated queries to endpoints) *)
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
    in
    let delayed_lambda_s_inv =
      List.fold_left
        (fun acc (nb : Mf1_nubar.nubar_section) ->
          let arr = mk_arr () in
          for grp = 0 to g - 1 do
            let e_mid = sqrt (bounds_f.(grp) *. bounds_f.(grp + 1)) in
            let nu = eval_nubar_clamped nb e_mid in
            for iz = 0 to n_s0 - 1 do
              arr.((iz * g) + grp) <- nu
            done
          done;
          Hashtbl.replace rx_by_mt nb.mt arr;
          if nb.mt = 455 && Array.length nb.delayed_lambda_s_inv > 0
          then Some nb.delayed_lambda_s_inv
          else acc)
        None
        ni.nubars
    in
    let iz_inf = Gendf.index_of_max_sigma0 cfg.sigma0_b in
    let flux_inf = Array.sub flx_a (iz_inf * g) g in
    let mf4_el = List.find_opt (fun (s : Mf4_angle.mf4_section) -> s.mt = 2) ni.mf4 in
    let scatter_inf_csr =
      if is_lowest_temp
      then (
        match allow_upscatter, thermal_csr with
        | true, Some tcsr when Array.length tcsr > 0 -> tcsr
        | _ ->
          elastic_transfer_csr
            ~awr:ni.awr
            ~max_l:cfg.legendre_order_max
            ~bounds_ev:bounds_f
            ~flux:flux_inf
            ~sigma_el:ti.xs.elastic
            ~mf4_el
            ~mf6_sections:ni.mf6
            ~sigma_other:ti.xs.other
            ~mf3
            ())
      else [||]
    in
    let fission_mat_dst =
      match List.find_opt (fun (s : Mf5_energy.mf5_section) -> s.mt = 18) ni.mf5 with
      | Some s -> Mf5_energy.group_spectrum s ~e_in_ev:1.0e6 bounds_f
      | None -> Array.make g 0.0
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
      { Gendf.mat
      ; za
      ; zai = ni.zai
      ; awr = ni.awr
      ; temp_k = ti.temp_k
      ; sigma0_b = cfg.sigma0_b
      ; energy_bounds_ev = cfg.energy_bounds_ev
      ; rx_by_mt
      ; rx_p1_by_mt
      ; flux_by_mt
      ; p1_out_scatter = mk_arr ()
      ; scatter_inf_csr
      ; fission_mat_dst
      ; fission_chi_buckets = [||]
      ; fission_chi_ig0 = Hashtbl.create 1
      ; delayed_lambda_s_inv
      ; nu_delayed_by_family = Hashtbl.create 1
      ; chi_delayed_by_family
      ; chi_delayed_abundances
      ; legendre_max = cfg.legendre_order_max
      })
;;

let collapse_nuclide
  ?(log = Atome_log.noop)
  ?(allow_upscatter = false)
  ?(thermal_csr : Gendf.csr_scatter array option)
  ?(mf3 : Mf3_xs.mf3_section list = [])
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
    let rec build i acc =
      if i >= nt
      then Ok (List.rev acc)
      else (
        match
          collapse_temp_block
            ~allow_upscatter
            ?thermal_csr
            ~mf3
            ~cfg
            ni
            sorted.(i)
            ~is_lowest_temp:(i = 0)
        with
        | Error e -> Error e
        | Ok blk -> build (i + 1) (blk :: acc))
    in
    match build 0 [] with
    | Error e -> Error e
    | Ok blocks ->
      (match Gendf.merge_temp_blocks ~log blocks with
       | Ok gn -> Ok gn
       | Error ge -> Error (E.Gendf_error ge)))
;;
