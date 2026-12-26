(* SPDX-License-Identifier: MIT *)

open Atome_units
open Groupr_weight
open Groupr_transfer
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

(* - re-exported functions section - *)

let eval_iwt4 = Groupr_weight.eval_iwt4
let solve_slowing_down_flux = Groupr_weight.solve_slowing_down_flux
let elastic_transfer_csr = Groupr_transfer.elastic_transfer_csr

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
    let e_th_of_sec (s : Mf3_xs.mf3_section) =
      let x = s.table.Endf_tab.x in
      if Array.length x > 0 then x.(0) else infinity
    in
    let e_th_of opt =
      match opt with
      | Some s -> e_th_of_sec s
      | None -> infinity
    in
    let min_e_th arr =
      let mutable m = infinity in
      for i = 0 to Array.length arr - 1 do
        let t = e_th_of_sec arr.(i) in
        if t < m then m <- t
      done;
      m
    in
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
    let mf3_extra_abs_arr = Array.of_list mf3_extra_abs in
    let mf3_4 = find_mf3 4 in
    let mf3_inel_levels =
      match mf3_4 with
      | Some _ -> []
      | None -> List.filter (fun (s : Mf3_xs.mf3_section) -> s.mt >= 51 && s.mt <= 91) mf3
    in
    let mf3_inel_levels_arr = Array.of_list mf3_inel_levels in
    let e_th_16 = e_th_of mf3_16 in
    let e_th_17 = e_th_of mf3_17 in
    let e_th_103 = e_th_of mf3_103 in
    let e_th_107 = e_th_of mf3_107 in
    let e_th_4 = e_th_of mf3_4 in
    let e_th_ext = min_e_th mf3_extra_abs_arr in
    let e_th_inel = min_e_th mf3_inel_levels_arr in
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
    let nu_num = if n_nb > 0 then Array.make n_nb 0.0 else [||] in
    let nu_flx_num = if n_nb > 0 then Array.make n_nb 0.0 else [||] in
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
        if is_inf && n_nb > 0
        then (
          Array.fill nu_num 0 n_nb 0.0;
          Array.fill nu_flx_num 0 n_nb 0.0);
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
          let s_n2n = if has_mf3 && e >= e_th_16 then eval_mf3_opt mf3_16 e else 0.0 in
          let s_n3n = if has_mf3 && e >= e_th_17 then eval_mf3_opt mf3_17 e else 0.0 in
          let s_np = if has_mf3 && e >= e_th_103 then eval_mf3_opt mf3_103 e else 0.0 in
          let s_na = if has_mf3 && e >= e_th_107 then eval_mf3_opt mf3_107 e else 0.0 in
          let s_ext =
            if has_mf3 && e >= e_th_ext
            then (
              let mutable acc = 0.0 in
              for i = 0 to Array.length mf3_extra_abs_arr - 1 do
                acc <- acc +. eval_mf3_fast mf3_extra_abs_arr.(i) e
              done;
              acc)
            else 0.0
          in
          let s_inel =
            if has_mf3
            then (
              match mf3_4 with
              | Some _ -> if e >= e_th_4 then eval_mf3_opt mf3_4 e else 0.0
              | None ->
                if e >= e_th_inel
                then (
                  let mutable acc = 0.0 in
                  for i = 0 to Array.length mf3_inel_levels_arr - 1 do
                    acc <- acc +. eval_mf3_fast mf3_inel_levels_arr.(i) e
                  done;
                  acc)
                else 0.0)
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

let collapse_nuclide_streaming
  ?(log = Atome_log.noop)
  ?(allow_upscatter = false)
  ?(thermal_csr : Gendf.csr_scatter array option)
  ?(mf3 : Mf3_xs.mf3_section list = [])
  ?(urr_lssf = 0)
  ~(cfg : Njoy_pipeline.groupr_config)
  ~(n_temps : int)
  ~(zai : Nuclide_id.t)
  ~(awr : float)
  ~(nubars : Mf1_nubar.nubar_section list)
  ~(mf4 : Mf4_angle.mf4_section list)
  ~(mf5 : Mf5_energy.mf5_section list)
  ~(mf6 : Mf6_correlated.mf6_section list)
  ~(on_groupr_err : E.t -> 'e)
  (next_temp : int -> (temp_inputs, 'e) result)
  : (Gendf.gendf_nuclide, 'e) result
  =
  if n_temps <= 0
  then Error (on_groupr_err E.Empty_reaction_set)
  else (
    let ni : nuclide_inputs = { zai; awr; temps = [||]; nubars; mf4; mf5; mf6 } in
    let rec build i p1_ref acc =
      if i >= n_temps
      then Ok (List.rev acc)
      else (
        match next_temp i with
        | Error e -> Error e
        | Ok ti ->
          (match
             collapse_temp_block_inner
               ~allow_upscatter
               ?thermal_csr
               ~mf3
               ~urr_lssf
               ~p1_ref
               ~cfg
               ni
               ti
               ~is_lowest_temp:(i = 0)
           with
           | Error ge -> Error (on_groupr_err ge)
           | Ok (blk, next_p1_ref) -> build (i + 1) next_p1_ref (blk :: acc)))
    in
    match build 0 None [] with
    | Error e -> Error e
    | Ok blocks ->
      (match Gendf.merge_temp_blocks ~log blocks with
       | Ok gn -> Ok gn
       | Error ge -> Error (on_groupr_err (E.Gendf_error ge))))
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
    collapse_nuclide_streaming
      ~log
      ~allow_upscatter
      ?thermal_csr
      ~mf3
      ~urr_lssf
      ~cfg
      ~n_temps:nt
      ~zai:ni.zai
      ~awr:ni.awr
      ~nubars:ni.nubars
      ~mf4:ni.mf4
      ~mf5:ni.mf5
      ~mf6:ni.mf6
      ~on_groupr_err:Fun.id
      (fun i -> Ok sorted.(i)))
;;
