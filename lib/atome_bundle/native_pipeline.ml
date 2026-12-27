(* SPDX-License-Identifier: MIT *)

open Atome_units
open Atome_endf
open Types
open Import
open Native_pipeline_parse

(* - types section - *)

type stream_state =
  { mutable cur_t : float
  ; mutable cur_nuc : Reconr.reconstructed_nuclide option
  ; mutable t0_nuc : Reconr.reconstructed_nuclide option
  }

(* - internal helpers section - *)

let build_union_grid (grids : float array list) : float array =
  let total = List.fold_left (fun acc a -> acc + Array.length a) 0 grids in
  if total = 0
  then [||]
  else (
    let all = Array.make total 0.0 in
    let rec fill_all pos = function
      | [] -> ()
      | a :: rest ->
        let len = Array.length a in
        Array.blit a 0 all pos len;
        fill_all (pos + len) rest
    in
    fill_all 0 grids;
    Array.sort Float.compare all;
    let tol = 1e-12 in
    let mutable w = 1 in
    let mutable prev = all.(0) in
    for i = 1 to total - 1 do
      let v = all.(i) in
      if abs_float (v -. prev) > tol *. Float.max 1.0 (abs_float prev)
      then (
        all.(w) <- v;
        w <- w + 1;
        prev <- v)
    done;
    if w = total then all else Array.sub all 0 w)
;;

let concat_mapped_float (arr : 'a array) (f : 'a -> float array) : float array =
  let n = Array.length arr in
  let mutable total = 0 in
  for i = 0 to n - 1 do
    total <- total + Array.length (f arr.(i))
  done;
  if total = 0
  then [||]
  else (
    let out = Array.make total 0.0 in
    let mutable pos = 0 in
    for i = 0 to n - 1 do
      let src = f arr.(i) in
      let len = Array.length src in
      Array.blit src 0 out pos len;
      pos <- pos + len
    done;
    out)
;;

let build_union_idx (union : float array) (local : float array) : int array =
  let nu = Array.length union in
  let nl = Array.length local in
  if nu = 0
  then [||]
  else if nl <= 1
  then Array.make nu 0
  else (
    let out = Array.make nu 0 in
    let last = nl - 1 in
    let mutable cur = 0 in
    for i = 0 to nu - 1 do
      let e = union.(i) in
      if e <= local.(0)
      then out.(i) <- 0
      else if e >= local.(last)
      then (
        cur <- last;
        out.(i) <- last)
      else (
        while cur + 1 < last && local.(cur + 1) <= e do
          cur <- cur + 1
        done;
        out.(i) <- cur)
    done;
    out)
;;

let flatten_prob_tables (tables : Njoy_pipeline.prob_table array)
  : Ce_types.ce_urr_grid option
  =
  let nu = Array.length tables in
  if nu = 0 || Array.length tables.(0).bands = 0
  then None
  else (
    let nb = Array.length tables.(0).bands in
    let e_grid_ev =
      Array.map (fun (t : Njoy_pipeline.prob_table) -> t.energy_ev) tables
    in
    let prob = Array.make (nu * nb) 0.0 in
    let tot_b = Array.make (nu * nb) 0.0 in
    let ela_b = Array.make (nu * nb) 0.0 in
    let fis_b = Array.make (nu * nb) 0.0 in
    let cap_b = Array.make (nu * nb) 0.0 in
    for u = 0 to nu - 1 do
      let bands = tables.(u).bands in
      for b = 0 to min nb (Array.length bands) - 1 do
        let idx = (u * nb) + b in
        prob.(idx) <- bands.(b).prob;
        tot_b.(idx) <- Units.to_float bands.(b).tot_b;
        ela_b.(idx) <- Units.to_float bands.(b).ela_b;
        fis_b.(idx) <- Units.to_float bands.(b).fis_b;
        cap_b.(idx) <- Units.to_float bands.(b).cap_b
      done
    done;
    Some { Ce_types.e_grid_ev; n_bins = nb; prob; tot_b; ela_b; fis_b; cap_b })
;;

let build_ce_nubar (nubars : Mf1_nubar.nubar_section list) : Ce_types.ce_nubar option =
  let find mt =
    List.find_opt (fun (s : Mf1_nubar.nubar_section) -> s.mt = mt) nubars
    |> Option.map Mf1_nubar.to_tab1
  in
  let total = find 452 in
  let prompt = find 456 in
  let delayed = find 455 in
  match total, prompt, delayed with
  | None, None, None -> None
  | _ -> Some { Ce_types.total; prompt; delayed }
;;

let build_ce_mf4 (secs : Mf4_angle.mf4_section list) : Ce_types.ce_angular_dist array =
  Array.of_list
    (List.map
       (fun (s : Mf4_angle.mf4_section) ->
         let frame_lab =
           match s.frame with
           | Mf4_angle.Lab -> true
           | Mf4_angle.Cm -> false
         in
         let energies_ev, payload =
           match s.data with
           | Mf4_angle.Isotropic -> [||], [||]
           | Mf4_angle.Legendre entries | Mf4_angle.Mixed (entries, _) ->
             let es =
               Array.map
                 (fun (e : Mf4_angle.legendre_energy) -> Units.ev e.energy_ev)
                 entries
             in
             let pay =
               concat_mapped_float entries (fun (e : Mf4_angle.legendre_energy) ->
                 e.coeffs)
             in
             es, pay
           | Mf4_angle.Tabulated tab2 ->
             let es = Units.ev_array tab2.Endf_tab.z in
             let pay = concat_mapped_float tab2.Endf_tab.tables (fun t -> t.Endf_tab.y) in
             es, pay
         in
         { Ce_types.mt = s.mt; frame_lab; energies_ev; payload })
       secs)
;;

let build_ce_mf5 (secs : Mf5_energy.mf5_section list) : Ce_types.ce_energy_dist array =
  Array.of_list
    (List.filter_map
       (fun (s : Mf5_energy.mf5_section) ->
         if Array.length s.subsections = 0
         then None
         else (
           let sub = s.subsections.(0) in
           let energies_ev, payload =
             match sub.law with
             | Mf5_energy.Tabulated_lf1 tab2 ->
               ( Units.ev_array tab2.Endf_tab.z
               , concat_mapped_float tab2.Endf_tab.tables (fun t -> t.Endf_tab.y) )
             | Mf5_energy.General_evap_lf5 { theta; g; _ } ->
               Units.ev_array theta.Endf_tab.x, Array.append theta.y g.y
             | Mf5_energy.Maxwellian_lf7 { theta; _ }
             | Mf5_energy.Evaporation_lf9 { theta; _ } ->
               Units.ev_array theta.Endf_tab.x, theta.y
             | Mf5_energy.Watt_lf11 { a; b; _ } ->
               Units.ev_array a.Endf_tab.x, Array.append a.y b.y
             | Mf5_energy.Madland_nix_lf12 { efl; efh; tm } ->
               Units.ev_array tm.Endf_tab.x, Array.append [| efl; efh |] tm.y
           in
           Some
             ({ Ce_types.mt = s.mt; law = sub.lf; energies_ev; payload }
              : Ce_types.ce_energy_dist)))
       secs)
;;

let build_ce_mf6 (secs : Mf6_correlated.mf6_section list)
  : Ce_types.ce_correlated_dist array
  =
  Array.of_list
    (List.filter_map
       (fun (s : Mf6_correlated.mf6_section) ->
         if Array.length s.products = 0
         then None
         else (
           let p = s.products.(0) in
           let energies_ev, payload =
             match p.data with
             | Mf6_correlated.Unknown_law0
             | Mf6_correlated.Isotropic_two_body_law3
             | Mf6_correlated.Discrete_recoil_law4 -> [||], [||]
             | Mf6_correlated.Continuum_law1 { entries; _ } ->
               ( Array.map
                   (fun (e : Mf6_correlated.cont_energy_entry) -> Units.ev e.e_in_ev)
                   entries
               , concat_mapped_float
                   entries
                   (fun (e : Mf6_correlated.cont_energy_entry) -> e.e_out_ev) )
             | Mf6_correlated.Two_body_law2 { entries; _ }
             | Mf6_correlated.Charged_elastic_law5 { entries } ->
               ( Array.map (fun (e, _) -> Units.ev e) entries
               , concat_mapped_float entries snd )
             | Mf6_correlated.N_body_law6 { apsx; npsx } ->
               [||], [| apsx; float_of_int npsx |]
             | Mf6_correlated.Lab_table_law7 tab2s ->
               if Array.length tab2s = 0
               then [||], [||]
               else (
                 let tab2 = tab2s.(0) in
                 ( Units.ev_array tab2.Endf_tab.z
                 , concat_mapped_float tab2.Endf_tab.tables (fun t -> t.Endf_tab.y) ))
           in
           Some { Ce_types.mt = s.mt; law = p.law; energies_ev; payload }))
       secs)
;;

(* - functions section - *)

let build_ce_from_json ~log ~(cfg_path : string) ~(out_dir : string)
  : (string, Atome_error.App.t) result
  =
  let base_dir = Filename.dirname cfg_path in
  let* json = load_json_config ~cfg_path in
  let library_id =
    Option.value ~default:"ATOME-NATIVE-CE" (get_string_opt json "library_id")
  in
  let endf_files = List.map (resolve_rel base_dir) (get_string_list json "endf_files") in
  if endf_files = []
  then
    Error
      (Atome_error.App.Pipeline
         (Config_json_error { path = cfg_path; detail = "empty endf_files" }))
  else (
    let temps_f =
      Option.value ~default:[| 293.6 |] (get_float_array_opt json "temperature_grid_k")
    in
    let temps_k = Units.kelvin_array temps_f in
    let temps_i = Iarray.of_array temps_f in
    let recon_err = get_float_default json "reconr_err" 0.001 in
    let broad_err = get_float_default json "broadr_err" 0.001 in
    let broad_emax = get_float_default json "broadr_emax_ev" 2.0e6 in
    let purr_bins = get_int_default json "purr_bins" 20 in
    let purr_ladders = get_int_default json "purr_ladders" 64 in
    let purr_seed = Int64.of_int (get_int_default json "purr_seed" 1337) in
    let total_dom = Par.default_domains () in
    let sha_prov = hash_files endf_files in
    let run_file ~inner_dom p =
      let ts = Units.kelvin_array (Iarray.to_array temps_i) in
      let recon_cfg =
        { Njoy_pipeline.err = recon_err; err_floor_b = 1e-10; temp_k = Units.kelvin 0.0 }
      in
      let broad_cfg =
        { Njoy_pipeline.err = broad_err; emax_ev = Units.ev broad_emax; temps_k = ts }
      in
      let purr_cfg =
        { Njoy_pipeline.n_bins = purr_bins
        ; n_ladders = purr_ladders
        ; seed_base = purr_seed
        ; temps_k = ts
        ; sigma0_b = [||]
        }
      in
      match compile_one_endf ~inner_dom ~recon_cfg ~broad_cfg ~purr_cfg p with
      | Error e -> Error (Atome_error.App.File_context { path = p; cause = e })
      | Ok c ->
        (* Stream conversion immediately so recon/broadened/MF3-6/3x are freed per
           nuclide. *)
        let local_es = c.recon.total.grid.energies_ev in
        let temps =
          Array.mapi
            (fun ti (tk, nuc) ->
              let interp_on (g : Reconr.pointwise_xs) =
                let n = Array.length local_es in
                let es = g.energies_ev in
                let ss = g.sigma_b in
                let ng = Array.length es in
                let out = Array.make n 0.0 in
                if ng = 0
                then out
                else (
                  let last = ng - 1 in
                  let mutable cur = 0 in
                  for k = 0 to n - 1 do
                    let e = local_es.(k) in
                    let v =
                      if e <= es.(0)
                      then ss.(0)
                      else if e >= es.(last)
                      then ss.(last)
                      else (
                        while cur + 1 < last && es.(cur + 1) <= e do
                          cur <- cur + 1
                        done;
                        let e0 = es.(cur) in
                        let e1 = es.(cur + 1) in
                        if e1 <= e0
                        then ss.(cur)
                        else
                          ss.(cur)
                          +. ((ss.(cur + 1) -. ss.(cur)) *. (e -. e0) /. (e1 -. e0)))
                    in
                    out.(k) <- (if v > 0.0 then v else 0.0)
                  done;
                  out)
              in
              let el = interp_on nuc.Reconr.elastic in
              let cp = interp_on nuc.capture in
              let fs = interp_on nuc.fission in
              let ot = interp_on nuc.other in
              let tot =
                Array.init (Array.length local_es) (fun k ->
                  el.(k) +. cp.(k) +. fs.(k) +. ot.(k))
              in
              let xs_by_mt =
                [| 1, tot; 2, el; 102, cp; 18, fs |]
                |> fun base ->
                if Array.exists (fun v -> v > 0.0) ot
                then Array.append base [| 4, ot |]
                else base
              in
              { Ce_types.temp_k = tk
              ; xs_by_mt
              ; urr = flatten_prob_tables c.urr_by_temp.(ti)
              })
            c.broadened
        in
        Ok
          { Ce_types.zai = c.zai
          ; awr = c.awr
          ; q_fission_ev = Units.ev c.q_fission_ev
          ; energy_grid_ev = Units.ev_array local_es
          ; union_grid_idx = [||]
          ; temps
          ; nubar = build_ce_nubar c.nubars
          ; mf4 = build_ce_mf4 c.mf4
          ; mf5 = build_ce_mf5 c.mf5
          ; mf6 = build_ce_mf6 c.mf6
          }
    in
    let* compiled, _outer_dom, _inner_dom =
      partition_and_compile_endf ~total_dom ~files:endf_files ~run_file
    in
    let sorted =
      List.sort
        (fun (a : Ce_types.ce_nuclide) (b : Ce_types.ce_nuclide) ->
          Int.compare (Nuclide_id.to_int a.zai) (Nuclide_id.to_int b.zai))
        compiled
    in
    let union_f =
      build_union_grid
        (List.map
           (fun (n : Ce_types.ce_nuclide) -> Units.float_array_of_ev n.energy_grid_ev)
           sorted)
    in
    let ce_nuclides =
      Array.of_list
        (List.map
           (fun (n : Ce_types.ce_nuclide) ->
             let local_es = Units.float_array_of_ev n.energy_grid_ev in
             { n with union_grid_idx = build_union_idx union_f local_es })
           sorted)
    in
    let tsl_entries =
      List.map
        (fun (name, bound_zai, p) -> name, bound_zai, resolve_rel base_dir p)
        (get_tsl_entries json "tsl_files")
    in
    let ce_thermal_scattering =
      Array.of_list
        (List.filter_map
           (fun (name, bound_zai, path) ->
             if not (Sys.file_exists path)
             then None
             else (
               let text = Endf_record.read_file_string path in
               match Mf7_thermal.parse_string text with
               | Ok (mt2_opt, Some mt4) ->
                 let nt = Array.length mt4.beta_tables in
                 let temps = if nt > 0 then mt4.beta_tables.(0).temps_k else [||] in
                 let alpha_grid = if nt > 0 then mt4.beta_tables.(0).alphas else [||] in
                 let beta_grid =
                   Array.map
                     (fun (bt : Mf7_thermal.beta_table) -> bt.beta)
                     mt4.beta_tables
                 in
                 let n_t = Array.length temps in
                 let n_a = Array.length alpha_grid in
                 let s_alpha_beta = Array.make (n_t * nt * n_a) 0.0 in
                 for bi = 0 to nt - 1 do
                   let bt = mt4.beta_tables.(bi) in
                   for ti = 0 to min n_t (Array.length bt.values) - 1 do
                     let row = bt.values.(ti) in
                     for ai = 0 to min n_a (Array.length row) - 1 do
                       s_alpha_beta.((((ti * nt) + bi) * n_a) + ai) <- row.(ai)
                     done
                   done
                 done;
                 let elastic_e_ev, elastic_xs_b =
                   match mt2_opt with
                   | Some { data = Mf7_thermal.Coherent c; _ } -> c.bragg_edges_ev, [||]
                   | Some { data = Mf7_thermal.Incoherent inc; _ } ->
                     inc.debye_waller.x, inc.debye_waller.y
                   | None -> [||], [||]
                 in
                 Some
                   { Ce_types.name
                   ; bound_zai
                   ; temperatures_k = temps
                   ; alpha_grid
                   ; beta_grid
                   ; s_alpha_beta
                   ; elastic_e_ev
                   ; elastic_xs_b
                   ; e_max_ev = mt4.e_max_ev
                   }
               | _ -> None))
           tsl_entries)
    in
    let ce_bundle =
      { Ce_types.meta =
          { library_id
          ; compiler_version = "atome-ndgen/" ^ Atome_endf.version
          ; sha256_provenance = sha_prov
          ; temperature_grid_k = temps_k
          ; union_energy_grid_ev = Units.ev_array union_f
          }
      ; nuclides = ce_nuclides
      ; thermal_scattering = ce_thermal_scattering
      }
    in
    [%log.t.info
      log
        "writing Schema 3.0.0-ce bundle"
        (out_dir : string)
        ~nuclides:(Array.length ce_nuclides : int)];
    Result.map_error
      (fun e -> Atome_error.App.Ce_validate e)
      (Ce_writer.write_ce_bundle ~out_dir ce_bundle))
;;

let build_native_mg_from_json ~log ~(cfg_path : string) ~(out_dir : string)
  : (string, Atome_error.App.t) result
  =
  let base_dir = Filename.dirname cfg_path in
  let* json = load_json_config ~cfg_path in
  let library_id =
    Option.value ~default:"ATOME-NATIVE-MG" (get_string_opt json "library_id")
  in
  let endf_files = List.map (resolve_rel base_dir) (get_string_list json "endf_files") in
  if endf_files = []
  then
    Error
      (Atome_error.App.Pipeline
         (Config_json_error { path = cfg_path; detail = "empty endf_files" }))
  else (
    let bounds_f =
      match get_float_array_opt json "energy_bounds_ev" with
      | Some b -> b
      | None ->
        (match get_string_opt json "energy_grid" with
         | Some name ->
           Option.value ~default:Synthetic.ecco33_bounds_ev (Group_grids.by_name name)
         | None -> Synthetic.ecco33_bounds_ev)
    in
    let bounds_q = Units.ev_array bounds_f in
    let temps_f =
      Option.value
        ~default:default_temp_grid
        (get_float_array_opt json "temperature_grid_k")
    in
    let temps_k = Units.kelvin_array temps_f in
    let s0_f =
      Option.value ~default:default_sigma0_grid (get_float_array_opt json "sigma0_grid_b")
    in
    let sigma0_b = Units.barn_array s0_f in
    let l_max = get_int_default json "legendre_order_max" 1 in
    let with_cov = get_bool_default json "with_covariances" false in
    let tsl_entries =
      List.map
        (fun (name, bound_zai, p) -> name, bound_zai, resolve_rel base_dir p)
        (get_tsl_entries json "tsl_files")
    in
    let allow_upscatter = get_bool_default json "allow_upscatter" (tsl_entries <> []) in
    let region_ids =
      match get_string_list json "region_ids" with
      | [] -> [| "core" |]
      | rs -> Array.of_list rs
    in
    let bounds_i = Iarray.of_array bounds_f in
    let temps_i = Iarray.of_array temps_f in
    let s0_i = Iarray.of_array s0_f in
    let recon_err = get_float_default json "reconr_err" 0.001 in
    let broad_err = get_float_default json "broadr_err" 0.001 in
    let broad_emax = get_float_default json "broadr_emax_ev" 2.0e6 in
    let purr_bins = get_int_default json "purr_bins" 20 in
    let purr_ladders = get_int_default json "purr_ladders" 64 in
    let purr_seed = Int64.of_int (get_int_default json "purr_seed" 1337) in
    let total_dom = Par.default_domains () in
    let sha_prov = hash_files endf_files in
    (* Fail-fast pre-parse followed by streaming low-RSS fused compile: run light nuclides
       in parallel and heavy resonance actinides with all domains. *)
    let run_file ~inner_dom p =
      let bf = Iarray.to_array bounds_i in
      let tf = Iarray.to_array temps_i in
      let bq = Units.ev_array bf in
      let ts = Units.kelvin_array tf in
      let s0s = Units.barn_array (Iarray.to_array s0_i) in
      let recon_cfg =
        { Njoy_pipeline.err = recon_err; err_floor_b = 1e-10; temp_k = Units.kelvin 0.0 }
      in
      let broad_cfg =
        { Njoy_pipeline.err = broad_err; emax_ev = Units.ev broad_emax; temps_k = ts }
      in
      let purr_cfg =
        { Njoy_pipeline.n_bins = purr_bins
        ; n_ladders = purr_ladders
        ; seed_base = purr_seed
        ; temps_k = ts
        ; sigma0_b = s0s
        }
      in
      let wrap_f r =
        Result.map_error (fun e -> Atome_error.App.File_context { path = p; cause = e }) r
      in
      let* b = wrap_f (parse_endf_base p) in
      let* recon =
        wrap_f
          (Result.map_error
             (fun e -> Atome_error.App.Reconr e)
             (Reconr.reconstruct_resolved_par
                ~domains:inner_dom
                ~mf2:b.mf2_opt
                ~mf3:b.mf3
                ~cfg:recon_cfg))
      in
      let weight_mode =
        match Nuclide_id.to_int b.zai / 10 with
        | 92238 ->
          Njoy_pipeline.Iwt_neg4_slowing_down
            { iwt4 = Njoy_pipeline.default_iwt4_params
            ; fehi_ev = Units.ev 4000.0
            ; sigpot_b = Units.barn 11.2
            ; nflmax = 200000
            }
        | 94239 ->
          Njoy_pipeline.Iwt_neg4_slowing_down
            { iwt4 = Njoy_pipeline.default_iwt4_params
            ; fehi_ev = Units.ev 2000.0
            ; sigpot_b = Units.barn 10.3
            ; nflmax = 200000
            }
        | 94240 ->
          Njoy_pipeline.Iwt_neg4_slowing_down
            { iwt4 = Njoy_pipeline.default_iwt4_params
            ; fehi_ev = Units.ev 2000.0
            ; sigpot_b = Units.barn 10.6
            ; nflmax = 200000
            }
        | 92235 ->
          Njoy_pipeline.Iwt_neg4_slowing_down
            { iwt4 = Njoy_pipeline.default_iwt4_params
            ; fehi_ev = Units.ev 2000.0
            ; sigpot_b = Units.barn 11.5
            ; nflmax = 200000
            }
        | _ -> Njoy_pipeline.Iwt4_analytic Njoy_pipeline.default_iwt4_params
      in
      let nt = Array.length tf in
      let tf_sorted = Array.copy tf in
      Array.sort Float.compare tf_sorted;
      let ts_sorted = Units.kelvin_array tf_sorted in
      let groupr_cfg_local =
        { Njoy_pipeline.energy_bounds_ev = bq
        ; legendre_order_max = l_max
        ; weight_mode
        ; temps_k = ts_sorted
        ; sigma0_b = s0s
        }
      in
      let ur_opt =
        match b.mf2_opt with
        | Some s
          when Array.length s.unresolved > 0 && Array.length s.unresolved.(0).groups > 0
          -> Some s.unresolved.(0)
        | _ -> None
      in
      (* Stream one temperature at a time so only cur_nuc (+ t0_nuc for ERRORR) stay live. *)
      let st : stream_state = { cur_t = 0.0; cur_nuc = Some recon; t0_nuc = None } in
      let next_temp ti =
        match st.cur_nuc with
        | None ->
          Error
            (Atome_error.App.File_context
               { path = p
               ; cause =
                   Atome_error.App.Pipeline
                     (Config_json_error
                        { path = p; detail = "missing streaming temp state" })
               })
        | Some prev_nuc ->
          let tgt_q = ts_sorted.(ti) in
          let tgt_t = tf_sorted.(ti) in
          let* broadened_t =
            wrap_f
              (Result.map_error
                 (fun e -> Atome_error.App.Broadr e)
                 (Broadr.broaden_nuclide_par
                    ~domains:inner_dom
                    ~awr:b.awr
                    ~t_ref_k:st.cur_t
                    ~t_target_k:tgt_t
                    ~cfg:broad_cfg
                    prev_nuc))
          in
          let thinned =
            Reconr.thin_nuclide broadened_t ~err:(broad_cfg.err *. 0.05) ~err_floor:1e-8
          in
          st.cur_t <- tgt_t;
          st.cur_nuc <- Some thinned;
          if ti = 0 then st.t0_nuc <- Some thinned;
          let* urr_tables =
            match ur_opt with
            | None -> Ok [||]
            | Some ur ->
              wrap_f
                (Result.map_error
                   (fun e -> Atome_error.App.Purr e)
                   (Purr.generate_urr_tables
                      ~zai:b.zai
                      ~temp_idx:ti
                      ~temp_k:tgt_t
                      ~cfg:purr_cfg
                      ur))
          in
          Ok { Groupr.temp_k = tgt_q; xs = thinned; urr_tables }
      in
      let* gn =
        Groupr.collapse_nuclide_streaming
          ~log:Atome_log.noop
          ~mf3:b.mf3
          ~urr_lssf:b.urr_lssf
          ~cfg:groupr_cfg_local
          ~n_temps:nt
          ~zai:b.zai
          ~awr:b.awr
          ~nubars:b.nubars
          ~mf4:b.mf4
          ~mf5:b.mf5
          ~mf6:b.mf6
          ~on_groupr_err:(fun e ->
            Atome_error.App.File_context { path = p; cause = Atome_error.App.Groupr e })
          next_temp
      in
      st.cur_nuc <- None;
      let tape_opt =
        if (not with_cov) || b.mf3x = []
        then None
        else (
          let za = Nuclide_id.to_int b.zai / 10 in
          let mf5_fission =
            List.find_opt (fun (s : Mf5_energy.mf5_section) -> s.mt = 18) b.mf5
          in
          let xs_ctx : Errorr_native.weight_context =
            { iwt4 = Njoy_pipeline.default_iwt4_params
            ; broadened_t0 = st.t0_nuc
            ; mf3 = b.mf3
            ; nubars = b.nubars
            ; mf5_fission
            ; chi_prompt =
                (if Array.exists (fun v -> v > 0.0) gn.chi_prompt
                 then Some gn.chi_prompt
                 else None)
            }
          in
          Some
            (Errorr_native.collapse_to_errorr_tape
               ~xs_ctx
               ~mat:b.mat
               ~za
               ~awr:b.awr
               ~temp_k:tf_sorted.(0)
               ~energy_bounds_ev:bf
               b.mf3x))
      in
      st.t0_nuc <- None;
      Ok (b.zai, gn, tape_opt, b.endf_path, b.kappa_prompt_ev, b.kappa_decay_ev)
    in
    let* fused, outer_dom, inner_dom =
      partition_and_compile_endf ~total_dom ~files:endf_files ~run_file
    in
    let sorted =
      List.sort
        (fun (z1, _, _, _, _, _) (z2, _, _, _, _, _) ->
          Int.compare (Nuclide_id.to_int z1) (Nuclide_id.to_int z2))
        fused
    in
    let gnucs = List.map (fun (_, gn, _, _, _, _) -> gn) sorted in
    [%log.t.info
      log
        "compiled native MG nuclides (streaming fused)"
        ~nuclides:(List.length gnucs : int)
        ~outer_domains:(outer_dom : int)
        ~inner_domains:(inner_dom : int)];
    let g = Array.length bounds_f - 1 in
    let n_reg = Array.length region_ids in
    let base_inv_vel =
      match
        List.find_map (fun (gn : Gendf.gendf_nuclide) -> gn.inv_vel_s_per_cm) gnucs
      with
      | Some iv when Array.length iv = g -> iv
      | _ ->
        Array.init g (fun grp ->
          let e_mid = sqrt (bounds_f.(grp) *. bounds_f.(grp + 1)) in
          1.0 /. (1.38316e6 *. sqrt e_mid))
    in
    let inv_velocity_s_per_cm =
      Array.init (n_reg * g) (fun k -> base_inv_vel.(k mod g))
    in
    let mean_chord_cm =
      Option.value
        ~default:(Array.make n_reg 1.0)
        (get_float_array_opt json "mean_chord_cm")
    in
    let dancoff =
      match get_float_array_opt json "dancoff" with
      | Some arr when Array.length arr = n_reg * g -> arr
      | Some arr when Array.length arr = n_reg ->
        Array.init (n_reg * g) (fun k -> arr.(k / g))
      | _ -> Array.make (n_reg * g) 0.2
    in
    let* escape_xs =
      Result.map_error
        (fun e -> Atome_error.App.Escape_xs e)
        (Escape_xs.compute_escape_xs
           ~bell_factor:(get_float_default json "bell_factor" 1.2)
           ~mean_chord_cm
           ~dancoff
           ~n_groups:g)
    in
    let delayed_lambda_s_inv =
      match
        List.find_map
          (fun (gn : Gendf.gendf_nuclide) ->
            match gn.delayed_lambda_s_inv with
            | Some arr when Array.length arr > 0 -> Some (Units.s_inv_array arr)
            | _ -> None)
          gnucs
      with
      | Some arr -> arr
      | None -> Pipeline_ingest.jeff_default_delayed_lambda
    in
    let i_del = Array.length delayed_lambda_s_inv in
    let decay_files =
      List.map (resolve_rel base_dir) (get_string_list json "decay_files")
    in
    let indep_yield_files =
      List.map (resolve_rel base_dir) (get_string_list json "indep_yield_files")
    in
    let cum_yield_files =
      List.map (resolve_rel base_dir) (get_string_list json "cum_yield_files")
    in
    let sf_yield_files =
      List.map (resolve_rel base_dir) (get_string_list json "sf_yield_files")
    in
    let d_tbl = Hashtbl.create 32 in
    List.iter
      (fun p ->
        if Sys.file_exists p
        then (
          match Mf8_mt457.parse_file ~log p with
          | Ok items ->
            List.iter
              (fun (dd : Mf8_mt457.decay_data) ->
                Hashtbl.replace d_tbl (Nuclide_id.to_int dd.zai) dd)
              items
          | Error _ -> ()))
      decay_files;
    let load_yields ~target_mt tbl files =
      List.iter
        (fun p ->
          if Sys.file_exists p
          then (
            match Mf8_mt454_459.parse_file ~target_mt p with
            | Ok items ->
              List.iter
                (fun (y : Mf8_mt454_459.yield_table) ->
                  Hashtbl.replace tbl (Nuclide_id.to_int y.zai) y)
                items
            | Error _ -> ()))
        files
    in
    let iy_tbl = Hashtbl.create 16 in
    let cy_tbl = Hashtbl.create 16 in
    let sf_tbl = Hashtbl.create 16 in
    load_yields ~target_mt:454 iy_tbl indep_yield_files;
    load_yields ~target_mt:459 cy_tbl cum_yield_files;
    List.iter
      (fun p ->
        if Sys.file_exists p
        then (
          let parsed =
            match Mf8_mt454_459.parse_file ~target_mt:454 p with
            | Ok (_ :: _ as items) -> Ok items
            | _ -> Mf8_mt454_459.parse_file ~target_mt:459 p
          in
          match parsed with
          | Ok items ->
            List.iter
              (fun (y : Mf8_mt454_459.yield_table) ->
                Hashtbl.replace sf_tbl (Nuclide_id.to_int y.zai) y)
              items
          | Error _ -> ()))
      sf_yield_files;
    let empty_decay = { mode_id = [||]; target_zais = [||]; branching_ratios = [||] } in
    let empty_trans = { rx_id = [||]; target_zais = [||]; isomeric_ratios = [||] } in
    let empty_fy =
      { incident_energies_ev = [||]
      ; product_zais = [||]
      ; indep_yields = [||]
      ; cum_yields = [||]
      ; sf_product_zais = [||]
      ; sf_yields = [||]
      }
    in
    let to_bundle_csr (c : Gendf.csr_scatter) : csr_matrix =
      { n_rows = c.n_rows
      ; n_cols = c.n_cols
      ; indptr = c.indptr
      ; indices = c.indices
      ; values = c.values
      }
    in
    let nuclides =
      Array.of_list
        (List.map
           (fun (_, (gn : Gendf.gendf_nuclide), _, _, kappa_prompt_ev, kappa_decay_ev) ->
             let z = Nuclide_id.to_int gn.zai in
             let is_fiss =
               Array.exists (fun v -> v > 0.0) gn.chi_prompt
               || Pipeline_ingest.has_positive_xs gn g "fission"
               || Array.exists (fun v -> v > 0.0) gn.nu_prompt
             in
             let kappa_capture_ev =
               match Pipeline_ingest.default_kappa_capture_ev z with
               | Some ev -> Units.ev ev
               | None -> Units.ev 0.0
             in
             let decay_lambda_s_inv, lambda_sf_s_inv, decay_branching =
               match Hashtbl.find_opt d_tbl z with
               | Some dd ->
                 ( dd.decay_lambda
                 , dd.lambda_sf
                 , { mode_id = Array.map (fun m -> m.Mf8_mt457.mode_id) dd.modes
                   ; target_zais = Array.map (fun m -> m.Mf8_mt457.target_zai) dd.modes
                   ; branching_ratios =
                       Array.map (fun m -> m.Mf8_mt457.branching_ratio) dd.modes
                   } )
               | None -> Units.s_inv 0.0, Units.s_inv 0.0, empty_decay
             in
             let transmutation_branching =
               match Pipeline_ingest.build_transmutation_for_nuclide ~zai:z ~gn ~g [] with
               | Ok tb -> tb
               | Error _ -> empty_trans
             in
             let fission_yields =
               match
                 Mf8_mt454_459.merge_indep_cum
                   ~indep:(Hashtbl.find_opt iy_tbl z)
                   ~cum:(Hashtbl.find_opt cy_tbl z)
                   ~sf:(Hashtbl.find_opt sf_tbl z)
               with
               | Ok (inc_e, pz, iy, cy, sfpz, sfy) ->
                 { incident_energies_ev = inc_e
                 ; product_zais = pz
                 ; indep_yields = iy
                 ; cum_yields = cy
                 ; sf_product_zais = sfpz
                 ; sf_yields = sfy
                 }
               | Error _ -> empty_fy
             in
             let chi_delayed =
               if not is_fiss
               then Array.make (i_del * g) 0.0
               else if Array.length gn.chi_delayed = i_del * g
               then gn.chi_delayed
               else (
                 let arr = Array.make (i_del * g) 0.0 in
                 for d = 0 to i_del - 1 do
                   Array.blit gn.chi_prompt 0 arr (d * g) g
                 done;
                 arr)
             in
             let nu_delayed =
               if not is_fiss
               then Array.make (i_del * g) 0.0
               else (
                 match gn.nu_delayed_per_family with
                 | Some nd_fam when Array.length nd_fam = i_del * g -> nd_fam
                 | _ ->
                   let arr = Array.make (i_del * g) 0.0 in
                   for d = 0 to i_del - 1 do
                     for grp = 0 to g - 1 do
                       arr.((d * g) + grp) <- gn.nu_delayed.(grp) /. float_of_int i_del
                     done
                   done;
                   arr)
             in
             let scatter_l =
               if Array.length gn.scatter_l >= l_max + 1
               then Array.map to_bundle_csr gn.scatter_l
               else
                 Array.init (l_max + 1) (fun l ->
                   if l < Array.length gn.scatter_l
                   then to_bundle_csr gn.scatter_l.(l)
                   else
                     { n_rows = g
                     ; n_cols = g
                     ; indptr = Array.make (g + 1) 0
                     ; indices = [||]
                     ; values = [||]
                     })
             in
             { zai = gn.zai
             ; atomic_mass_amu = gn.atomic_mass_amu
             ; decay_lambda_s_inv
             ; lambda_sf_s_inv
             ; kappa_prompt_ev
             ; kappa_decay_ev
             ; kappa_capture_ev
             ; sigma_inf = gn.sigma_inf
             ; f_factors = gn.f_factors
             ; scatter_l
             ; chi_prompt = gn.chi_prompt
             ; chi_matrix = Option.map to_bundle_csr gn.fission_chi_mat
             ; chi_delayed
             ; nu_prompt = gn.nu_prompt
             ; nu_delayed
             ; decay_branching
             ; transmutation_branching
             ; fission_yields
             })
           sorted)
    in
    let* covariances =
      if not with_cov
      then Ok [||]
      else (
        let tapes =
          List.filter_map
            (fun (_, _, tape_opt, endf_path, _, _) ->
              match tape_opt with
              | None -> None
              | Some t -> Some (endf_path, t))
            sorted
        in
        if tapes = []
        then Ok [||]
        else
          Result.map_error
            (fun e -> Atome_error.App.Covariance e)
            (Covariance.covariances_of_tapes
               ~log
               ~energy_bounds_ev:bounds_f
               ~nuclide_zais:
                 (List.map (fun (zai, _, _, _, _, _) -> Nuclide_id.to_int zai) sorted)
               tapes))
    in
    let thermal_scattering =
      Array.of_list
        (List.filter_map
           (fun (name, bound_zai, path) ->
             if not (Sys.file_exists path)
             then None
             else (
               let text = Endf_record.read_file_string path in
               match Mf7_thermal.parse_string text with
               | Ok (elastic, Some inelastic) ->
                 let mat : Mf7_thermal.thermal_material =
                   { name
                   ; preset = None
                   ; za = inelastic.za
                   ; awr = inelastic.awr
                   ; elastic
                   ; inelastic
                   }
                 in
                 let nt = Array.length temps_f in
                 let l0_arr =
                   Array.make
                     nt
                     { n_rows = g
                     ; n_cols = g
                     ; indptr = Array.make (g + 1) 0
                     ; indices = [||]
                     ; values = [||]
                     }
                 in
                 let l1_arr = Array.copy l0_arr in
                 let mutable ok = true in
                 for ti = 0 to nt - 1 do
                   match
                     Thermr.build_thermal_transfer
                       mat
                       ~temp_k:temps_f.(ti)
                       ~bounds_ev:bounds_f
                       ~max_l:(min 1 l_max)
                       ~e_max_ev:inelastic.e_max_ev
                       ()
                   with
                   | Ok res ->
                     if Array.length res.scatter_l > 0
                     then l0_arr.(ti) <- to_bundle_csr res.scatter_l.(0);
                     if Array.length res.scatter_l > 1
                     then l1_arr.(ti) <- to_bundle_csr res.scatter_l.(1)
                   | Error _ -> ok <- false
                 done;
                 if ok
                 then
                   Some
                     { name
                     ; bound_zai
                     ; temperatures_k = Array.copy temps_f
                     ; e_max_ev = inelastic.e_max_ev
                     ; scatter_l0_by_t = l0_arr
                     ; scatter_l1_by_t = l1_arr
                     }
                 else None
               | _ -> None))
           tsl_entries)
    in
    let eff_upscatter = allow_upscatter || Array.length thermal_scattering > 0 in
    let bundle =
      { meta =
          { library_id
          ; sha256_provenance = sha_prov
          ; njoy_version = "native-oxcaml-" ^ Atome_endf.version
          ; openmc_version = "none"
          ; hdf5_version = Hdf5.libversion ()
          ; energy_bounds_ev = bounds_q
          ; delayed_lambda_s_inv
          ; legendre_order_max = l_max
          ; allow_upscatter = eff_upscatter
          ; temperature_grid_k = temps_k
          ; sigma0_grid_b = sigma0_b
          ; region_ids
          ; rx_names = Gendf.rx_names
          ; rx_ss_names = Gendf.rx_ss_names
          }
      ; inv_velocity_s_per_cm
      ; escape_xs
      ; decay_heat = Pipeline_config.default_ans51_decay_heat
      ; sph_factors = [||]
      ; pin_form_factors = [||]
      ; nuclides
      ; region_nuclides = [||]
      ; covariances
      ; thermal_scattering
      }
    in
    Result.map_error
      (fun e -> Atome_error.App.Writer e)
      (Writer.write_bundle ~out_dir bundle))
;;
