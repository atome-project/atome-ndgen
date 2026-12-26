(* SPDX-License-Identifier: MIT *)

open Atome_units
open Atome_endf
open Types
open Import

(* - internal helpers section - *)

let ( let* ) = Result.bind

let get_string_opt json key =
  match json with
  | `Assoc kv ->
    (match List.assoc_opt key kv with
     | Some (`String s) -> Some s
     | _ -> None)
  | _ -> None
;;

let get_float_default json key def =
  match json with
  | `Assoc kv ->
    (match List.assoc_opt key kv with
     | Some (`Float f) -> f
     | Some (`Int i) -> float_of_int i
     | _ -> def)
  | _ -> def
;;

let get_int_default json key def =
  match json with
  | `Assoc kv ->
    (match List.assoc_opt key kv with
     | Some (`Int i) -> i
     | _ -> def)
  | _ -> def
;;

let get_bool_default json key def =
  match json with
  | `Assoc kv ->
    (match List.assoc_opt key kv with
     | Some (`Bool b) -> b
     | _ -> def)
  | _ -> def
;;

let get_string_list json key =
  match json with
  | `Assoc kv ->
    (match List.assoc_opt key kv with
     | Some (`List xs) ->
       List.filter_map
         (function
           | `String s -> Some s
           | _ -> None)
         xs
     | _ -> [])
  | _ -> []
;;

let get_float_array_opt json key =
  match json with
  | `Assoc kv ->
    (match List.assoc_opt key kv with
     | Some (`List xs) ->
       let arr =
         xs
         |> List.filter_map (function
           | `Float f -> Some f
           | `Int i -> Some (float_of_int i)
           | _ -> None)
         |> Array.of_list
       in
       if Array.length arr > 0 then Some arr else None
     | _ -> None)
  | _ -> None
;;

let resolve_rel base_dir p =
  if Filename.is_relative p then Filename.concat base_dir p else p
;;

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

type compiled_endf =
  { mat : int
  ; zai : Nuclide_id.t
  ; awr : float
  ; q_fission_ev : float
  ; kappa_prompt_ev : Units.ev Units.qty
  ; kappa_decay_ev : Units.ev Units.qty
  ; recon : Reconr.reconstructed_nuclide
  ; broadened : (Units.kelvin Units.qty * Reconr.reconstructed_nuclide) array
  ; urr_by_temp : Njoy_pipeline.prob_table array array
  ; urr_lssf : int
  ; mf3 : Mf3_xs.mf3_section list
  ; nubars : Mf1_nubar.nubar_section list
  ; mf4 : Mf4_angle.mf4_section list
  ; mf5 : Mf5_energy.mf5_section list
  ; mf6 : Mf6_correlated.mf6_section list
  ; mf3x : Mf3x_cov.cov_section list
  ; endf_path : string
  }

let extract_tape_identity
  (tape : Endf_record.tape)
  (mf2_opt : Mf2_resonance.mf2_section option)
  : (int * Nuclide_id.t * float, Atome_error.App.t) result
  =
  let liso_tbl = Endf_record.collect_mat_liso_tape tape in
  let n = Endf_record.tape_length tape in
  let find_head pred =
    let mutable found = None in
    let mutable i = 0 in
    while i < n && Option.is_none found do
      if pred tape.mf.(i) tape.mt.(i)
      then (
        match Endf_record.parse_cont_tape tape i with
        | Ok h when h.c1 > 0.0 -> found <- Some h
        | _ -> ());
      i <- i + 1
    done;
    found
  in
  let head_opt =
    match find_head (fun mf mt -> mf = 1 && mt = 451) with
    | Some _ as h -> h
    | None ->
      (match find_head (fun mf mt -> mf = 3 && mt > 0) with
       | Some _ as h -> h
       | None -> find_head (fun mf mt -> mf = 2 && mt = 151))
  in
  match head_opt with
  | Some h ->
    let mat = h.mat in
    let za = int_of_float (Float.round h.c1) in
    let liso = Option.value ~default:0 (Hashtbl.find_opt liso_tbl mat) in
    let* id =
      Result.map_error
        (fun e -> Atome_error.App.Endf e)
        (Endf_record.za_liso_to_nuclide_id ~za ~liso)
    in
    let awr =
      if h.c2 > 0.0
      then h.c2
      else (
        match mf2_opt with
        | Some s when s.awr > 0.0 -> s.awr
        | _ -> 1.0)
    in
    Ok (mat, id, Float.max 1.0 awr)
  | None ->
    (match mf2_opt with
     | Some s -> Ok (Nuclide_id.to_int s.zai / 10, s.zai, Float.max 1.0 s.awr)
     | None ->
       Error
         (Atome_error.App.Pipeline
            (Config_json_error
               { path = ""
               ; detail = "ENDF tape contains no MF=1/451, MF=2, or MF=3 header"
               })))
;;

let compile_one_endf ~inner_dom ~recon_cfg ~broad_cfg ~purr_cfg (path : string)
  : (compiled_endf, Atome_error.App.t) result
  =
  let wrap_app f r = Result.map_error f r in
  let text = Endf_record.read_file_string path in
  let* tape = wrap_app (fun e -> Atome_error.App.Endf e) (Endf_record.read_tape text) in
  let* mf2_secs =
    wrap_app (fun e -> Atome_error.App.Mf2_resonance e) (Mf2_resonance.parse_tape tape)
  in
  let* mf3_secs =
    wrap_app (fun e -> Atome_error.App.Endf_tab e) (Mf3_xs.parse_tape tape)
  in
  let* nubars = wrap_app (fun e -> Atome_error.App.Mf456 e) (Mf1_nubar.parse_tape tape) in
  let* mf4 = wrap_app (fun e -> Atome_error.App.Mf456 e) (Mf4_angle.parse_tape tape) in
  let* mf5 = wrap_app (fun e -> Atome_error.App.Mf456 e) (Mf5_energy.parse_tape tape) in
  let* mf6 =
    wrap_app (fun e -> Atome_error.App.Mf456 e) (Mf6_correlated.parse_tape tape)
  in
  let* mf3x = wrap_app (fun e -> Atome_error.App.Endf e) (Mf3x_cov.parse_tape tape) in
  let mf2_opt =
    match mf2_secs with
    | [] -> None
    | s :: _ -> Some s
  in
  let* mat, zai, awr =
    if Option.is_none mf2_opt && mf3_secs = []
    then
      Error
        (Atome_error.App.Pipeline
           (Config_json_error { path; detail = "ENDF tape contains no MF=2 or MF=3 data" }))
    else extract_tape_identity tape mf2_opt
  in
  let kappa_prompt_ev, kappa_decay_ev, q_fission_ev =
    match Mf1_mt458.parse_string text with
    | Ok (fe :: _) ->
      ( fe.kappa_prompt
      , fe.kappa_decay
      , Units.to_float fe.kappa_prompt +. Units.to_float fe.kappa_decay )
    | _ -> Units.ev 0.0, Units.ev 0.0, 0.0
  in
  let* recon =
    wrap_app
      (fun e -> Atome_error.App.Reconr e)
      (Reconr.reconstruct_resolved_par
         ~domains:inner_dom
         ~mf2:mf2_opt
         ~mf3:mf3_secs
         ~cfg:recon_cfg)
  in
  let* broadened =
    wrap_app
      (fun e -> Atome_error.App.Broadr e)
      (Broadr.broaden_temperatures_par
         ~domains:inner_dom
         ~awr
         ~t_ref_k:0.0
         ~cfg:broad_cfg
         recon)
  in
  let nt = Array.length broad_cfg.temps_k in
  let urr_by_temp = Array.make nt [||] in
  let* () =
    match mf2_opt with
    | Some s
      when Array.length s.unresolved > 0 && Array.length s.unresolved.(0).groups > 0 ->
      let ur = s.unresolved.(0) in
      let rec fill_u ti =
        if ti >= nt
        then Ok ()
        else (
          let tk = Units.to_float broad_cfg.temps_k.(ti) in
          match
            Purr.generate_urr_tables ~zai ~temp_idx:ti ~temp_k:tk ~cfg:purr_cfg ur
          with
          | Error e -> Error (Atome_error.App.Purr e)
          | Ok tbls ->
            urr_by_temp.(ti) <- tbls;
            fill_u (ti + 1))
      in
      fill_u 0
    | _ -> Ok ()
  in
  let urr_lssf =
    match mf2_opt with
    | Some s when Array.length s.unresolved > 0 -> s.unresolved.(0).lssf
    | _ -> 0
  in
  Ok
    { mat
    ; zai
    ; awr
    ; q_fission_ev
    ; kappa_prompt_ev
    ; kappa_decay_ev
    ; recon
    ; broadened
    ; urr_by_temp
    ; urr_lssf
    ; mf3 = mf3_secs
    ; nubars
    ; mf4
    ; mf5
    ; mf6
    ; mf3x
    ; endf_path = path
    }
;;

let preparse_and_count_res (path : string) : (int, Atome_error.App.t) result =
  let wrap_app f r = Result.map_error f r in
  let text = Endf_record.read_file_string path in
  let* tape = wrap_app (fun e -> Atome_error.App.Endf e) (Endf_record.read_tape text) in
  let* mf2_secs =
    wrap_app (fun e -> Atome_error.App.Mf2_resonance e) (Mf2_resonance.parse_tape tape)
  in
  let* mf3_secs =
    wrap_app (fun e -> Atome_error.App.Endf_tab e) (Mf3_xs.parse_tape tape)
  in
  let* _ = wrap_app (fun e -> Atome_error.App.Mf456 e) (Mf1_nubar.parse_tape tape) in
  let* _ = wrap_app (fun e -> Atome_error.App.Mf456 e) (Mf4_angle.parse_tape tape) in
  let* _ = wrap_app (fun e -> Atome_error.App.Mf456 e) (Mf5_energy.parse_tape tape) in
  let* _ = wrap_app (fun e -> Atome_error.App.Mf456 e) (Mf6_correlated.parse_tape tape) in
  let* _ = wrap_app (fun e -> Atome_error.App.Endf e) (Mf3x_cov.parse_tape tape) in
  let mf2_opt =
    match mf2_secs with
    | [] -> None
    | s :: _ -> Some s
  in
  let* _ =
    if Option.is_none mf2_opt && mf3_secs = []
    then
      Error
        (Atome_error.App.Pipeline
           (Config_json_error { path; detail = "ENDF tape contains no MF=2 or MF=3 data" }))
    else extract_tape_identity tape mf2_opt
  in
  let n_res =
    List.fold_left
      (fun acc (s : Mf2_resonance.mf2_section) ->
        Array.fold_left
          (fun a (rr : Mf2_resonance.resolved_range) ->
            let lw_cnt =
              Array.fold_left
                (fun b (lw : Mf2_resonance.l_wave) ->
                  b + Array.length lw.resonances_bw + Array.length lw.resonances_rm)
                0
                rr.l_waves
            in
            let rml_cnt =
              match rr.rml with
              | None -> 0
              | Some rml ->
                Array.fold_left
                  (fun b (sg : Mf2_resonance.rml_spin_group) ->
                    b + Array.length sg.resonances)
                  0
                  rml.spin_groups
            in
            a + lw_cnt + rml_cnt)
          acc
          s.resolved)
      0
      mf2_secs
  in
  Ok n_res
;;

let partition_and_compile_endf
  ~(total_dom : int)
  ~(files : string list)
  ~(run_file : inner_dom:int -> string -> ('a, Atome_error.App.t) result)
  : ('a list * int * int, Atome_error.App.t) result
  =
  let n_files = List.length files in
  let pre_dom = min n_files total_dom in
  let pre_res =
    Par.map
      ~domains:pre_dom
      (fun p ->
        preparse_and_count_res p
        |> Result.map_error (fun e ->
          Atome_error.App.File_context { path = p; cause = e }))
      (Iarray.of_list files)
  in
  let rec collect_pre i paths acc_light acc_heavy =
    match paths with
    | [] -> Ok (List.rev acc_light, List.rev acc_heavy)
    | p :: rest ->
      (match pre_res.(i) with
       | Error exn ->
         Error (Atome_error.App.Pipeline (Build_io_error (Printexc.to_string exn)))
       | Ok (Error e) -> Error e
       | Ok (Ok n_res) ->
         if n_res >= 300
         then collect_pre (i + 1) rest acc_light (p :: acc_heavy)
         else collect_pre (i + 1) rest (p :: acc_light) acc_heavy)
  in
  let* light, heavy = collect_pre 0 files [] [] in
  let light_dom = min (List.length light) total_dom in
  let* light_items =
    if light = []
    then Ok []
    else (
      let res =
        Par.map
          ~domains:light_dom
          (fun p -> run_file ~inner_dom:1 p)
          (Iarray.of_list light)
      in
      let rec collect_l i acc =
        if i >= Array.length res
        then Ok (List.rev acc)
        else (
          match res.(i) with
          | Ok (Ok item) -> collect_l (i + 1) (item :: acc)
          | Ok (Error e) -> Error e
          | Error exn ->
            Error (Atome_error.App.Pipeline (Build_io_error (Printexc.to_string exn))))
      in
      collect_l 0 [])
  in
  let rec run_heavy ps acc =
    match ps with
    | [] -> Ok (List.rev acc)
    | p :: rest ->
      let* item = run_file ~inner_dom:total_dom p in
      run_heavy rest (item :: acc)
  in
  let* heavy_items = run_heavy heavy [] in
  Ok (light_items @ heavy_items, max 1 light_dom, if heavy = [] then 1 else total_dom)
;;

let default_temp_grid = [| 293.6; 600.0; 900.0; 1200.0; 1500.0 |]
let default_sigma0_grid = [| 1.0e10; 1.0e4; 1.0e3; 1.0e2; 1.0e1; 1.0 |]

let load_json_config ~cfg_path =
  try Ok (Yojson.Safe.from_file cfg_path) with
  | Yojson.Json_error msg ->
    Error (Atome_error.App.Pipeline (Config_json_error { path = cfg_path; detail = msg }))
  | Sys_error msg -> Error (Atome_error.App.Pipeline (Build_io_error msg))
;;

let hash_files paths =
  let sorted = List.sort String.compare paths in
  let ctx =
    List.fold_left
      (fun acc p ->
        let ic = open_in_bin p in
        let buf = Bytes.create 65_536 in
        Fun.protect
          ~finally:(fun () -> close_in ic)
          (fun () ->
            let rec feed c =
              let n = input ic buf 0 65_536 in
              if n > 0 then feed (Digestif.SHA256.feed_bytes c buf ~off:0 ~len:n) else c
            in
            feed acc))
      (Digestif.SHA256.init ())
      sorted
  in
  Digestif.SHA256.(get ctx |> to_hex)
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
      compile_one_endf ~inner_dom ~recon_cfg ~broad_cfg ~purr_cfg p
      |> Result.map_error (fun e -> Atome_error.App.File_context { path = p; cause = e })
    in
    let* compiled, _outer_dom, _inner_dom =
      partition_and_compile_endf ~total_dom ~files:endf_files ~run_file
    in
    let sorted =
      List.sort
        (fun a b -> Int.compare (Nuclide_id.to_int a.zai) (Nuclide_id.to_int b.zai))
        compiled
    in
    let union_f =
      build_union_grid (List.map (fun c -> c.recon.total.grid.energies_ev) sorted)
    in
    let ce_nuclides =
      Array.of_list
        (List.map
           (fun c ->
             let local_es = c.recon.total.grid.energies_ev in
             let union_grid_idx = build_union_idx union_f local_es in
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
             { Ce_types.zai = c.zai
             ; awr = c.awr
             ; q_fission_ev = Units.ev c.q_fission_ev
             ; energy_grid_ev = Units.ev_array local_es
             ; union_grid_idx
             ; temps
             ; nubar = build_ce_nubar c.nubars
             ; mf4 = build_ce_mf4 c.mf4
             ; mf5 = build_ce_mf5 c.mf5
             ; mf6 = build_ce_mf6 c.mf6
             })
           sorted)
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
      Option.value
        ~default:Synthetic.ecco33_bounds_ev
        (get_float_array_opt json "energy_bounds_ev")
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
      match compile_one_endf ~inner_dom ~recon_cfg ~broad_cfg ~purr_cfg p with
      | Error e -> Error (Atome_error.App.File_context { path = p; cause = e })
      | Ok c ->
        let weight_mode =
          match Nuclide_id.to_int c.zai / 10 with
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
        let groupr_cfg_local =
          { Njoy_pipeline.energy_bounds_ev = bq
          ; legendre_order_max = l_max
          ; weight_mode
          ; temps_k = ts
          ; sigma0_b = s0s
          }
        in
        let temps =
          Array.mapi
            (fun ti (tk, xs) ->
              { Groupr.temp_k = tk; xs; urr_tables = c.urr_by_temp.(ti) })
            c.broadened
        in
        let ni =
          { Groupr.zai = c.zai
          ; awr = c.awr
          ; temps
          ; nubars = c.nubars
          ; mf4 = c.mf4
          ; mf5 = c.mf5
          ; mf6 = c.mf6
          }
        in
        (match
           Groupr.collapse_nuclide
             ~log:Atome_log.noop
             ~mf3:c.mf3
             ~urr_lssf:c.urr_lssf
             ~cfg:groupr_cfg_local
             ni
         with
         | Error e ->
           Error
             (Atome_error.App.File_context { path = p; cause = Atome_error.App.Groupr e })
         | Ok gn ->
           let tape_opt =
             if (not with_cov) || c.mf3x = []
             then None
             else (
               let za = Nuclide_id.to_int c.zai / 10 in
               let broadened_t0 =
                 if Array.length c.broadened > 0 then Some (snd c.broadened.(0)) else None
               in
               let mf5_fission =
                 List.find_opt (fun (s : Mf5_energy.mf5_section) -> s.mt = 18) c.mf5
               in
               let xs_ctx : Errorr_native.weight_context =
                 { iwt4 = Njoy_pipeline.default_iwt4_params
                 ; broadened_t0
                 ; mf3 = c.mf3
                 ; nubars = c.nubars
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
                    ~mat:c.mat
                    ~za
                    ~awr:c.awr
                    ~temp_k:tf.(0)
                    ~energy_bounds_ev:bf
                    c.mf3x))
           in
           Ok (c.zai, gn, tape_opt, c.endf_path, c.kappa_prompt_ev, c.kappa_decay_ev))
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
             ; decay_lambda_s_inv = Units.s_inv 0.0
             ; lambda_sf_s_inv = Units.s_inv 0.0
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
             ; decay_branching = empty_decay
             ; transmutation_branching = empty_trans
             ; fission_yields = empty_fy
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
          ; allow_upscatter = false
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
      }
    in
    Result.map_error
      (fun e -> Atome_error.App.Writer e)
      (Writer.write_bundle ~out_dir bundle))
;;
