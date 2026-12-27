(* SPDX-License-Identifier: MIT *)

open Atome_units
open Atome_endf

(* - types section - *)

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

(* - JSON helpers section - *)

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
           | `Assoc obj ->
             (match List.assoc_opt "path" obj with
              | Some (`String s) -> Some s
              | _ -> None)
           | _ -> None)
         xs
     | _ -> [])
  | _ -> []
;;

let get_tsl_entries json key =
  match json with
  | `Assoc kv ->
    (match List.assoc_opt key kv with
     | Some (`List xs) ->
       List.filter_map
         (function
           | `Assoc obj ->
             (match
                ( List.assoc_opt "name" obj
                , List.assoc_opt "bound_zai" obj
                , List.assoc_opt "path" obj )
              with
              | Some (`String name), Some (`Int bound_zai), Some (`String path) ->
                Some (name, bound_zai, path)
              | _ -> None)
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

(* - ENDF parsing helpers section - *)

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

type parsed_endf_base =
  { mat : int
  ; zai : Nuclide_id.t
  ; awr : float
  ; q_fission_ev : float
  ; kappa_prompt_ev : Units.ev Units.qty
  ; kappa_decay_ev : Units.ev Units.qty
  ; mf2_opt : Mf2_resonance.mf2_section option
  ; mf3 : Mf3_xs.mf3_section list
  ; nubars : Mf1_nubar.nubar_section list
  ; mf4 : Mf4_angle.mf4_section list
  ; mf5 : Mf5_energy.mf5_section list
  ; mf6 : Mf6_correlated.mf6_section list
  ; mf3x : Mf3x_cov.cov_section list
  ; urr_lssf : int
  ; endf_path : string
  }

let parse_kappa_from_tape (tape : Endf_record.tape)
  : Units.ev Units.qty * Units.ev Units.qty * float
  =
  let n = Endf_record.tape_length tape in
  let mutable has_458 = false in
  for i = 0 to n - 1 do
    if tape.mf.(i) = 1 && tape.mt.(i) = 458 then has_458 <- true
  done;
  if not has_458
  then Units.ev 0.0, Units.ev 0.0, 0.0
  else (
    let buf = Buffer.create 2048 in
    for i = 0 to n - 1 do
      if tape.mf.(i) = 1 && (tape.mt.(i) = 451 || tape.mt.(i) = 458)
      then (
        let s = tape.line_start.(i) in
        let e = tape.line_end.(i) in
        Buffer.add_substring buf tape.text s (e - s);
        Buffer.add_char buf '\n')
    done;
    match Mf1_mt458.parse_string (Buffer.contents buf) with
    | Ok (fe :: _) ->
      ( fe.kappa_prompt
      , fe.kappa_decay
      , Units.to_float fe.kappa_prompt +. Units.to_float fe.kappa_decay )
    | _ -> Units.ev 0.0, Units.ev 0.0, 0.0)
;;

let parse_endf_base (path : string) : (parsed_endf_base, Atome_error.App.t) result =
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
  let kappa_prompt_ev, kappa_decay_ev, q_fission_ev = parse_kappa_from_tape tape in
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
    ; mf2_opt
    ; mf3 = mf3_secs
    ; nubars
    ; mf4
    ; mf5
    ; mf6
    ; mf3x
    ; urr_lssf
    ; endf_path = path
    }
;;

let compile_one_endf ~inner_dom ~recon_cfg ~broad_cfg ~purr_cfg (path : string)
  : (compiled_endf, Atome_error.App.t) result
  =
  let wrap_app f r = Result.map_error f r in
  let* b = parse_endf_base path in
  let* recon =
    wrap_app
      (fun e -> Atome_error.App.Reconr e)
      (Reconr.reconstruct_resolved_par
         ~domains:inner_dom
         ~mf2:b.mf2_opt
         ~mf3:b.mf3
         ~cfg:recon_cfg)
  in
  let* broadened =
    wrap_app
      (fun e -> Atome_error.App.Broadr e)
      (Broadr.broaden_temperatures_par
         ~domains:inner_dom
         ~awr:b.awr
         ~t_ref_k:0.0
         ~cfg:broad_cfg
         recon)
  in
  let nt = Array.length broad_cfg.temps_k in
  let urr_by_temp = Array.make nt [||] in
  let* () =
    match b.mf2_opt with
    | Some s
      when Array.length s.unresolved > 0 && Array.length s.unresolved.(0).groups > 0 ->
      let ur = s.unresolved.(0) in
      let rec fill_u ti =
        if ti >= nt
        then Ok ()
        else (
          let tk = Units.to_float broad_cfg.temps_k.(ti) in
          match
            Purr.generate_urr_tables ~zai:b.zai ~temp_idx:ti ~temp_k:tk ~cfg:purr_cfg ur
          with
          | Error e -> Error (Atome_error.App.Purr e)
          | Ok tbls ->
            urr_by_temp.(ti) <- tbls;
            fill_u (ti + 1))
      in
      fill_u 0
    | _ -> Ok ()
  in
  Ok
    { mat = b.mat
    ; zai = b.zai
    ; awr = b.awr
    ; q_fission_ev = b.q_fission_ev
    ; kappa_prompt_ev = b.kappa_prompt_ev
    ; kappa_decay_ev = b.kappa_decay_ev
    ; recon
    ; broadened
    ; urr_by_temp
    ; urr_lssf = b.urr_lssf
    ; mf3 = b.mf3
    ; nubars = b.nubars
    ; mf4 = b.mf4
    ; mf5 = b.mf5
    ; mf6 = b.mf6
    ; mf3x = b.mf3x
    ; endf_path = b.endf_path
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
