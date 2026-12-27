(* SPDX-License-Identifier: MIT *)

open Atome_units
module E = Atome_error.Ce_validate

(* - internal helpers section - *)

exception Read_err of E.t

let fail e = raise_notrace (Read_err e)

let field json key =
  match json with
  | `Assoc kv ->
    (match List.assoc_opt key kv with
     | Some v -> v
     | None -> fail (E.Manifest_error ("missing field " ^ key)))
  | _ -> fail (E.Manifest_error "manifest is not a JSON object")
;;

let j_string key = function
  | `String s -> s
  | _ -> fail (E.Manifest_error (key ^ " is not a string"))
;;

let sha256_file path =
  let ic = open_in_bin path in
  let buf = Bytes.create 65_536 in
  Fun.protect
    ~finally:(fun () -> close_in ic)
    (fun () ->
      let rec feed ctx =
        let n = input ic buf 0 65_536 in
        if n > 0 then feed (Digestif.SHA256.feed_bytes ctx buf ~off:0 ~len:n) else ctx
      in
      feed (Digestif.SHA256.init ()) |> Digestif.SHA256.get |> Digestif.SHA256.to_hex)
;;

let temp_key tk = Printf.sprintf "T_%.6g" tk

(* - functions section - *)

let read_ce_bundle (dir : string) : (Ce_types.ce_bundle, E.t) result =
  try
    let manifest_path = Filename.concat dir "manifest.json" in
    let h5_path = Filename.concat dir "bundle.h5" in
    let json = Yojson.Safe.from_file manifest_path in
    let schema = j_string "schema_version" (field json "schema_version") in
    if schema <> Ce_types.schema_version
    then fail (E.Manifest_error ("unexpected schema_version: " ^ schema));
    let expected_sha = j_string "bundle_sha256" (field json "bundle_sha256") in
    let got_sha = sha256_file h5_path in
    if expected_sha <> got_sha
    then fail (E.Checksum_mismatch { expected = expected_sha; got = got_sha });
    let bundle =
      Hdf5.with_readonly_file h5_path (fun fid ->
        let library_id = (Hdf5.read_strings fid "/meta/library_id").(0) in
        let compiler_version = (Hdf5.read_strings fid "/meta/compiler_version").(0) in
        let sha256_provenance = (Hdf5.read_strings fid "/meta/sha256_provenance").(0) in
        let temps_f = Hdf5.read_f64_flat fid "/meta/temperature_grid_k" in
        let zais = Hdf5.read_int_flat fid "/meta/nuclide_zais" in
        let union_f = Hdf5.read_f64_flat fid "/meta/union_energy_grid_ev" in
        let nuclides =
          Array.map
            (fun zi ->
              let z = zi / 10000 in
              let a = zi mod 10000 / 10 in
              let isomer = zi mod 10 in
              let zai =
                match Nuclide_id.make ~z ~a ~isomer with
                | Ok id -> id
                | Error _ -> fail (E.Manifest_error (Printf.sprintf "invalid ZAI %d" zi))
              in
              let pfx = "/nuclides/" ^ Nuclide_id.to_hdf5_group zai in
              let awr = (Hdf5.read_f64_flat fid (pfx ^ "/awr")).(0) in
              let q_fission_ev =
                Units.ev (Hdf5.read_f64_flat fid (pfx ^ "/q_fission_ev")).(0)
              in
              let es = Hdf5.read_f64_flat fid (pfx ^ "/energy_grid_ev") in
              let union_grid_idx = Hdf5.read_int_flat fid (pfx ^ "/union_grid_idx") in
              let temps =
                Array.map
                  (fun tk ->
                    let tpfx = pfx ^ "/" ^ temp_key tk in
                    let mts = Hdf5.read_int_flat fid (tpfx ^ "/mt_list") in
                    let xs_by_mt =
                      Array.map
                        (fun mt ->
                          let arr =
                            Hdf5.read_f64_flat fid (Printf.sprintf "%s/xs/%d" tpfx mt)
                          in
                          mt, arr)
                        mts
                    in
                    let upfx = tpfx ^ "/urr" in
                    let urr =
                      if not (Hdf5.exists fid (upfx ^ "/n_bins"))
                      then None
                      else (
                        let n_bins = (Hdf5.read_int_flat fid (upfx ^ "/n_bins")).(0) in
                        let ue = Hdf5.read_f64_flat fid (upfx ^ "/e_grid_ev") in
                        Some
                          { Ce_types.e_grid_ev = Units.ev_array ue
                          ; n_bins
                          ; prob = Hdf5.read_f64_flat fid (upfx ^ "/prob")
                          ; tot_b = Hdf5.read_f64_flat fid (upfx ^ "/tot")
                          ; ela_b = Hdf5.read_f64_flat fid (upfx ^ "/ela")
                          ; fis_b = Hdf5.read_f64_flat fid (upfx ^ "/fis")
                          ; cap_b = Hdf5.read_f64_flat fid (upfx ^ "/cap")
                          })
                    in
                    { Ce_types.temp_k = Units.kelvin tk; xs_by_mt; urr })
                  temps_f
              in
              let read_tab name : Atome_endf.Endf_tab.tab1 option =
                let npfx = pfx ^ "/nubar/" ^ name in
                if not (Hdf5.exists fid (npfx ^ "/x"))
                then None
                else (
                  let x = Hdf5.read_f64_flat fid (npfx ^ "/x") in
                  let y = Hdf5.read_f64_flat fid (npfx ^ "/y") in
                  let regions =
                    if Hdf5.exists fid (npfx ^ "/nbt")
                       && Hdf5.exists fid (npfx ^ "/interp")
                    then (
                      let nbt = Hdf5.read_int_flat fid (npfx ^ "/nbt") in
                      let interp = Hdf5.read_int_flat fid (npfx ^ "/interp") in
                      let nr = min (Array.length nbt) (Array.length interp) in
                      Array.init nr (fun i ->
                        let law =
                          Option.value
                            ~default:Atome_endf.Endf_tab.Lin_lin
                            (Atome_endf.Endf_tab.law_of_int interp.(i))
                        in
                        { Atome_endf.Endf_tab.nbt = nbt.(i); law }))
                    else
                      [| { Atome_endf.Endf_tab.nbt = Array.length x
                         ; law = Atome_endf.Endf_tab.Lin_lin
                         }
                      |]
                  in
                  Some
                    { Atome_endf.Endf_tab.c1 = 0.0
                    ; c2 = 0.0
                    ; l1 = 0
                    ; l2 = 0
                    ; regions
                    ; x
                    ; y
                    })
              in
              let nubar =
                let total = read_tab "total" in
                let prompt = read_tab "prompt" in
                let delayed = read_tab "delayed" in
                match total, prompt, delayed with
                | None, None, None -> None
                | _ -> Some { Ce_types.total; prompt; delayed }
              in
              let mf4 =
                if not (Hdf5.exists fid (pfx ^ "/mf4/mt_list"))
                then [||]
                else (
                  let mts = Hdf5.read_int_flat fid (pfx ^ "/mf4/mt_list") in
                  Array.map
                    (fun mt ->
                      let mpfx = Printf.sprintf "%s/mf4/mt_%d" pfx mt in
                      let frame_lab =
                        (Hdf5.read_int_flat fid (mpfx ^ "/frame_lab")).(0) <> 0
                      in
                      let energies_ev =
                        if Hdf5.exists fid (mpfx ^ "/energies_ev")
                        then
                          Units.ev_array (Hdf5.read_f64_flat fid (mpfx ^ "/energies_ev"))
                        else [||]
                      in
                      let payload =
                        if Hdf5.exists fid (mpfx ^ "/payload")
                        then Hdf5.read_f64_flat fid (mpfx ^ "/payload")
                        else [||]
                      in
                      { Ce_types.mt; frame_lab; energies_ev; payload })
                    mts)
              in
              let mf5 =
                if not (Hdf5.exists fid (pfx ^ "/mf5/mt_list"))
                then [||]
                else (
                  let mts = Hdf5.read_int_flat fid (pfx ^ "/mf5/mt_list") in
                  Array.map
                    (fun mt ->
                      let mpfx = Printf.sprintf "%s/mf5/mt_%d" pfx mt in
                      let law = (Hdf5.read_int_flat fid (mpfx ^ "/law")).(0) in
                      let energies_ev =
                        if Hdf5.exists fid (mpfx ^ "/energies_ev")
                        then
                          Units.ev_array (Hdf5.read_f64_flat fid (mpfx ^ "/energies_ev"))
                        else [||]
                      in
                      let payload =
                        if Hdf5.exists fid (mpfx ^ "/payload")
                        then Hdf5.read_f64_flat fid (mpfx ^ "/payload")
                        else [||]
                      in
                      ({ Ce_types.mt; law; energies_ev; payload }
                       : Ce_types.ce_energy_dist))
                    mts)
              in
              let mf6 =
                if not (Hdf5.exists fid (pfx ^ "/mf6/mt_list"))
                then [||]
                else (
                  let mts = Hdf5.read_int_flat fid (pfx ^ "/mf6/mt_list") in
                  Array.map
                    (fun mt ->
                      let mpfx = Printf.sprintf "%s/mf6/mt_%d" pfx mt in
                      let law = (Hdf5.read_int_flat fid (mpfx ^ "/law")).(0) in
                      let energies_ev =
                        if Hdf5.exists fid (mpfx ^ "/energies_ev")
                        then
                          Units.ev_array (Hdf5.read_f64_flat fid (mpfx ^ "/energies_ev"))
                        else [||]
                      in
                      let payload =
                        if Hdf5.exists fid (mpfx ^ "/payload")
                        then Hdf5.read_f64_flat fid (mpfx ^ "/payload")
                        else [||]
                      in
                      { Ce_types.mt; law; energies_ev; payload })
                    mts)
              in
              { Ce_types.zai
              ; awr
              ; q_fission_ev
              ; energy_grid_ev = Units.ev_array es
              ; union_grid_idx
              ; temps
              ; nubar
              ; mf4
              ; mf5
              ; mf6
              })
            zais
        in
        let thermal_scattering =
          let names =
            match json with
            | `Assoc kv ->
              (match List.assoc_opt "thermal_scattering_names" kv with
               | Some (`List xs) ->
                 List.filter_map
                   (function
                     | `String s -> Some s
                     | _ -> None)
                   xs
               | _ -> [])
            | _ -> []
          in
          Array.of_list
            (List.map
               (fun name ->
                 let tpfx = "/thermal_scattering/" ^ name in
                 let bound_zai = (Hdf5.read_int_flat fid (tpfx ^ "/bound_zai")).(0) in
                 let e_max_ev = (Hdf5.read_f64_flat fid (tpfx ^ "/e_max_ev")).(0) in
                 let temperatures_k = Hdf5.read_f64_flat fid (tpfx ^ "/temperatures_k") in
                 let alpha_grid = Hdf5.read_f64_flat fid (tpfx ^ "/alpha_grid") in
                 let beta_grid = Hdf5.read_f64_flat fid (tpfx ^ "/beta_grid") in
                 let s_alpha_beta = Hdf5.read_f64_flat fid (tpfx ^ "/s_alpha_beta") in
                 let elastic_e_ev =
                   if Hdf5.exists fid (tpfx ^ "/elastic_e_ev")
                   then Hdf5.read_f64_flat fid (tpfx ^ "/elastic_e_ev")
                   else [||]
                 in
                 let elastic_xs_b =
                   if Hdf5.exists fid (tpfx ^ "/elastic_xs_b")
                   then Hdf5.read_f64_flat fid (tpfx ^ "/elastic_xs_b")
                   else [||]
                 in
                 { Ce_types.name
                 ; bound_zai
                 ; temperatures_k
                 ; alpha_grid
                 ; beta_grid
                 ; s_alpha_beta
                 ; elastic_e_ev
                 ; elastic_xs_b
                 ; e_max_ev
                 })
               names)
        in
        { Ce_types.meta =
            { library_id
            ; compiler_version
            ; sha256_provenance
            ; temperature_grid_k = Units.kelvin_array temps_f
            ; union_energy_grid_ev = Units.ev_array union_f
            }
        ; nuclides
        ; thermal_scattering
        })
    in
    match Ce_validate.validate_ce_bundle bundle with
    | Error e -> Error e
    | Ok () -> Ok bundle
  with
  | Read_err e -> Error e
  | Yojson.Json_error msg -> Error (E.Manifest_error msg)
  | Sys_error msg | Failure msg -> Error (E.Io_error msg)
;;
