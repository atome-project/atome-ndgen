(* SPDX-License-Identifier: MIT *)

open Atome_units
module E = Atome_error.Ce_validate

(* - internal helpers section - *)

let rec mkdir_p dir =
  if dir = "" || dir = "." || dir = "/" || Sys.file_exists dir
  then ()
  else (
    mkdir_p (Filename.dirname dir);
    Sys.mkdir dir 0o755)
;;

let strip_trailing_slashes path =
  let len = String.length path in
  let rec loop n =
    if n > 1 && path.[n - 1] = '/' then loop (n - 1) else String.sub path 0 n
  in
  loop len
;;

let make_staging_dir parent base =
  let rec attempt n =
    let cand = Filename.concat parent (Printf.sprintf ".%s.ce_tmp_%d" base n) in
    try
      Sys.mkdir cand 0o700;
      cand
    with
    | Sys_error _ when n < 1000 -> attempt (n + 1)
  in
  attempt 0
;;

let cleanup_dir dir =
  if Sys.file_exists dir
  then (
    (try
       Array.iter
         (fun e ->
           try Sys.remove (Filename.concat dir e) with
           | Sys_error _ -> ())
         (Sys.readdir dir)
     with
     | Sys_error _ -> ());
    try Sys.rmdir dir with
    | Sys_error _ -> ())
;;

let temp_key tk = Printf.sprintf "T_%.6g" (Units.to_float tk)

(* - functions section - *)

let write_ce_bundle ~(out_dir : string) (b : Ce_types.ce_bundle) : (string, E.t) result =
  try
    match Ce_validate.validate_ce_bundle b with
    | Error e -> Error e
    | Ok () ->
      let out_dir = strip_trailing_slashes out_dir in
      let parent = Filename.dirname out_dir in
      let base = Filename.basename out_dir in
      mkdir_p parent;
      let stage = make_staging_dir parent base in
      Fun.protect
        ~finally:(fun () -> cleanup_dir stage)
        (fun () ->
          let stage_h5 = Filename.concat stage "bundle.h5" in
          let stage_manifest = Filename.concat stage "manifest.json" in
          let temps_f = Units.float_array_of_kelvin b.meta.temperature_grid_k in
          let union_f = Units.float_array_of_ev b.meta.union_energy_grid_ev in
          let zais =
            Array.map
              (fun (n : Ce_types.ce_nuclide) -> Nuclide_id.to_int n.zai)
              b.nuclides
          in
          Hdf5.with_new_file stage_h5 (fun fid ->
            Hdf5.write_strings
              fid
              "/meta/schema_version"
              [| 1 |]
              [| Ce_types.schema_version |];
            Hdf5.write_strings fid "/meta/library_id" [| 1 |] [| b.meta.library_id |];
            Hdf5.write_strings
              fid
              "/meta/compiler_version"
              [| 1 |]
              [| b.meta.compiler_version |];
            Hdf5.write_strings
              fid
              "/meta/sha256_provenance"
              [| 1 |]
              [| b.meta.sha256_provenance |];
            Hdf5.write_f64
              fid
              "/meta/temperature_grid_k"
              [| Array.length temps_f |]
              temps_f;
            Hdf5.write_i32 fid "/meta/nuclide_zais" [| Array.length zais |] zais;
            Hdf5.write_f64
              fid
              "/meta/union_energy_grid_ev"
              [| Array.length union_f |]
              union_f;
            Array.iter
              (fun (nuc : Ce_types.ce_nuclide) ->
                let pfx = "/nuclides/" ^ Nuclide_id.to_hdf5_group nuc.zai in
                let es = Units.float_array_of_ev nuc.energy_grid_ev in
                Hdf5.write_i32_scalar fid (pfx ^ "/zai") (Nuclide_id.to_int nuc.zai);
                Hdf5.write_f64_scalar fid (pfx ^ "/awr") nuc.awr;
                Hdf5.write_f64_scalar
                  fid
                  (pfx ^ "/q_fission_ev")
                  (Units.to_float nuc.q_fission_ev);
                Hdf5.write_f64 fid (pfx ^ "/energy_grid_ev") [| Array.length es |] es;
                Hdf5.write_i32
                  fid
                  (pfx ^ "/union_grid_idx")
                  [| Array.length nuc.union_grid_idx |]
                  nuc.union_grid_idx;
                Array.iter
                  (fun (td : Ce_types.ce_temp_data) ->
                    let tpfx = pfx ^ "/" ^ temp_key td.temp_k in
                    let mts = Array.map fst td.xs_by_mt in
                    Hdf5.write_f64_scalar
                      fid
                      (tpfx ^ "/temp_k")
                      (Units.to_float td.temp_k);
                    Hdf5.write_i32 fid (tpfx ^ "/mt_list") [| Array.length mts |] mts;
                    Array.iter
                      (fun (mt, arr) ->
                        Hdf5.write_f64
                          fid
                          (Printf.sprintf "%s/xs/%d" tpfx mt)
                          [| Array.length arr |]
                          arr)
                      td.xs_by_mt;
                    match td.urr with
                    | None -> ()
                    | Some urr ->
                      let upfx = tpfx ^ "/urr" in
                      let ue = Units.float_array_of_ev urr.e_grid_ev in
                      let nu = Array.length ue in
                      Hdf5.write_i32_scalar fid (upfx ^ "/n_bins") urr.n_bins;
                      Hdf5.write_f64 fid (upfx ^ "/e_grid_ev") [| nu |] ue;
                      Hdf5.write_f64 fid (upfx ^ "/prob") [| nu; urr.n_bins |] urr.prob;
                      Hdf5.write_f64 fid (upfx ^ "/tot") [| nu; urr.n_bins |] urr.tot_b;
                      Hdf5.write_f64 fid (upfx ^ "/ela") [| nu; urr.n_bins |] urr.ela_b;
                      Hdf5.write_f64 fid (upfx ^ "/fis") [| nu; urr.n_bins |] urr.fis_b;
                      Hdf5.write_f64 fid (upfx ^ "/cap") [| nu; urr.n_bins |] urr.cap_b)
                  nuc.temps;
                (match nuc.nubar with
                 | None -> ()
                 | Some nb ->
                   let write_tab name (tab_opt : Atome_endf.Endf_tab.tab1 option) =
                     match tab_opt with
                     | None -> ()
                     | Some t ->
                       let npfx = pfx ^ "/nubar/" ^ name in
                       if Array.length t.x > 0
                       then (
                         Hdf5.write_f64 fid (npfx ^ "/x") [| Array.length t.x |] t.x;
                         Hdf5.write_f64 fid (npfx ^ "/y") [| Array.length t.y |] t.y);
                       if Array.length t.regions > 0
                       then (
                         let nbt =
                           Array.map
                             (fun (r : Atome_endf.Endf_tab.interp_region) -> r.nbt)
                             t.regions
                         in
                         let interp =
                           Array.map
                             (fun (r : Atome_endf.Endf_tab.interp_region) ->
                               Atome_endf.Endf_tab.int_of_law r.law)
                             t.regions
                         in
                         Hdf5.write_i32 fid (npfx ^ "/nbt") [| Array.length nbt |] nbt;
                         Hdf5.write_i32
                           fid
                           (npfx ^ "/interp")
                           [| Array.length interp |]
                           interp)
                   in
                   write_tab "total" nb.total;
                   write_tab "prompt" nb.prompt;
                   write_tab "delayed" nb.delayed);
                if Array.length nuc.mf4 > 0
                then (
                  let mts =
                    Array.map (fun (e : Ce_types.ce_angular_dist) -> e.mt) nuc.mf4
                  in
                  Hdf5.write_i32 fid (pfx ^ "/mf4/mt_list") [| Array.length mts |] mts;
                  Array.iter
                    (fun (e : Ce_types.ce_angular_dist) ->
                      let mpfx = Printf.sprintf "%s/mf4/mt_%d" pfx e.mt in
                      Hdf5.write_i32_scalar
                        fid
                        (mpfx ^ "/frame_lab")
                        (if e.frame_lab then 1 else 0);
                      if Array.length e.energies_ev > 0
                      then (
                        let me = Units.float_array_of_ev e.energies_ev in
                        Hdf5.write_f64
                          fid
                          (mpfx ^ "/energies_ev")
                          [| Array.length me |]
                          me);
                      if Array.length e.payload > 0
                      then
                        Hdf5.write_f64
                          fid
                          (mpfx ^ "/payload")
                          [| Array.length e.payload |]
                          e.payload)
                    nuc.mf4);
                if Array.length nuc.mf5 > 0
                then (
                  let mts =
                    Array.map (fun (e : Ce_types.ce_energy_dist) -> e.mt) nuc.mf5
                  in
                  Hdf5.write_i32 fid (pfx ^ "/mf5/mt_list") [| Array.length mts |] mts;
                  Array.iter
                    (fun (e : Ce_types.ce_energy_dist) ->
                      let mpfx = Printf.sprintf "%s/mf5/mt_%d" pfx e.mt in
                      Hdf5.write_i32_scalar fid (mpfx ^ "/law") e.law;
                      if Array.length e.energies_ev > 0
                      then (
                        let me = Units.float_array_of_ev e.energies_ev in
                        Hdf5.write_f64
                          fid
                          (mpfx ^ "/energies_ev")
                          [| Array.length me |]
                          me);
                      if Array.length e.payload > 0
                      then
                        Hdf5.write_f64
                          fid
                          (mpfx ^ "/payload")
                          [| Array.length e.payload |]
                          e.payload)
                    nuc.mf5);
                if Array.length nuc.mf6 > 0
                then (
                  let mts =
                    Array.map (fun (e : Ce_types.ce_correlated_dist) -> e.mt) nuc.mf6
                  in
                  Hdf5.write_i32 fid (pfx ^ "/mf6/mt_list") [| Array.length mts |] mts;
                  Array.iter
                    (fun (e : Ce_types.ce_correlated_dist) ->
                      let mpfx = Printf.sprintf "%s/mf6/mt_%d" pfx e.mt in
                      Hdf5.write_i32_scalar fid (mpfx ^ "/law") e.law;
                      if Array.length e.energies_ev > 0
                      then (
                        let me = Units.float_array_of_ev e.energies_ev in
                        Hdf5.write_f64
                          fid
                          (mpfx ^ "/energies_ev")
                          [| Array.length me |]
                          me);
                      if Array.length e.payload > 0
                      then
                        Hdf5.write_f64
                          fid
                          (mpfx ^ "/payload")
                          [| Array.length e.payload |]
                          e.payload)
                    nuc.mf6))
              b.nuclides;
            Array.iter
              (fun (ts : Ce_types.ce_thermal_scattering) ->
                let tpfx = "/thermal_scattering/" ^ ts.name in
                Hdf5.write_i32_scalar fid (tpfx ^ "/bound_zai") ts.bound_zai;
                Hdf5.write_f64_scalar fid (tpfx ^ "/e_max_ev") ts.e_max_ev;
                Hdf5.write_f64
                  fid
                  (tpfx ^ "/temperatures_k")
                  [| Array.length ts.temperatures_k |]
                  ts.temperatures_k;
                Hdf5.write_f64
                  fid
                  (tpfx ^ "/alpha_grid")
                  [| Array.length ts.alpha_grid |]
                  ts.alpha_grid;
                Hdf5.write_f64
                  fid
                  (tpfx ^ "/beta_grid")
                  [| Array.length ts.beta_grid |]
                  ts.beta_grid;
                Hdf5.write_f64
                  fid
                  (tpfx ^ "/s_alpha_beta")
                  [| Array.length ts.s_alpha_beta |]
                  ts.s_alpha_beta;
                if Array.length ts.elastic_e_ev > 0
                then (
                  Hdf5.write_f64
                    fid
                    (tpfx ^ "/elastic_e_ev")
                    [| Array.length ts.elastic_e_ev |]
                    ts.elastic_e_ev;
                  Hdf5.write_f64
                    fid
                    (tpfx ^ "/elastic_xs_b")
                    [| Array.length ts.elastic_xs_b |]
                    ts.elastic_xs_b))
              b.thermal_scattering);
          let ic = open_in_bin stage_h5 in
          let buf = Bytes.create 65_536 in
          let h5_sha256 =
            Fun.protect
              ~finally:(fun () -> close_in ic)
              (fun () ->
                let rec feed ctx =
                  let n = input ic buf 0 65_536 in
                  if n > 0
                  then feed (Digestif.SHA256.feed_bytes ctx buf ~off:0 ~len:n)
                  else ctx
                in
                feed (Digestif.SHA256.init ())
                |> Digestif.SHA256.get
                |> Digestif.SHA256.to_hex)
          in
          let json_floats arr =
            let mutable acc = [] in
            for i = Array.length arr - 1 downto 0 do
              acc <- `Float arr.(i) :: acc
            done;
            `List acc
          in
          let manifest =
            `Assoc
              [ "schema_version", `String Ce_types.schema_version
              ; "library_id", `String b.meta.library_id
              ; "compiler_version", `String b.meta.compiler_version
              ; "sha256_provenance", `String b.meta.sha256_provenance
              ; "bundle_sha256", `String h5_sha256
              ; "temperature_grid_k", json_floats temps_f
              ; "nuclide_zais", `List (Array.to_list (Array.map (fun z -> `Int z) zais))
              ; "union_energy_count", `Int (Array.length union_f)
              ; ( "thermal_scattering_names"
                , `List
                    (Array.to_list b.thermal_scattering
                     |> List.map (fun (t : Ce_types.ce_thermal_scattering) ->
                       `String t.name)) )
              ]
          in
          let oc = open_out_bin stage_manifest in
          Fun.protect
            ~finally:(fun () -> close_out oc)
            (fun () -> output_string oc (Yojson.Safe.pretty_to_string manifest ^ "\n"));
          if not (Sys.file_exists out_dir)
          then Sys.rename stage out_dir
          else (
            Sys.rename stage_h5 (Filename.concat out_dir "bundle.h5");
            Sys.rename stage_manifest (Filename.concat out_dir "manifest.json"));
          Ok h5_sha256)
  with
  | Sys_error msg | Failure msg -> Error (E.Io_error msg)
;;
