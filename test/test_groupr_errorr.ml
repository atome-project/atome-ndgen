(* SPDX-License-Identifier: MIT *)

(** Native [GROUPR], [ERRORR_native], and end-to-end CE/MG pipeline tests. *)

open Atome_units
open Atome_endf
open Atome_bundle

(* - GROUPR and ERRORR baseline tests section - *)

let test_groupr_iwt4_and_elastic_transfer () =
  let p = Njoy_pipeline.default_iwt4_params in
  let eb = Units.to_float p.eb_ev in
  let ec = Units.to_float p.ec_ev in
  Alcotest.(check (float 1e-6))
    "iwt4 continuous at eb"
    (Groupr.eval_iwt4 p eb)
    (Groupr.eval_iwt4 p (eb *. (1.0 +. 1e-9)));
  Alcotest.(check (float 1e-6))
    "iwt4 continuous at ec"
    (Groupr.eval_iwt4 p ec)
    (Groupr.eval_iwt4 p (ec *. (1.0 -. 1e-9)));
  (* P0 column sum conservation for constant elastic XS = 10 b *)
  let bounds = [| 1.0e7; 1.0e6; 1.0e5; 1.0e4; 1.0 |] in
  let g = Array.length bounds - 1 in
  let sigma_el = { Reconr.energies_ev = [| 1.0; 1.0e7 |]; sigma_b = [| 10.0; 10.0 |] } in
  let flux = Array.make g 1.0 in
  let csr =
    Groupr.elastic_transfer_csr
      ~awr:12.0
      ~max_l:2
      ~bounds_ev:bounds
      ~flux
      ~sigma_el
      ~mf4_el:None
      ()
  in
  Alcotest.(check int) "P0..P2 matrices" 3 (Array.length csr);
  let p0 = csr.(0) in
  let col_sum = Array.make g 0.0 in
  for dst = 0 to g - 1 do
    for idx = p0.indptr.(dst) to p0.indptr.(dst + 1) - 1 do
      let src = p0.indices.(idx) in
      Alcotest.(check bool) "elastic downscatter only" true (dst >= src);
      col_sum.(src) <- col_sum.(src) +. p0.values.(idx)
    done
  done;
  for src = 0 to g - 1 do
    Alcotest.(check (float 1e-8)) "P0 column sum == 10 b" 10.0 col_sum.(src)
  done;
  (* Slowing-down flux exhibits resonance dip *)
  let es = [| 1.0; 5.0; 6.67; 10.0; 50.0; 100.0 |] in
  let tot = [| 10.0; 10.0; 1000.0; 10.0; 10.0; 10.0 |] in
  let el = [| 9.0; 9.0; 100.0; 9.0; 9.0; 9.0 |] in
  let phi =
    Groupr.solve_slowing_down_flux
      ~awr:237.0
      ~sigma0_b:10.0
      ~fehi_ev:100.0
      ~sigpot_b:10.0
      ~iwt4:p
      ~energies_ev:es
      ~sigma_tot_b:tot
      ~sigma_el_b:el
  in
  Alcotest.(check bool) "NR flux dip at resonance" true (phi.(2) < phi.(1) *. 0.2)
;;

let test_errorr_native_collapse_and_psd () =
  (* Synthetic MF=33/MT=102 LB=1 diagonal relative variance *)
  let mf33 =
    String.concat
      "\n"
      [ " 9.223800+4 2.370000+2          0          0          0          1922833102    1"
      ; " 0.000000+0 0.000000+0          0        102          0          1922833102    2"
      ; " 0.000000+0 0.000000+0          0          1          6          3922833102    3"
      ; " 1.000000+0 1.000000-2 1.000000+3 4.000000-2 1.000000+7 0.000000+0922833102    4"
      ; "                                                                  9228 0  0    5"
      ]
    ^ "\n"
  in
  match Mf3x_cov.parse_string mf33 with
  | Error e -> Alcotest.fail (Atome_error.Endf_record.to_string e)
  | Ok secs ->
    Alcotest.(check int) "1 MF=33 section" 1 (List.length secs);
    let bounds = [| 1.0e7; 1.0e3; 1.0 |] in
    let tape =
      Errorr_native.collapse_to_errorr_tape
        ~mat:9228
        ~za:92238
        ~awr:237.0
        ~temp_k:300.0
        ~energy_bounds_ev:bounds
        secs
    in
    let zai = 922380 in
    (match
       Covariance.covariances_of_tapes
         ~energy_bounds_ev:bounds
         ~nuclide_zais:[ zai ]
         [ "synthetic_mf33", tape ]
     with
     | Error e -> Alcotest.fail (Atome_error.Covariance.to_string e)
     | Ok covs ->
       Alcotest.(check int) "1 covariance block emitted" 1 (Array.length covs);
       let c = covs.(0) in
       Alcotest.(check (float 1e-12)) "group 0 var == 0.04" 0.04 c.rel_cov.(0);
       Alcotest.(check (float 1e-12)) "group 1 var == 0.01" 0.01 c.rel_cov.(3))
;;

let test_native_ce_and_mg_pipelines () =
  let mf2 =
    let p = Test_support.find_fixture "mf2_mlbw_two.endf" in
    if Filename.is_relative p then Filename.concat (Sys.getcwd ()) p else p
  in
  let cfg_ce = Filename.temp_file "atome_native_ce_" ".json" in
  let cfg_mg = Filename.temp_file "atome_native_mg_" ".json" in
  let out_ce = Filename.temp_file "atome_out_ce_" "" in
  let out_mg = Filename.temp_file "atome_out_mg_" "" in
  Sys.remove out_ce;
  Sys.remove out_mg;
  let write_file p s =
    let oc = open_out p in
    Fun.protect ~finally:(fun () -> close_out oc) (fun () -> output_string oc s)
  in
  let rm_dir d =
    if Sys.file_exists d
    then (
      Array.iter
        (fun f ->
          try Sys.remove (Filename.concat d f) with
          | _ -> ())
        (Sys.readdir d);
      try Sys.rmdir d with
      | _ -> ())
  in
  Fun.protect
    ~finally:(fun () ->
      List.iter
        (fun p ->
          try Sys.remove p with
          | _ -> ())
        [ cfg_ce; cfg_mg ];
      rm_dir out_ce;
      rm_dir out_mg)
    (fun () ->
      write_file
        cfg_ce
        (String.concat
           ""
           [ "{\"library_id\":\"TEST-NATIVE-CE\",\"endf_files\":[\""
           ; mf2
           ; "\"],\"temperature_grid_k\":[300.0,900.0]}"
           ]);
      (match
         Native_pipeline.build_ce_from_json
           ~log:Atome_log.noop
           ~cfg_path:cfg_ce
           ~out_dir:out_ce
       with
       | Error e -> Alcotest.fail (Atome_error.App.to_string e)
       | Ok _sha ->
         (match Ce_reader.read_ce_bundle out_ce with
          | Error e -> Alcotest.fail (Atome_error.Ce_validate.to_string e)
          | Ok rb ->
            Alcotest.(check int)
              "2 temperatures in native CE"
              2
              (Array.length rb.meta.temperature_grid_k)));
      write_file
        cfg_mg
        (String.concat
           ""
           [ "{\"library_id\":\"TEST-NATIVE-MG\",\"endf_files\":[\""
           ; mf2
           ; "\"],\"energy_bounds_ev\":[100.0,20.0,1.0]"
           ; ",\"temperature_grid_k\":[300.0,900.0]"
           ; ",\"sigma0_grid_b\":[1e10,100.0]"
           ; ",\"legendre_order_max\":1,\"region_ids\":[\"core\"]}"
           ]);
      match
        Native_pipeline.build_native_mg_from_json
          ~log:Atome_log.noop
          ~cfg_path:cfg_mg
          ~out_dir:out_mg
      with
      | Error e -> Alcotest.fail (Atome_error.App.to_string e)
      | Ok _sha ->
        (match Reader.read_bundle out_mg with
         | Error e -> Alcotest.fail (Atome_error.Reader.to_string e)
         | Ok b ->
           Alcotest.(check int) "1 nuclide in native MG" 1 (Array.length b.nuclides);
           Alcotest.(check int)
             "2 groups in native MG"
             2
             (Array.length b.meta.energy_bounds_ev - 1)))
;;

let test_groupr_slowing_down_collapse () =
  let zai =
    match Nuclide_id.make ~z:92 ~a:238 ~isomer:0 with
    | Ok id -> id
    | Error e -> Alcotest.fail (Atome_error.Nuclide_id.to_string e)
  in
  let es = [| 1.0; 5.0; 6.67; 10.0; 50.0; 100.0 |] in
  let el = [| 9.0; 9.0; 100.0; 9.0; 9.0; 9.0 |] in
  let cap = [| 1.0; 1.0; 900.0; 1.0; 1.0; 1.0 |] in
  let fis = Array.make 6 0.0 in
  let oth = Array.make 6 0.0 in
  let tot = Array.init 6 (fun i -> el.(i) +. cap.(i)) in
  let xs : Reconr.reconstructed_nuclide =
    { total =
        { grid = { energies_ev = es; sigma_b = tot }
        ; n_intervals_split = 0
        ; max_rel_error = 0.0
        }
    ; elastic = { energies_ev = es; sigma_b = el }
    ; capture = { energies_ev = es; sigma_b = cap }
    ; fission = { energies_ev = es; sigma_b = fis }
    ; other = { energies_ev = es; sigma_b = oth }
    }
  in
  let ni : Groupr.nuclide_inputs =
    { zai
    ; awr = 237.0
    ; temps = [| { temp_k = Units.kelvin 300.0; xs; urr_tables = [||] } |]
    ; nubars = []
    ; mf4 = []
    ; mf5 = []
    ; mf6 = []
    }
  in
  let cfg : Njoy_pipeline.groupr_config =
    { energy_bounds_ev = Array.map Units.ev [| 100.0; 10.0; 1.0 |]
    ; legendre_order_max = 1
    ; weight_mode =
        Njoy_pipeline.Iwt_neg4_slowing_down
          { iwt4 = Njoy_pipeline.default_iwt4_params
          ; fehi_ev = Units.ev 100.0
          ; sigpot_b = Units.barn 10.0
          ; nflmax = 100
          }
    ; temps_k = [| Units.kelvin 300.0 |]
    ; sigma0_b = Array.map Units.barn [| 1.0e10; 10.0 |]
    }
  in
  match Groupr.collapse_nuclide ~cfg ni with
  | Error e -> Alcotest.fail (Atome_error.Groupr.to_string e)
  | Ok gn ->
    let n_s0 = Array.length cfg.sigma0_b in
    let g = Array.length cfg.energy_bounds_ev - 1 in
    Alcotest.(check int) "2 groups" 2 g;
    (* Group 1 (1..10 eV) contains the resonance at 6.67 eV; shielded < infinite dilute. *)
    (* sigma_inf: capture=2; f_factors (rx_ss_names): capture=1, sigma0 index 1 is 10 b. *)
    let idx_cap_inf = 2 in
    let idx_cap_ss = 1 in
    let cap_inf = gn.sigma_inf.((idx_cap_inf * g) + 1) in
    let f_cap_sh = gn.f_factors.((((idx_cap_ss * 1) + 0) * n_s0 * g) + (1 * g) + 1) in
    let cap_sh = cap_inf *. f_cap_sh in
    Alcotest.(check bool) "capture inf > 0" true (cap_inf > 0.0);
    Alcotest.(check bool) "slowing-down shields resonance capture" true (cap_sh < cap_inf)
;;

let test_mf35_lb5_lb6_and_nc_lty0 () =
  (* 1. ENDF-6 MF=35 §35.2: NK=1 in N1, direct LIST(LS=1, LB=7, NT=6, NE=3). *)
  let mf35 =
    String.concat
      "\n"
      [ " 9.223500+4 2.330250+2          0          0          1          0922835 18    1"
      ; " 1.000000+5 1.000000+7          1          7          6          3922835 18    2"
      ; " 1.000000+0 1.000000+3 1.000000+7 4.000000-2 1.000000-2 9.000000-2922835 18    3"
      ; "                                                                  9228 0  0    4"
      ]
    ^ "\n"
  in
  let bounds = [| 1.0e7; 1.0e3; 1.0 |] in
  (match Mf3x_cov.parse_string mf35 with
   | Error e -> Alcotest.fail (Atome_error.Endf_record.to_string e)
   | Ok [ sec ] ->
     Alcotest.(check int) "MF=35 parsed" 35 sec.mf;
     Alcotest.(check int) "MF=35 1 direct subsection" 1 (Array.length sec.subsections);
     let tape =
       Errorr_native.collapse_to_errorr_tape
         ~mat:9228
         ~za:92235
         ~awr:233.025
         ~temp_k:300.0
         ~energy_bounds_ev:bounds
         [ sec ]
     in
     (match tape.blocks with
      | [ blk ] ->
        Alcotest.(check int) "MF=35 mapped to chi_mt" Errorr.chi_mt blk.mt;
        Alcotest.(check (float 1e-12)) "chi var(0,0)" 0.09 blk.matrix.(0);
        Alcotest.(check (float 1e-12)) "chi cov(0,1)" 0.01 blk.matrix.(1);
        Alcotest.(check (float 1e-12)) "chi cov(1,0)" 0.01 blk.matrix.(2);
        Alcotest.(check (float 1e-12)) "chi var(1,1)" 0.04 blk.matrix.(3)
      | _ -> Alcotest.fail "expected 1 MF=35 ERRORR block")
   | Ok _ -> Alcotest.fail "expected 1 MF=35 section");
  (* 2. Synthetic MF=33: LB=5 (MT=2), LB=6 rectangular (MT=2,MT=102), LB=1 (MT=102), and
     NC LTY=0 (MT=1 = 1.0*MT=2 + 1.0*MT=102). *)
  let ni_lb5 : Mf3x_cov.ni_sub =
    { lb = 5
    ; ls = 1
    ; ek = [| 1.0; 1.0e3; 1.0e7 |]
    ; el = [||]
    ; f_vals = [| 0.01; 0.0; 0.04 |]
    }
  in
  let ni_lb1_102 : Mf3x_cov.ni_sub =
    { lb = 1; ls = 0; ek = [| 1.0; 1.0e3; 1.0e7 |]; el = [||]; f_vals = [| 0.09; 0.16 |] }
  in
  let ni_lb6_cross : Mf3x_cov.ni_sub =
    { lb = 6
    ; ls = 0
    ; ek = [| 1.0; 1.0e3; 1.0e7 |]
    ; el = [| 1.0; 1.0e3; 1.0e7 |]
    ; f_vals = [| 0.0; 0.0; 0.0; 0.0 |]
    }
  in
  let secs : Mf3x_cov.cov_section list =
    [ { mf = 33
      ; mt = 2
      ; za = 92238
      ; awr = 237.0
      ; subsections =
          [| { mat1 = 0; mt1 = 2; nc = [||]; ni = [| ni_lb5 |] }
           ; { mat1 = 0; mt1 = 102; nc = [||]; ni = [| ni_lb6_cross |] }
          |]
      }
    ; { mf = 33
      ; mt = 102
      ; za = 92238
      ; awr = 237.0
      ; subsections = [| { mat1 = 0; mt1 = 102; nc = [||]; ni = [| ni_lb1_102 |] } |]
      }
    ; { mf = 33
      ; mt = 1
      ; za = 92238
      ; awr = 237.0
      ; subsections =
          [| { mat1 = 0
             ; mt1 = 1
             ; nc =
                 [| { e1 = 1.0; e2 = 1.0e7; coeffs = [| 1.0; 1.0 |]; mts = [| 2; 102 |] }
                 |]
             ; ni = [||]
             }
          |]
      }
    ]
  in
  let tape =
    Errorr_native.collapse_to_errorr_tape
      ~mat:9228
      ~za:92238
      ~awr:237.0
      ~temp_k:300.0
      ~energy_bounds_ev:bounds
      secs
  in
  let find_blk mt mt1 =
    List.find (fun (b : Errorr.cov_block) -> b.mt = mt && b.mt1 = mt1) tape.blocks
  in
  let b1 = find_blk 1 1 in
  (* Cov(1,1) = Cov(2,2) + Cov(102,102) => grp0: 0.04+0.16=0.20, grp1: 0.01+0.09=0.10 *)
  Alcotest.(check (float 1e-12)) "NC LTY=0 Cov(1,1) grp0" 0.20 b1.matrix.(0);
  Alcotest.(check (float 1e-12)) "NC LTY=0 Cov(1,1) grp1" 0.10 b1.matrix.(3);
  (* 3. Errorr_native deduplicates symmetric cross blocks (2,102) and (102,2). *)
  let sym_secs : Mf3x_cov.cov_section list =
    [ { mf = 33
      ; mt = 2
      ; za = 92238
      ; awr = 237.0
      ; subsections =
          [| { mat1 = 0; mt1 = 2; nc = [||]; ni = [| ni_lb5 |] }
           ; { mat1 = 0; mt1 = 102; nc = [||]; ni = [| ni_lb6_cross |] }
          |]
      }
    ; { mf = 33
      ; mt = 102
      ; za = 92238
      ; awr = 237.0
      ; subsections =
          [| { mat1 = 0; mt1 = 2; nc = [||]; ni = [| ni_lb6_cross |] }
           ; { mat1 = 0; mt1 = 102; nc = [||]; ni = [| ni_lb1_102 |] }
          |]
      }
    ]
  in
  let sym_tape =
    Errorr_native.collapse_to_errorr_tape
      ~mat:9228
      ~za:92238
      ~awr:237.0
      ~temp_k:300.0
      ~energy_bounds_ev:bounds
      sym_secs
  in
  Alcotest.(check int) "dedup keeps 3 canonical blocks" 3 (List.length sym_tape.blocks);
  (* 4. GROUPR classifies explicit MT=107 (n,alpha) into absorption rather than scatter. *)
  let b10_zai =
    match Nuclide_id.make ~z:5 ~a:10 ~isomer:0 with
    | Ok id -> id
    | Error e -> Alcotest.fail (Atome_error.Nuclide_id.to_string e)
  in
  let b10_mf3_107 : Mf3_xs.mf3_section =
    { mt = 107
    ; qm_ev = Units.ev 0.0
    ; qi_ev = Units.ev 0.0
    ; lr = 0
    ; table =
        { Endf_tab.c1 = 0.0
        ; c2 = 0.0
        ; l1 = 0
        ; l2 = 0
        ; regions = [| { nbt = 2; law = Endf_tab.Lin_lin } |]
        ; x = [| 1.0; 1.0e7 |]
        ; y = [| 100.0; 100.0 |]
        }
    }
  in
  let b10_mf3_2 : Mf3_xs.mf3_section =
    { mt = 2
    ; qm_ev = Units.ev 0.0
    ; qi_ev = Units.ev 0.0
    ; lr = 0
    ; table =
        { Endf_tab.c1 = 0.0
        ; c2 = 0.0
        ; l1 = 0
        ; l2 = 0
        ; regions = [| { nbt = 2; law = Endf_tab.Lin_lin } |]
        ; x = [| 1.0; 1.0e7 |]
        ; y = [| 2.0; 2.0 |]
        }
    }
  in
  let b10_xs : Reconr.reconstructed_nuclide =
    { total =
        { grid = { energies_ev = [| 1.0; 1.0e7 |]; sigma_b = [| 102.0; 102.0 |] }
        ; n_intervals_split = 0
        ; max_rel_error = 0.0
        }
    ; elastic = { energies_ev = [| 1.0; 1.0e7 |]; sigma_b = [| 2.0; 2.0 |] }
    ; capture = { energies_ev = [| 1.0; 1.0e7 |]; sigma_b = [| 0.0; 0.0 |] }
    ; fission = { energies_ev = [| 1.0; 1.0e7 |]; sigma_b = [| 0.0; 0.0 |] }
    ; other = { energies_ev = [| 1.0; 1.0e7 |]; sigma_b = [| 100.0; 100.0 |] }
    }
  in
  let b10_ni : Groupr.nuclide_inputs =
    { zai = b10_zai
    ; awr = 9.9269
    ; temps = [| { temp_k = Units.kelvin 300.0; xs = b10_xs; urr_tables = [||] } |]
    ; nubars = []
    ; mf4 = []
    ; mf5 = []
    ; mf6 = []
    }
  in
  let gcfg : Njoy_pipeline.groupr_config =
    { energy_bounds_ev = Array.map Units.ev [| 1.0e7; 1.0e3; 1.0 |]
    ; legendre_order_max = 1
    ; weight_mode = Njoy_pipeline.Iwt4_analytic Njoy_pipeline.default_iwt4_params
    ; temps_k = [| Units.kelvin 300.0 |]
    ; sigma0_b = Array.map Units.barn [| 1.0e10; 10.0 |]
    }
  in
  match Groupr.collapse_nuclide ~mf3:[ b10_mf3_2; b10_mf3_107 ] ~cfg:gcfg b10_ni with
  | Error e -> Alcotest.fail (Atome_error.Groupr.to_string e)
  | Ok gn ->
    (* sigma_inf row 1 = absorption, row 6 = nalpha *)
    Alcotest.(check (float 1e-6)) "B-10 nalpha grp0" 100.0 gn.sigma_inf.(6 * 2);
    Alcotest.(check (float 1e-6)) "B-10 absorption grp0" 100.0 gn.sigma_inf.(1 * 2)
;;

(* - integration and parity tests section - *)

let test_real_endf_pu241_integration () =
  let endf_path =
    let p = Test_support.find_fixture "endfb80_pu241_real.endf" in
    if Filename.is_relative p then Filename.concat (Sys.getcwd ()) p else p
  in
  let cfg_mg = Filename.temp_file "atome_real_pu241_mg_" ".json" in
  let cfg_ce = Filename.temp_file "atome_real_pu241_ce_" ".json" in
  let out_mg = Filename.temp_file "atome_real_pu241_out_mg_" "" in
  let out_ce = Filename.temp_file "atome_real_pu241_out_ce_" "" in
  Sys.remove out_mg;
  Sys.remove out_ce;
  let write_file p s =
    let oc = open_out p in
    Fun.protect ~finally:(fun () -> close_out oc) (fun () -> output_string oc s)
  in
  let rm_dir d =
    if Sys.file_exists d
    then (
      Array.iter
        (fun f ->
          try Sys.remove (Filename.concat d f) with
          | _ -> ())
        (Sys.readdir d);
      try Sys.rmdir d with
      | _ -> ())
  in
  Fun.protect
    ~finally:(fun () ->
      List.iter
        (fun p ->
          try Sys.remove p with
          | _ -> ())
        [ cfg_mg; cfg_ce ];
      rm_dir out_mg;
      rm_dir out_ce)
    (fun () ->
      (* Part A — Native MG (Schema 2.0.0) + covariances on real ENDF/B-VIII.0 Pu-241 *)
      write_file
        cfg_mg
        (String.concat
           ""
           [ "{\"library_id\":\"ENDFB-VIII.0-PU241-INTEGRATION\",\"endf_files\":[\""
           ; endf_path
           ; "\"],\"temperature_grid_k\":[293.6,900.0]"
           ; ",\"sigma0_grid_b\":[1e10,100.0,10.0]"
           ; ",\"legendre_order_max\":3"
           ; ",\"region_ids\":[\"ic_mox\"]"
           ; ",\"bell_factor\":1.2"
           ; ",\"mean_chord_cm\":[0.6]"
           ; ",\"dancoff\":[0.3]"
           ; ",\"with_covariances\":true}"
           ]);
      (match
         Native_pipeline.build_native_mg_from_json
           ~log:Atome_log.noop
           ~cfg_path:cfg_mg
           ~out_dir:out_mg
       with
       | Error e -> Alcotest.fail (Atome_error.App.to_string e)
       | Ok _sha ->
         (match Reader.read_bundle out_mg with
          | Error e -> Alcotest.fail (Atome_error.Reader.to_string e)
          | Ok b ->
            Alcotest.(check int) "1 nuclide in real Pu-241 MG" 1 (Array.length b.nuclides);
            let nuc = b.nuclides.(0) in
            Alcotest.(check int) "Pu-241 ZAI" 942410 (Nuclide_id.to_int nuc.zai);
            Alcotest.(check int)
              "ECCO-33 energy bounds"
              34
              (Array.length b.meta.energy_bounds_ev);
            let g = 33 in
            let kp = Units.to_float nuc.kappa_prompt_ev in
            Alcotest.(check bool)
              "kappa_prompt_ev in [1.8e8, 2.2e8]"
              true
              (kp >= 1.8e8 && kp <= 2.2e8);
            Alcotest.(check int)
              "6 delayed precursor families"
              6
              (Array.length b.meta.delayed_lambda_s_inv);
            Array.iter
              (fun lam ->
                Alcotest.(check bool) "delayed lambda > 0" true (Units.to_float lam > 0.0))
              b.meta.delayed_lambda_s_inv;
            Alcotest.(check int) "nu_prompt length" g (Array.length nuc.nu_prompt);
            Array.iter
              (fun v ->
                Alcotest.(check bool)
                  "nu_prompt finite in (2, 6)"
                  true
                  (Float.is_finite v && v > 2.0 && v < 6.0))
              nuc.nu_prompt;
            Alcotest.(check int) "nu_delayed length" (6 * g) (Array.length nuc.nu_delayed);
            let nu_del_sum =
              Array.fold_left
                (fun acc v ->
                  Alcotest.(check bool)
                    "nu_delayed finite >= 0"
                    true
                    (Float.is_finite v && v >= 0.0);
                  acc +. v)
                0.0
                nuc.nu_delayed
            in
            Alcotest.(check bool) "nu_delayed sum > 0" true (nu_del_sum > 0.0);
            Alcotest.(check int) "chi_prompt length" g (Array.length nuc.chi_prompt);
            let chi_p_sum = Array.fold_left ( +. ) 0.0 nuc.chi_prompt in
            Alcotest.(check (float 1e-5)) "chi_prompt sums to 1" 1.0 chi_p_sum;
            Alcotest.(check int)
              "chi_delayed length"
              (6 * g)
              (Array.length nuc.chi_delayed);
            for fam = 0 to 5 do
              let rec sum_fam i acc =
                if i >= g
                then acc
                else sum_fam (i + 1) (acc +. nuc.chi_delayed.((fam * g) + i))
              in
              Alcotest.(check (float 1e-5))
                "chi_delayed family sums to 1"
                1.0
                (sum_fam 0 0.0)
            done;
            Alcotest.(check int) "sigma_inf length" (11 * g) (Array.length nuc.sigma_inf);
            Array.iter
              (fun v ->
                Alcotest.(check bool)
                  "sigma_inf finite >= 0"
                  true
                  (Float.is_finite v && v >= 0.0))
              nuc.sigma_inf;
            Alcotest.(check bool)
              "thermal group fission > 0"
              true
              (nuc.sigma_inf.((3 * g) + 32) > 0.0);
            Alcotest.(check bool)
              "thermal group absorption > 0"
              true
              (nuc.sigma_inf.((1 * g) + 32) > 0.0);
            for grp = 0 to g - 1 do
              Alcotest.(check bool)
                "total >= absorption"
                true
                (nuc.sigma_inf.((0 * g) + grp) >= nuc.sigma_inf.((1 * g) + grp) -. 1e-6)
            done;
            Array.iter
              (fun v ->
                Alcotest.(check bool)
                  "f_factor finite > 0"
                  true
                  (Float.is_finite v && v > 0.0))
              nuc.f_factors;
            Alcotest.(check int) "scatter_l P0..P3" 4 (Array.length nuc.scatter_l);
            let p0 = nuc.scatter_l.(0) in
            Alcotest.(check bool) "P0 non-empty" true (Array.length p0.values > 0);
            Array.iter
              (fun v -> Alcotest.(check bool) "P0 >= 0" true (v >= 0.0))
              p0.values;
            Array.iteri
              (fun l (csr : Types.csr_matrix) ->
                for dst = 0 to csr.n_rows - 1 do
                  for k = csr.indptr.(dst) to csr.indptr.(dst + 1) - 1 do
                    let src = csr.indices.(k) in
                    let v = csr.values.(k) in
                    Alcotest.(check bool)
                      (Printf.sprintf "no upscatter l=%d (%d->%d)" l src dst)
                      false
                      (src > dst && abs_float v > 0.0)
                  done
                done)
              nuc.scatter_l;
            Alcotest.(check int) "1 covariance block" 1 (Array.length b.covariances);
            let cov = b.covariances.(0) in
            Alcotest.(check int) "cov ZAI" 942410 (Nuclide_id.to_int cov.zai);
            Alcotest.(check int) "cov n_groups" g cov.n_groups;
            Alcotest.(check (array int))
              "cov reactions"
              [| 2; 4; 16; 18; 102; 456 |]
              cov.reactions;
            let ord = 198 in
            Alcotest.(check int) "rel_cov size" (ord * ord) (Array.length cov.rel_cov);
            Alcotest.(check int) "factor size" (ord * ord) (Array.length cov.factor);
            Array.iter
              (fun v -> Alcotest.(check bool) "rel_cov finite" true (Float.is_finite v))
              cov.rel_cov;
            Array.iter
              (fun v -> Alcotest.(check bool) "factor finite" true (Float.is_finite v))
              cov.factor;
            for i = 0 to ord - 1 do
              Alcotest.(check bool)
                "rel_cov diag >= -1e-12"
                true
                (cov.rel_cov.((i * ord) + i) >= -1e-12)
            done));
      (* Part B — Continuous-Energy (Schema 3.0.0-ce) on real ENDF/B-VIII.0 Pu-241 *)
      write_file
        cfg_ce
        (String.concat
           ""
           [ "{\"library_id\":\"ENDFB-VIII.0-PU241-CE-INTEGRATION\",\"endf_files\":[\""
           ; endf_path
           ; "\"],\"temperature_grid_k\":[293.6,900.0]"
           ; ",\"reconr_err\":0.005,\"broadr_err\":0.005"
           ; ",\"purr_bins\":16,\"purr_ladders\":16,\"purr_seed\":1337}"
           ]);
      match
        Native_pipeline.build_ce_from_json
          ~log:Atome_log.noop
          ~cfg_path:cfg_ce
          ~out_dir:out_ce
      with
      | Error e -> Alcotest.fail (Atome_error.App.to_string e)
      | Ok _sha ->
        (match Ce_reader.read_ce_bundle out_ce with
         | Error e -> Alcotest.fail (Atome_error.Ce_validate.to_string e)
         | Ok rb ->
           Alcotest.(check int) "1 nuclide in real Pu-241 CE" 1 (Array.length rb.nuclides);
           let ce = rb.nuclides.(0) in
           Alcotest.(check int) "CE Pu-241 ZAI" 942410 (Nuclide_id.to_int ce.zai);
           Alcotest.(check bool)
             "CE awr in (238.5, 239.5)"
             true
             (ce.awr > 238.5 && ce.awr < 239.5);
           let qf = Units.to_float ce.q_fission_ev in
           Alcotest.(check bool)
             "CE q_fission_ev in [1.8e8, 2.2e8]"
             true
             (qf >= 1.8e8 && qf <= 2.2e8);
           let ne = Array.length ce.energy_grid_ev in
           Alcotest.(check bool) "CE energy_grid > 1000" true (ne > 1000);
           for i = 1 to ne - 1 do
             Alcotest.(check bool)
               "CE energy_grid strictly ascending"
               true
               (Units.to_float ce.energy_grid_ev.(i)
                > Units.to_float ce.energy_grid_ev.(i - 1))
           done;
           Alcotest.(check int) "CE 2 temperatures" 2 (Array.length ce.temps);
           Array.iter
             (fun (td : Ce_types.ce_temp_data) ->
               List.iter
                 (fun mt ->
                   match Array.find_opt (fun (m, _) -> m = mt) td.xs_by_mt with
                   | None -> Alcotest.failf "missing MT=%d in CE xs_by_mt" mt
                   | Some (_, xs) ->
                     Array.iter
                       (fun v ->
                         Alcotest.(check bool)
                           "CE xs finite >= 0"
                           true
                           (Float.is_finite v && v >= 0.0))
                       xs)
                 [ 1; 2; 18; 102 ];
               match td.urr with
               | None -> Alcotest.fail "missing URR probability table for Pu-241"
               | Some u ->
                 Alcotest.(check bool)
                   "URR e_grid non-empty"
                   true
                   (Array.length u.e_grid_ev > 0);
                 Alcotest.(check int) "URR n_bins" 16 u.n_bins)
             ce.temps;
           (match ce.nubar with
            | None -> Alcotest.fail "missing nubar for Pu-241"
            | Some nb ->
              Alcotest.(check bool) "nubar.total Some" true (Option.is_some nb.total);
              Alcotest.(check bool) "nubar.prompt Some" true (Option.is_some nb.prompt);
              Alcotest.(check bool) "nubar.delayed Some" true (Option.is_some nb.delayed));
           Alcotest.(check bool) "CE mf4 non-empty" true (Array.length ce.mf4 > 0);
           Alcotest.(check bool) "CE mf5 non-empty" true (Array.length ce.mf5 > 0)))
;;

let test_groupr_parity_physics_fixes () =
  let zai =
    match Nuclide_id.make ~z:92 ~a:238 ~isomer:0 with
    | Ok id -> id
    | Error e -> Alcotest.fail (Atome_error.Nuclide_id.to_string e)
  in
  (* 1. Pointwise integration captures a sharp narrow resonance missed by 8 GL points. *)
  let es = [| 10.0; 14.99; 15.0; 15.01; 100.0 |] in
  let cap = [| 0.0; 0.0; 1000.0; 0.0; 0.0 |] in
  let el = Array.make 5 1.0 in
  let fis = Array.make 5 0.0 in
  let oth = Array.make 5 0.0 in
  let tot = Array.init 5 (fun i -> el.(i) +. cap.(i)) in
  let xs : Reconr.reconstructed_nuclide =
    { total =
        { grid = { energies_ev = es; sigma_b = tot }
        ; n_intervals_split = 0
        ; max_rel_error = 0.0
        }
    ; elastic = { energies_ev = es; sigma_b = el }
    ; capture = { energies_ev = es; sigma_b = cap }
    ; fission = { energies_ev = es; sigma_b = fis }
    ; other = { energies_ev = es; sigma_b = oth }
    }
  in
  let cfg : Njoy_pipeline.groupr_config =
    { energy_bounds_ev = Units.ev_array [| 100.0; 10.0 |]
    ; legendre_order_max = 1
    ; weight_mode = Njoy_pipeline.Iwt4_analytic Njoy_pipeline.default_iwt4_params
    ; temps_k = [| Units.kelvin 300.0 |]
    ; sigma0_b = Units.barn_array [| 1.0e10; 10.0 |]
    }
  in
  let ni : Groupr.nuclide_inputs =
    { zai
    ; awr = 237.0
    ; temps = [| { temp_k = Units.kelvin 300.0; xs; urr_tables = [||] } |]
    ; nubars = []
    ; mf4 = []
    ; mf5 = []
    ; mf6 = []
    }
  in
  (match Groupr.collapse_nuclide ~cfg ni with
   | Error e -> Alcotest.fail (Atome_error.Groupr.to_string e)
   | Ok gn ->
     let cap_inf = gn.sigma_inf.(2) in
     Alcotest.(check bool) "pointwise captures narrow spike > 0.1 b" true (cap_inf > 0.1));
  (* 2. LSSF=1 preserves exact MF=3 at sigma0=1e10 while shielding at finite sigma0. *)
  let mk_tbl e_ev =
    { Njoy_pipeline.energy_ev = Units.ev e_ev
    ; bands =
        [| { prob = 0.5
           ; tot_b = Units.barn 2.0
           ; ela_b = Units.barn 1.0
           ; fis_b = Units.barn 0.0
           ; cap_b = Units.barn 1.0
           }
         ; { prob = 0.5
           ; tot_b = Units.barn 100.0
           ; ela_b = Units.barn 1.0
           ; fis_b = Units.barn 0.0
           ; cap_b = Units.barn 99.0
           }
        |]
    }
  in
  let es_u = [| 10.0; 100.0 |] in
  let xs_u : Reconr.reconstructed_nuclide =
    { total =
        { grid = { energies_ev = es_u; sigma_b = [| 12.0; 12.0 |] }
        ; n_intervals_split = 0
        ; max_rel_error = 0.0
        }
    ; elastic = { energies_ev = es_u; sigma_b = [| 10.0; 10.0 |] }
    ; capture = { energies_ev = es_u; sigma_b = [| 2.0; 2.0 |] }
    ; fission = { energies_ev = es_u; sigma_b = [| 0.0; 0.0 |] }
    ; other = { energies_ev = es_u; sigma_b = [| 0.0; 0.0 |] }
    }
  in
  let ni_u : Groupr.nuclide_inputs =
    { zai
    ; awr = 237.0
    ; temps =
        [| { temp_k = Units.kelvin 300.0
           ; xs = xs_u
           ; urr_tables = [| mk_tbl 10.0; mk_tbl 100.0 |]
           }
        |]
    ; nubars = []
    ; mf4 = []
    ; mf5 = []
    ; mf6 = []
    }
  in
  (match Groupr.collapse_nuclide ~urr_lssf:1 ~cfg ni_u with
   | Error e -> Alcotest.fail (Atome_error.Groupr.to_string e)
   | Ok gn ->
     Alcotest.(check (float 1e-6)) "LSSF=1 cap_inf == exact MF=3" 2.0 gn.sigma_inf.(2);
     (* f_factors: [rx_ss=1 (capture), t=0, s0=1 (10b), g=0] *)
     let f_cap = gn.f_factors.((1 * 1 * 2 * 1) + 1) in
     Alcotest.(check bool) "LSSF=1 shields capture at sigma0=10" true (f_cap < 0.8));
  (* 3. Discrete inelastic MF=3/MT=51 produces off-diagonal dst > src scatter. *)
  let mf3_51 : Mf3_xs.mf3_section =
    { mt = 51
    ; qm_ev = Units.ev (-1.0e5)
    ; qi_ev = Units.ev (-1.0e5)
    ; lr = 0
    ; table =
        { Endf_tab.c1 = 0.0
        ; c2 = 0.0
        ; l1 = 0
        ; l2 = 0
        ; regions = [| { nbt = 2; law = Endf_tab.Lin_lin } |]
        ; x = [| 1.0e5; 1.0e7 |]
        ; y = [| 1.0; 1.0 |]
        }
    }
  in
  let b_in = [| 1.0e7; 1.0e6; 1.0e5; 1.0e4 |] in
  let el_zero = { Reconr.energies_ev = [| 1.0e4; 1.0e7 |]; sigma_b = [| 0.0; 0.0 |] } in
  let csr_in =
    Groupr.elastic_transfer_csr
      ~awr:237.0
      ~max_l:1
      ~bounds_ev:b_in
      ~flux:[| 1.0; 1.0; 1.0 |]
      ~sigma_el:el_zero
      ~mf4_el:None
      ~mf3:[ mf3_51 ]
      ()
  in
  let p0 = csr_in.(0) in
  let mutable off_sum = 0.0 in
  for dst = 0 to 2 do
    for idx = p0.indptr.(dst) to p0.indptr.(dst + 1) - 1 do
      if dst > p0.indices.(idx) then off_sum <- off_sum +. p0.values.(idx)
    done
  done;
  Alcotest.(check bool) "discrete MT=51 downscatters" true (off_sum > 0.0);
  (* 4. Fission-rate-weighted nubar weights toward high-fission/low-energy side. *)
  let nb_tab : Mf1_nubar.nubar_section =
    { mt = 456
    ; data = Mf1_nubar.Polynomial [| 2.0; 2.0e-7 |]
    ; delayed_lambda_s_inv = [||]
    }
  in
  let es_f = [| 1.0e7; 2.0e7 |] in
  let xs_f : Reconr.reconstructed_nuclide =
    { total =
        { grid = { energies_ev = es_f; sigma_b = [| 10.0; 10.0 |] }
        ; n_intervals_split = 0
        ; max_rel_error = 0.0
        }
    ; elastic = { energies_ev = es_f; sigma_b = [| 5.0; 5.0 |] }
    ; capture = { energies_ev = es_f; sigma_b = [| 0.0; 0.0 |] }
    ; fission = { energies_ev = es_f; sigma_b = [| 5.0; 5.0 |] }
    ; other = { energies_ev = es_f; sigma_b = [| 0.0; 0.0 |] }
    }
  in
  let cfg_f : Njoy_pipeline.groupr_config =
    { energy_bounds_ev = Units.ev_array [| 2.0e7; 1.0e7 |]
    ; legendre_order_max = 0
    ; weight_mode = Njoy_pipeline.Iwt4_analytic Njoy_pipeline.default_iwt4_params
    ; temps_k = [| Units.kelvin 300.0 |]
    ; sigma0_b = Units.barn_array [| 1.0e10 |]
    }
  in
  let ni_f : Groupr.nuclide_inputs =
    { zai
    ; awr = 237.0
    ; temps = [| { temp_k = Units.kelvin 300.0; xs = xs_f; urr_tables = [||] } |]
    ; nubars = [ nb_tab ]
    ; mf4 = []
    ; mf5 = []
    ; mf6 = []
    }
  in
  match Groupr.collapse_nuclide ~cfg:cfg_f ni_f with
  | Error e -> Alcotest.fail (Atome_error.Groupr.to_string e)
  | Ok gn ->
    let mid_nu = 2.0 +. (2.0e-7 *. sqrt (1.0e7 *. 2.0e7)) in
    Alcotest.(check bool)
      "fission-weighted nubar below geometric midpoint on fast tail"
      true
      (gn.nu_prompt.(0) < mid_nu)
;;

let test_groupr_upscatter_p1_mf6_chi_fixes () =
  let zai =
    match Nuclide_id.make ~z:42 ~a:95 ~isomer:0 with
    | Ok id -> id
    | Error e -> Alcotest.fail (Atome_error.Nuclide_id.to_string e)
  in
  let mk_tab1_const lo hi y : Endf_tab.tab1 =
    { Endf_tab.c1 = 0.0
    ; c2 = 0.0
    ; l1 = 0
    ; l2 = 0
    ; regions = [| { nbt = 2; law = Endf_tab.Lin_lin } |]
    ; x = [| lo; hi |]
    ; y = [| y; y |]
    }
  in
  (* 1. MF=6 LAW=1 with upscatter (e_out > e_in) clamped when allow_upscatter=false, and
        linear e_in interpolation between bracketing tables. *)
  let mf6_law1 : Mf6_correlated.mf6_section =
    { mt = 91
    ; frame_lab = true
    ; products =
        [| { zap = 1.0
           ; awp = 1.0
           ; lip = 0
           ; law = 1
           ; yield = mk_tab1_const 1.0e4 2.0e7 1.0
           ; data =
               Mf6_correlated.Continuum_law1
                 { lang = 1
                 ; lep = 2
                 ; entries =
                     [| { e_in_ev = 1.0e5
                        ; nd = 0
                        ; e_out_ev = [| 2.0e6; 3.0e6 |]
                        ; b_coeffs = [| [| 1.0; 0.3 |]; [| 1.0; 0.3 |] |]
                        }
                      ; { e_in_ev = 1.0e7
                        ; nd = 0
                        ; e_out_ev = [| 5.0e4; 8.0e4 |]
                        ; b_coeffs = [| [| 1.0; 0.1 |]; [| 1.0; 0.1 |] |]
                        }
                     |]
                 }
           }
        |]
    }
  in
  let bounds_4g = [| 1.0e7; 1.0e6; 1.0e5; 1.0e4; 1.0e3 |] in
  let tm_mid =
    Mf6_correlated.transfer_moments mf6_law1 ~e_in_ev:5.05e6 ~bounds_ev:bounds_4g ~max_l:1
  in
  (* Under ENDF-6 §6.2.3.1 unit-base interpolation at midpoint e_in=5.05e6 (frac=0.5), the
     domain maps to [1.025e6, 1.54e6] entirely inside grp 0 (1e6..1e7), with P1 blended
     from 0.3 and 0.1 to 0.2. *)
  Alcotest.(check (float 1e-12))
    "MF=6 LAW=1 unit-base maps midpoint into grp 0"
    1.0
    tm_mid.(0).(0);
  Alcotest.(check (float 1e-12))
    "MF=6 LAW=1 unit-base leaves grp 2 empty"
    0.0
    tm_mid.(0).(2);
  Alcotest.(check (float 1e-12))
    "MF=6 LAW=1 e_in interpolation blends P1"
    0.2
    tm_mid.(1).(0);
  let mf3_91 : Mf3_xs.mf3_section =
    { mt = 91
    ; qm_ev = Units.ev 0.0
    ; qi_ev = Units.ev 0.0
    ; lr = 0
    ; table = mk_tab1_const 1.0e3 1.0e7 2.0
    }
  in
  let es_4g = [| 1.0e3; 1.0e4; 1.0e5; 1.0e6; 1.0e7 |] in
  let xs_4g : Reconr.reconstructed_nuclide =
    { total =
        { grid = { energies_ev = es_4g; sigma_b = Array.make 5 10.0 }
        ; n_intervals_split = 0
        ; max_rel_error = 0.0
        }
    ; elastic = { energies_ev = es_4g; sigma_b = Array.make 5 6.0 }
    ; capture = { energies_ev = es_4g; sigma_b = Array.make 5 2.0 }
    ; fission = { energies_ev = es_4g; sigma_b = Array.make 5 0.0 }
    ; other = { energies_ev = es_4g; sigma_b = Array.make 5 2.0 }
    }
  in
  let cfg_4g : Njoy_pipeline.groupr_config =
    { energy_bounds_ev = Units.ev_array bounds_4g
    ; legendre_order_max = 1
    ; weight_mode = Njoy_pipeline.Iwt4_analytic Njoy_pipeline.default_iwt4_params
    ; temps_k = [| Units.kelvin 300.0 |]
    ; sigma0_b = Units.barn_array [| 1.0e10; 10.0 |]
    }
  in
  let ni_up : Groupr.nuclide_inputs =
    { zai
    ; awr = 94.0
    ; temps = [| { temp_k = Units.kelvin 300.0; xs = xs_4g; urr_tables = [||] } |]
    ; nubars = []
    ; mf4 = []
    ; mf5 = []
    ; mf6 = [ mf6_law1 ]
    }
  in
  (match
     Groupr.collapse_nuclide ~allow_upscatter:false ~mf3:[ mf3_91 ] ~cfg:cfg_4g ni_up
   with
   | Error e -> Alcotest.fail (Atome_error.Groupr.to_string e)
   | Ok gn ->
     Array.iteri
       (fun l (csr : Gendf.csr_scatter) ->
         for dst = 0 to csr.n_rows - 1 do
           for k = csr.indptr.(dst) to csr.indptr.(dst + 1) - 1 do
             let src = csr.indices.(k) in
             let v = csr.values.(k) in
             Alcotest.(check bool)
               (Printf.sprintf "allow_upscatter=false l=%d (%d->%d)" l src dst)
               false
               (src > dst && abs_float v > 0.0)
           done
         done)
       gn.scatter_l);
  (* 2. MF=6 LAW=2 (lang=0, isotropic) discrete inelastic (MT=51, Q=-1 MeV) downscatters
     0->1. *)
  let mf3_51 : Mf3_xs.mf3_section =
    { mt = 51
    ; qm_ev = Units.ev (-1.0e6)
    ; qi_ev = Units.ev (-1.0e6)
    ; lr = 0
    ; table = mk_tab1_const 1.01e6 1.0e7 2.0
    }
  in
  let mf6_law2 : Mf6_correlated.mf6_section =
    { mt = 51
    ; frame_lab = false
    ; products =
        [| { zap = 1.0
           ; awp = 1.0
           ; lip = 0
           ; law = 2
           ; yield = mk_tab1_const 1.01e6 1.0e7 1.0
           ; data = Mf6_correlated.Two_body_law2 { lang = 0; entries = [| 1.0e6, [||] |] }
           }
        |]
    }
  in
  let csr_l2 =
    Groupr.elastic_transfer_csr
      ~awr:55.0
      ~max_l:1
      ~bounds_ev:bounds_4g
      ~flux:(Array.make 4 1.0)
      ~sigma_el:{ Reconr.energies_ev = [| 1.0e3; 1.0e7 |]; sigma_b = [| 0.0; 0.0 |] }
      ~mf4_el:None
      ~mf6_sections:[ mf6_law2 ]
      ~mf3:[ mf3_51 ]
      ()
  in
  let p0_l2 = csr_l2.(0) in
  let mutable ds_0_to_1 = 0.0 in
  for k = p0_l2.indptr.(1) to p0_l2.indptr.(2) - 1 do
    if p0_l2.indices.(k) = 0 then ds_0_to_1 <- ds_0_to_1 +. p0_l2.values.(k)
  done;
  Alcotest.(check bool) "MF=6 LAW=2 MT=51 downscatters 0->1" true (ds_0_to_1 > 0.0);
  (* 3. p1_out_scatter populates f_factors[p1_transport]: 1.0 at inf, differs from f_total
     at finite s0. *)
  let es_res = [| 1.0e3; 5.0e3; 5.05e3; 5.1e3; 1.0e4 |] in
  let el_res = [| 5.0; 5.0; 50.0; 5.0; 5.0 |] in
  let cap_res = [| 1.0; 1.0; 10.0; 1.0; 1.0 |] in
  let tot_res = Array.init 5 (fun i -> el_res.(i) +. cap_res.(i)) in
  let xs_res : Reconr.reconstructed_nuclide =
    { total =
        { grid = { energies_ev = es_res; sigma_b = tot_res }
        ; n_intervals_split = 0
        ; max_rel_error = 0.0
        }
    ; elastic = { energies_ev = es_res; sigma_b = el_res }
    ; capture = { energies_ev = es_res; sigma_b = cap_res }
    ; fission = { energies_ev = es_res; sigma_b = Array.make 5 0.0 }
    ; other = { energies_ev = es_res; sigma_b = Array.make 5 0.0 }
    }
  in
  let cfg_p1 : Njoy_pipeline.groupr_config =
    { energy_bounds_ev = Units.ev_array [| 1.0e4; 1.0e3 |]
    ; legendre_order_max = 1
    ; weight_mode = Njoy_pipeline.Iwt4_analytic Njoy_pipeline.default_iwt4_params
    ; temps_k = [| Units.kelvin 300.0 |]
    ; sigma0_b = Units.barn_array [| 1.0e10; 10.0 |]
    }
  in
  let ni_p1 : Groupr.nuclide_inputs =
    { zai
    ; awr = 2.0
    ; temps = [| { temp_k = Units.kelvin 300.0; xs = xs_res; urr_tables = [||] } |]
    ; nubars = []
    ; mf4 = []
    ; mf5 = []
    ; mf6 = []
    }
  in
  (match Groupr.collapse_nuclide ~cfg:cfg_p1 ni_p1 with
   | Error e -> Alcotest.fail (Atome_error.Groupr.to_string e)
   | Ok gn ->
     Alcotest.(check bool)
       "scatter_l[1] nonzero"
       true
       (Array.length gn.scatter_l.(1).values > 0);
     (* f_factors layout: [rx_ss * n_t * n_s0 * g]; n_t=1, n_s0=2, g=1 *)
     let f_tot_s0 = gn.f_factors.((0 * 2) + 1) in
     let f_p1_inf = gn.f_factors.((4 * 2) + 0) in
     let f_p1_s0 = gn.f_factors.((4 * 2) + 1) in
     Alcotest.(check (float 1e-12)) "f_p1 at (T0, inf) == 1.0" 1.0 f_p1_inf;
     Alcotest.(check bool)
       "f_p1 finite positive"
       true
       (Float.is_finite f_p1_s0 && f_p1_s0 > 0.0);
     Alcotest.(check bool)
       "f_p1 differs from f_total at finite s0"
       true
       (abs_float (f_p1_s0 -. f_tot_s0) > 1e-6));
  (* 4. Mf5_energy Tabulated_lf1 handles different e_out domains and clamps e_in. *)
  let t_lo = mk_tab1_const 0.0 5.0e6 0.2 in
  let t_hi = mk_tab1_const 0.0 1.0e7 0.1 in
  let tab2 : Endf_tab.tab2 =
    { Endf_tab.c1 = 0.0
    ; c2 = 0.0
    ; l1 = 0
    ; l2 = 0
    ; regions = [| { nbt = 2; law = Endf_tab.Lin_lin } |]
    ; z = [| 1.0e6; 1.0e7 |]
    ; tables = [| t_lo; t_hi |]
    }
  in
  let sec_lf1 : Mf5_energy.mf5_section =
    { mt = 18
    ; subsections =
        [| { lf = 1
           ; p_e = mk_tab1_const 0.0 2.0e7 1.0
           ; law = Mf5_energy.Tabulated_lf1 tab2
           }
        |]
    }
  in
  let v_mid = Mf5_energy.eval_spectrum sec_lf1 ~e_in_ev:5.5e6 ~e_out_ev:7.0e6 in
  Alcotest.(check (float 1e-9))
    "LF=1 mid e_in at e_out=7MeV uses unit-base interpolation on [0, 7.5MeV]"
    (2.0 /. 15.0)
    v_mid;
  let v_outside = Mf5_energy.eval_spectrum sec_lf1 ~e_in_ev:5.5e6 ~e_out_ev:8.0e6 in
  Alcotest.(check (float 1e-12))
    "LF=1 mid e_in outside unit-base [0, 7.5MeV] == 0"
    0.0
    v_outside;
  let v_lo_clamp = Mf5_energy.eval_spectrum sec_lf1 ~e_in_ev:1.0e5 ~e_out_ev:2.0e6 in
  Alcotest.(check (float 1e-9)) "LF=1 clamps low e_in" 0.2 v_lo_clamp;
  let v_hi_clamp = Mf5_energy.eval_spectrum sec_lf1 ~e_in_ev:2.0e7 ~e_out_ev:7.0e6 in
  Alcotest.(check (float 1e-9)) "LF=1 clamps high e_in" 0.1 v_hi_clamp
;;

let test_groupr_v4_parity_physics_fixes () =
  let zai =
    match Nuclide_id.make ~z:92 ~a:238 ~isomer:0 with
    | Ok id -> id
    | Error e -> Alcotest.fail (Atome_error.Nuclide_id.to_string e)
  in
  let p = Njoy_pipeline.default_iwt4_params in
  (* 1. solve_slowing_down_flux constant-scattering identity (1/E) & thermal continuity. *)
  let n_pts = 400 in
  let e_lo_sd = 1.0e-4 in
  let e_hi_sd = 5000.0 in
  let es_sd =
    Array.init n_pts (fun i ->
      e_lo_sd *. ((e_hi_sd /. e_lo_sd) ** (float_of_int i /. float_of_int (n_pts - 1))))
  in
  let tot_sd = Array.make n_pts 10.0 in
  let el_sd = Array.make n_pts 10.0 in
  let s0_sd = 100.0 in
  let phi_sd =
    Groupr.solve_slowing_down_flux
      ~awr:237.0
      ~sigma0_b:s0_sd
      ~fehi_ev:4000.0
      ~sigpot_b:10.0
      ~iwt4:p
      ~energies_ev:es_sd
      ~sigma_tot_b:tot_sd
      ~sigma_el_b:el_sd
  in
  let eb = Units.to_float p.eb_ev in
  for i = 0 to n_pts - 1 do
    let e = es_sd.(i) in
    let w_e = Groupr.eval_iwt4 p e in
    if e >= 1.0 && e <= 4000.0
    then (
      let rel = abs_float (phi_sd.(i) -. w_e) /. w_e in
      Alcotest.(check bool)
        (Printf.sprintf "1/E identity at E=%.3f eV (rel=%.4f)" e rel)
        true
        (rel < 0.01))
    else if e < eb
    then (
      let expect = w_e *. (s0_sd /. (10.0 +. s0_sd)) in
      let rel = abs_float (phi_sd.(i) -. expect) /. expect in
      Alcotest.(check bool)
        (Printf.sprintf "thermal continuity at E=%.4e eV (rel=%.4f)" e rel)
        true
        (rel < 0.01))
  done;
  (* 2. Purr small-xi Voigt accuracy at E = 40 keV, T = 900 K. *)
  let pt : Mf2_resonance.urr_energy_point =
    { energy_ev = Units.ev 4.0e4
    ; d_ev = 20.0
    ; gx_ev = 0.0
    ; gn_ev = 2.0e-3
    ; gg_ev = 23.0e-3
    ; gf_ev = 0.0
    }
  in
  let grp : Mf2_resonance.urr_j_group =
    { l = 0
    ; aj = 0.5
    ; awri = 237.0
    ; amux = 0.0
    ; amun = 1.0
    ; amug = 0.0
    ; amuf = 0.0
    ; interp = Endf_tab.Lin_lin
    ; points = [| pt |]
    }
  in
  let ur : Mf2_resonance.unresolved_range =
    { e_lo_ev = Units.ev 2.0e4
    ; e_hi_ev = Units.ev 1.0e5
    ; lrf = 2
    ; lssf = 0
    ; spin = 0.0
    ; ap_1e12cm = 0.94
    ; points = [| pt |]
    ; groups = [| grp |]
    }
  in
  let purr_cfg = Njoy_pipeline.default_purr_config in
  (match
     ( Purr.generate_table
         ~zai
         ~temp_idx:0
         ~e_idx:0
         ~temp_k:900.0
         ~energy_ev:4.0e4
         ~cfg:purr_cfg
         ur
     , Purr.generate_table
         ~zai
         ~temp_idx:0
         ~e_idx:0
         ~temp_k:900.0
         ~energy_ev:4.0e4
         ~cfg:purr_cfg
         ur )
   with
   | Error e, _ | _, Error e -> Alcotest.fail (Atome_error.Purr.to_string e)
   | Ok t1, Ok t2 ->
     let _, _, _, cap_100 = Purr.bondarenko_shielded t1 ~sigma0_b:100.0 in
     let _, _, _, cap_inf = Purr.bondarenko_shielded t1 ~sigma0_b:1.0e10 in
     let _, _, _, cap_100_2 = Purr.bondarenko_shielded t2 ~sigma0_b:100.0 in
     Alcotest.(check (float 0.0)) "Purr deterministic cap_100" cap_100 cap_100_2;
     let f_cap = cap_100 /. cap_inf in
     Alcotest.(check bool)
       (Printf.sprintf "Purr small-xi f_cap=%.4f in (0.85, 1.0)" f_cap)
       true
       (f_cap > 0.85 && f_cap < 1.0));
  (* 3. Madland-Nix LF=12 exact normalization and mean energy. *)
  let mk_tab1_const lo hi y : Endf_tab.tab1 =
    { Endf_tab.c1 = 0.0
    ; c2 = 0.0
    ; l1 = 0
    ; l2 = 0
    ; regions = [| { nbt = 2; law = Endf_tab.Lin_lin } |]
    ; x = [| lo; hi |]
    ; y = [| y; y |]
    }
  in
  let mn_sec : Mf5_energy.mf5_section =
    { mt = 18
    ; subsections =
        [| { lf = 12
           ; p_e = mk_tab1_const 0.0 2.0e7 1.0
           ; law =
               Mf5_energy.Madland_nix_lf12
                 { efl = 0.5e6; efh = 0.5e6; tm = mk_tab1_const 0.0 2.0e7 1.0e6 }
           }
        |]
    }
  in
  let n_int = 6000 in
  let e_max_mn = 3.0e7 in
  let de_mn = e_max_mn /. float_of_int n_int in
  let mutable mn_norm = 0.0 in
  let mutable mn_eavg = 0.0 in
  for k = 0 to n_int - 1 do
    let e = (float_of_int k +. 0.5) *. de_mn in
    let v = Mf5_energy.eval_spectrum mn_sec ~e_in_ev:1.0e6 ~e_out_ev:e in
    mn_norm <- mn_norm +. (v *. de_mn);
    mn_eavg <- mn_eavg +. (e *. v *. de_mn)
  done;
  let mean_mev = mn_eavg /. mn_norm *. 1.0e-6 in
  Alcotest.(check (float 1e-3)) "Madland-Nix normalization == 1.0" 1.0 mn_norm;
  Alcotest.(check (float 5e-3))
    "Madland-Nix mean energy == 1.8333 MeV"
    (0.5 +. (4.0 /. 3.0))
    mean_mev;
  (* 4. Heavy-nucleus narrow elastic downscatter (U-238 g=11 analog). *)
  let b_u238 = [| 67379.0; 40868.0; 24788.0 |] in
  let el_u238 : Reconr.pointwise_xs =
    { energies_ev = [| 24788.0; 67379.0 |]; sigma_b = [| 12.0; 12.0 |] }
  in
  let csr_u238 =
    Groupr.elastic_transfer_csr
      ~awr:237.0
      ~max_l:1
      ~bounds_ev:b_u238
      ~flux:[| 1.0; 1.0 |]
      ~sigma_el:el_u238
      ~mf4_el:None
      ()
  in
  let p0_u = csr_u238.(0) in
  let mutable ds_01 = 0.0 in
  for k = p0_u.indptr.(1) to p0_u.indptr.(2) - 1 do
    if p0_u.indices.(k) = 0 then ds_01 <- ds_01 +. p0_u.values.(k)
  done;
  let a = 237.0 in
  let alpha = ((a -. 1.0) /. (a +. 1.0)) ** 2.0 in
  let analytic_01 =
    12.0
    /. log (67379.0 /. 40868.0)
    *. ((1.0 -. alpha +. (alpha *. log alpha)) /. (1.0 -. alpha))
  in
  let rel_01 = abs_float (ds_01 -. analytic_01) /. analytic_01 in
  Alcotest.(check bool)
    (Printf.sprintf
       "U-238 g=11 elastic 0->1=%.5f vs analytic=%.5f (rel=%.4f)"
       ds_01
       analytic_01
       rel_01)
    true
    (rel_01 < 0.05);
  (* 5. LSSF=0 URR elastic populates scatter_l[1]. *)
  let mk_urr_tbl e_ev =
    { Njoy_pipeline.energy_ev = Units.ev e_ev
    ; bands =
        [| { prob = 0.5
           ; tot_b = Units.barn 12.0
           ; ela_b = Units.barn 10.0
           ; fis_b = Units.barn 0.0
           ; cap_b = Units.barn 2.0
           }
         ; { prob = 0.5
           ; tot_b = Units.barn 20.0
           ; ela_b = Units.barn 15.0
           ; fis_b = Units.barn 0.0
           ; cap_b = Units.barn 5.0
           }
        |]
    }
  in
  let es_l0 = [| 2.0e4; 8.0e4 |] in
  let xs_l0 : Reconr.reconstructed_nuclide =
    { total =
        { grid = { energies_ev = es_l0; sigma_b = [| 0.0; 0.0 |] }
        ; n_intervals_split = 0
        ; max_rel_error = 0.0
        }
    ; elastic = { energies_ev = es_l0; sigma_b = [| 0.0; 0.0 |] }
    ; capture = { energies_ev = es_l0; sigma_b = [| 0.0; 0.0 |] }
    ; fission = { energies_ev = es_l0; sigma_b = [| 0.0; 0.0 |] }
    ; other = { energies_ev = es_l0; sigma_b = [| 0.0; 0.0 |] }
    }
  in
  let cfg_l0 : Njoy_pipeline.groupr_config =
    { energy_bounds_ev = Units.ev_array [| 6.0e4; 3.0e4 |]
    ; legendre_order_max = 1
    ; weight_mode = Njoy_pipeline.Iwt4_analytic p
    ; temps_k = [| Units.kelvin 900.0 |]
    ; sigma0_b = Units.barn_array [| 1.0e10; 100.0 |]
    }
  in
  let ni_l0 : Groupr.nuclide_inputs =
    { zai
    ; awr = 237.0
    ; temps =
        [| { temp_k = Units.kelvin 900.0
           ; xs = xs_l0
           ; urr_tables = [| mk_urr_tbl 2.0e4; mk_urr_tbl 8.0e4 |]
           }
        |]
    ; nubars = []
    ; mf4 = []
    ; mf5 = []
    ; mf6 = []
    }
  in
  match Groupr.collapse_nuclide ~urr_lssf:0 ~cfg:cfg_l0 ni_l0 with
  | Error e -> Alcotest.fail (Atome_error.Groupr.to_string e)
  | Ok gn ->
    let s1 = gn.scatter_l.(1) in
    let has_nz = Array.exists (fun v -> abs_float v > 0.0) s1.values in
    Alcotest.(check bool) "LSSF=0 URR elastic populates scatter_l[1]" true has_nz
;;

let test_groupr_v5_parity_physics_fixes () =
  let zai =
    match Nuclide_id.make ~z:92 ~a:238 ~isomer:0 with
    | Ok id -> id
    | Error e -> Alcotest.fail (Atome_error.Nuclide_id.to_string e)
  in
  let p = Njoy_pipeline.default_iwt4_params in
  (* 1. URR P1 current-weighted Bondarenko (1/(t+s0)^2) < P0 (1/(t+s0)) < inf. *)
  let tbl : Njoy_pipeline.prob_table =
    { Njoy_pipeline.energy_ev = Units.ev 4.0e4
    ; bands =
        [| { prob = 0.5
           ; tot_b = Units.barn 10.0
           ; ela_b = Units.barn 8.0
           ; fis_b = Units.barn 0.0
           ; cap_b = Units.barn 2.0
           }
         ; { prob = 0.5
           ; tot_b = Units.barn 50.0
           ; ela_b = Units.barn 40.0
           ; fis_b = Units.barn 0.0
           ; cap_b = Units.barn 10.0
           }
        |]
    }
  in
  let s0 = 30.0 in
  let tot_inf, _, _, _ = Purr.bondarenko_shielded tbl ~sigma0_b:1.0e10 in
  let tot_p0, ela_p0, _, _ = Purr.bondarenko_shielded tbl ~sigma0_b:s0 in
  let tot_p1, ela_p1 = Purr.bondarenko_shielded_p1 tbl ~sigma0_b:s0 in
  let w0_a = 0.5 /. (10.0 +. s0) in
  let w0_b = 0.5 /. (50.0 +. s0) in
  let w1_a = w0_a /. (10.0 +. s0) in
  let w1_b = w0_b /. (50.0 +. s0) in
  let exp_tot_p1 = ((w1_a *. 10.0) +. (w1_b *. 50.0)) /. (w1_a +. w1_b) in
  let exp_ela_p1 = ((w1_a *. 8.0) +. (w1_b *. 40.0)) /. (w1_a +. w1_b) in
  Alcotest.(check (float 1e-12)) "URR P1 tot matches 1/(t+s0)^2" exp_tot_p1 tot_p1;
  Alcotest.(check (float 1e-12)) "URR P1 ela matches 1/(t+s0)^2" exp_ela_p1 ela_p1;
  Alcotest.(check bool)
    (Printf.sprintf "URR P1 %.6f < P0 %.6f < inf %.6f" tot_p1 tot_p0 tot_inf)
    true
    (tot_p1 < tot_p0 && tot_p0 < tot_inf && ela_p1 < ela_p0);
  let es_u = [| 2.0e4; 8.0e4 |] in
  let xs_u : Reconr.reconstructed_nuclide =
    { total =
        { grid = { energies_ev = es_u; sigma_b = [| 30.0; 30.0 |] }
        ; n_intervals_split = 0
        ; max_rel_error = 0.0
        }
    ; elastic = { energies_ev = es_u; sigma_b = [| 24.0; 24.0 |] }
    ; capture = { energies_ev = es_u; sigma_b = [| 6.0; 6.0 |] }
    ; fission = { energies_ev = es_u; sigma_b = [| 0.0; 0.0 |] }
    ; other = { energies_ev = es_u; sigma_b = [| 0.0; 0.0 |] }
    }
  in
  let cfg_u : Njoy_pipeline.groupr_config =
    { energy_bounds_ev = Units.ev_array [| 6.0e4; 3.0e4 |]
    ; legendre_order_max = 1
    ; weight_mode = Njoy_pipeline.Iwt4_analytic p
    ; temps_k = [| Units.kelvin 900.0 |]
    ; sigma0_b = Units.barn_array [| 1.0e10; s0 |]
    }
  in
  let tbl2 = { tbl with energy_ev = Units.ev 8.0e4 } in
  let ni_u : Groupr.nuclide_inputs =
    { zai
    ; awr = 237.0
    ; temps =
        [| { temp_k = Units.kelvin 900.0
           ; xs = xs_u
           ; urr_tables = [| { tbl with energy_ev = Units.ev 2.0e4 }; tbl2 |]
           }
        |]
    ; nubars = []
    ; mf4 = []
    ; mf5 = []
    ; mf6 = []
    }
  in
  (match Groupr.collapse_nuclide ~urr_lssf:1 ~cfg:cfg_u ni_u with
   | Error e -> Alcotest.fail (Atome_error.Groupr.to_string e)
   | Ok gn ->
     (* f_factors layout: [rx * (nt*ns0*ng) + t*(ns0*ng) + s0*ng + g] *)
     let f_tot = gn.f_factors.((0 * 2) + 1) in
     let f_p1 = gn.f_factors.((4 * 2) + 1) in
     Alcotest.(check bool)
       (Printf.sprintf "LSSF=1 URR f_p1_transport=%.6f < f_total=%.6f" f_p1 f_tot)
       true
       (f_p1 < f_tot));
  (* 2. iwt=-4 flux continuity across fehi=4000 eV (sigpot_b = sigma_tot = 11.2 b). *)
  let es_f = [| 3000.0; 3999.99; 4000.01; 6000.0 |] in
  let xs_f : Reconr.reconstructed_nuclide =
    { total =
        { grid = { energies_ev = es_f; sigma_b = [| 11.2; 11.2; 11.2; 11.2 |] }
        ; n_intervals_split = 0
        ; max_rel_error = 0.0
        }
    ; elastic = { energies_ev = es_f; sigma_b = [| 10.2; 10.2; 9.2; 9.2 |] }
    ; capture = { energies_ev = es_f; sigma_b = [| 1.0; 1.0; 2.0; 2.0 |] }
    ; fission = { energies_ev = es_f; sigma_b = [| 0.0; 0.0; 0.0; 0.0 |] }
    ; other = { energies_ev = es_f; sigma_b = [| 0.0; 0.0; 0.0; 0.0 |] }
    }
  in
  let cfg_f : Njoy_pipeline.groupr_config =
    { energy_bounds_ev = Units.ev_array [| 5530.8; 3354.6 |]
    ; legendre_order_max = 0
    ; weight_mode =
        Njoy_pipeline.Iwt_neg4_slowing_down
          { iwt4 = p
          ; fehi_ev = Units.ev 4000.0
          ; sigpot_b = Units.barn 11.2
          ; nflmax = 5000
          }
    ; temps_k = [| Units.kelvin 900.0 |]
    ; sigma0_b = Units.barn_array [| 1.0e10; 30.0 |]
    }
  in
  let ni_f : Groupr.nuclide_inputs =
    { zai
    ; awr = 237.0
    ; temps = [| { temp_k = Units.kelvin 900.0; xs = xs_f; urr_tables = [||] } |]
    ; nubars = []
    ; mf4 = []
    ; mf5 = []
    ; mf6 = []
    }
  in
  (match Groupr.collapse_nuclide ~cfg:cfg_f ni_f with
   | Error e -> Alcotest.fail (Atome_error.Groupr.to_string e)
   | Ok gn ->
     let f_cap = gn.f_factors.((1 * 2) + 1) in
     let cap_inf = gn.sigma_inf.(2 * 1) in
     let cap_30 = f_cap *. cap_inf in
     let exp_cap =
       ((1.0 *. log (4000.0 /. 3354.6)) +. (2.0 *. log (5530.8 /. 4000.0)))
       /. log (5530.8 /. 3354.6)
     in
     let rel = abs_float (cap_30 -. exp_cap) /. exp_cap in
     Alcotest.(check bool)
       (Printf.sprintf
          "iwt=-4 fehi continuity cap_30=%.5f vs exact=%.5f (rel=%.4f)"
          cap_30
          exp_cap
          rel)
       true
       (rel < 0.01));
  (* 3. Pointwise MF=3 discrete inelastic captures a narrow spike missed by 8-pt GL. *)
  let mf3_spike : Mf3_xs.mf3_section =
    { mt = 51
    ; qm_ev = Units.ev (-1.0e6)
    ; qi_ev = Units.ev (-1.0e6)
    ; lr = 0
    ; table =
        { Endf_tab.c1 = 0.0
        ; c2 = 0.0
        ; l1 = 0
        ; l2 = 0
        ; regions = [| { nbt = 5; law = Endf_tab.Lin_lin } |]
        ; x = [| 2.23e6; 2.48e6; 2.50e6; 2.52e6; 3.68e6 |]
        ; y = [| 0.1; 0.1; 10.1; 0.1; 0.1 |]
        }
    }
  in
  let b_sp = [| 3.68e6; 2.23e6; 1.0e6 |] in
  let csr_sp =
    Groupr.elastic_transfer_csr
      ~awr:55.0
      ~max_l:0
      ~bounds_ev:b_sp
      ~flux:[| 1.0; 1.0 |]
      ~sigma_el:{ Reconr.energies_ev = [| 1.0e6; 3.68e6 |]; sigma_b = [| 0.0; 0.0 |] }
      ~mf4_el:None
      ~mf3:[ mf3_spike ]
      ~iwt4:p
      ()
  in
  let p0_sp = csr_sp.(0) in
  let mutable ds_sp = 0.0 in
  for k = p0_sp.indptr.(1) to p0_sp.indptr.(2) - 1 do
    if p0_sp.indices.(k) = 0 then ds_sp <- ds_sp +. p0_sp.values.(k)
  done;
  let mutable self_sp = 0.0 in
  for k = p0_sp.indptr.(0) to p0_sp.indptr.(1) - 1 do
    if p0_sp.indices.(k) = 0 then self_sp <- self_sp +. p0_sp.values.(k)
  done;
  let tot_sp = ds_sp +. self_sp in
  (* Compute exact iwt=4 flux-weighted average of the triangular spike. *)
  let eval_w e = Groupr.eval_iwt4 p e in
  let n_ref = 2000 in
  let e_a = 2.23e6 in
  let e_b = 3.68e6 in
  let h = (e_b -. e_a) /. float_of_int n_ref in
  let mutable num_ref = 0.0 in
  let mutable den_ref = 0.0 in
  for k = 0 to n_ref - 1 do
    let e = e_a +. ((float_of_int k +. 0.5) *. h) in
    let sig_v =
      if e < 2.48e6 || e > 2.52e6
      then 0.1
      else 0.1 +. (10.0 *. (1.0 -. (abs_float (e -. 2.50e6) /. 2.0e4)))
    in
    let w = eval_w e in
    num_ref <- num_ref +. (w *. sig_v *. h);
    den_ref <- den_ref +. (w *. h)
  done;
  let exp_ds = num_ref /. den_ref in
  let rel_sp = abs_float (tot_sp -. exp_ds) /. exp_ds in
  Alcotest.(check bool)
    (Printf.sprintf
       "Pointwise MF=3 discrete inel spike total=%.5f (0->1=%.5f, 0->0=%.5f) vs \
        exact=%.5f (rel=%.4f)"
       tot_sp
       ds_sp
       self_sp
       exp_ds
       rel_sp)
    true
    (rel_sp < 0.01 && ds_sp > 0.24);
  (* 4. Kalbach-Mann MF=6 LAW=1 LANG=2 Legendre moments (LAB explicit a & CM systematics). *)
  let mk_tab1_const lo hi y : Endf_tab.tab1 =
    { Endf_tab.c1 = 0.0
    ; c2 = 0.0
    ; l1 = 0
    ; l2 = 0
    ; regions = [| { nbt = 2; law = Endf_tab.Lin_lin } |]
    ; x = [| lo; hi |]
    ; y = [| y; y |]
    }
  in
  let a_ex = 1.5 in
  let r_ex = 0.8 in
  let km_lab : Mf6_correlated.mf6_section =
    { mt = 91
    ; frame_lab = true
    ; products =
        [| { zap = 1.0
           ; awp = 1.0
           ; lip = 0
           ; law = 1
           ; yield = mk_tab1_const 1.0e5 2.0e7 1.0
           ; data =
               Mf6_correlated.Continuum_law1
                 { lang = 2
                 ; lep = 2
                 ; entries =
                     [| { e_in_ev = 1.4e7
                        ; nd = 0
                        ; e_out_ev = [| 4.0e6; 5.0e6 |]
                        ; b_coeffs = [| [| 1.0; r_ex; a_ex |]; [| 1.0; r_ex; a_ex |] |]
                        }
                     |]
                 }
           }
        |]
    }
  in
  let bounds_km = [| 2.0e7; 1.0e6; 1.0e5 |] in
  let tm_lab =
    Mf6_correlated.transfer_moments
      ~za:11023
      ~awr:22.79
      km_lab
      ~e_in_ev:1.4e7
      ~bounds_ev:bounds_km
      ~max_l:2
  in
  let coth_a = cosh a_ex /. sinh a_ex in
  let exp_r1 = coth_a -. (1.0 /. a_ex) in
  let exp_p1 = r_ex *. exp_r1 in
  let exp_p2 = 1.0 -. (3.0 *. exp_r1 /. a_ex) in
  Alcotest.(check (float 1e-10)) "Kalbach-Mann LAB P0 == 1" 1.0 tm_lab.(0).(0);
  Alcotest.(check (float 1e-10)) "Kalbach-Mann LAB P1 exact" exp_p1 tm_lab.(1).(0);
  Alcotest.(check (float 1e-10)) "Kalbach-Mann LAB P2 exact" exp_p2 tm_lab.(2).(0);
  let km_cm : Mf6_correlated.mf6_section =
    { mt = 91
    ; frame_lab = false
    ; products =
        [| { zap = 1.0
           ; awp = 1.0
           ; lip = 0
           ; law = 1
           ; yield = mk_tab1_const 1.0e5 2.0e7 1.0
           ; data =
               Mf6_correlated.Continuum_law1
                 { lang = 2
                 ; lep = 2
                 ; entries =
                     [| { e_in_ev = 1.4e7
                        ; nd = 0
                        ; e_out_ev = [| 6.0e6; 7.0e6 |]
                        ; b_coeffs = [| [| 1.0; 0.8 |]; [| 1.0; 0.8 |] |]
                        }
                     |]
                 }
           }
        |]
    }
  in
  let tm_cm_no_boost =
    Mf6_correlated.transfer_moments
      ~za:11023
      ~awr:0.0
      km_cm
      ~e_in_ev:1.4e7
      ~bounds_ev:bounds_km
      ~max_l:1
  in
  let tm_cm_boost =
    Mf6_correlated.transfer_moments
      ~za:11023
      ~awr:22.79
      km_cm
      ~e_in_ev:1.4e7
      ~bounds_ev:bounds_km
      ~max_l:1
  in
  let p1_cm = tm_cm_no_boost.(1).(0) in
  let p1_lab = tm_cm_boost.(1).(0) in
  Alcotest.(check bool)
    (Printf.sprintf "Kalbach-Mann CM->LAB P1_lab=%.5f > P1_cm=%.5f > 0" p1_lab p1_cm)
    true
    (p1_cm > 0.0 && p1_lab > p1_cm)
;;

let test_groupr_v6_parity_physics_fixes () =
  let mk_tab1_const lo hi y : Endf_tab.tab1 =
    { Endf_tab.c1 = 0.0
    ; c2 = 0.0
    ; l1 = 0
    ; l2 = 0
    ; regions = [| { nbt = 2; law = Endf_tab.Lin_lin } |]
    ; x = [| lo; hi |]
    ; y = [| y; y |]
    }
  in
  let p = Njoy_pipeline.default_iwt4_params in
  (* 1. MF=6 LAW=1 coarse-knot segment splitting across group boundaries. *)
  let mf6_coarse : Mf6_correlated.mf6_section =
    { mt = 91
    ; frame_lab = true
    ; products =
        [| { zap = 1.0
           ; awp = 1.0
           ; lip = 0
           ; law = 1
           ; yield = mk_tab1_const 1.0e4 2.0e7 1.0
           ; data =
               Mf6_correlated.Continuum_law1
                 { lang = 1
                 ; lep = 2
                 ; entries =
                     [| { e_in_ev = 5.0e6
                        ; nd = 0
                        ; e_out_ev = [| 1.0e5; 1.0e6 |]
                        ; b_coeffs = [| [| 1.0 |]; [| 1.0 |] |]
                        }
                     |]
                 }
           }
        |]
    }
  in
  let bounds_3g = [| 2.0e6; 5.0e5; 2.0e5; 5.0e4 |] in
  let tm_c =
    Mf6_correlated.transfer_moments
      mf6_coarse
      ~e_in_ev:5.0e6
      ~bounds_ev:bounds_3g
      ~max_l:0
  in
  Alcotest.(check (float 1e-12)) "MF=6 segment split g0" (5.0 /. 9.0) tm_c.(0).(0);
  Alcotest.(check (float 1e-12)) "MF=6 segment split g1" (3.0 /. 9.0) tm_c.(0).(1);
  Alcotest.(check (float 1e-12)) "MF=6 segment split g2" (1.0 /. 9.0) tm_c.(0).(2);
  (* 2. MF=6 MT=5 included in scattering; MT=38 (fission) excluded. *)
  let mf3_5 : Mf3_xs.mf3_section =
    { mt = 5
    ; qm_ev = Units.ev 0.0
    ; qi_ev = Units.ev 0.0
    ; lr = 0
    ; table = mk_tab1_const 1.0e5 2.0e7 2.0
    }
  in
  let mf3_38 : Mf3_xs.mf3_section = { mf3_5 with mt = 38 } in
  let mf6_mt5 : Mf6_correlated.mf6_section =
    { mt = 5
    ; frame_lab = true
    ; products =
        [| { zap = 1.0
           ; awp = 1.0
           ; lip = 0
           ; law = 1
           ; yield = mk_tab1_const 1.0e5 2.0e7 1.0
           ; data =
               Mf6_correlated.Continuum_law1
                 { lang = 1
                 ; lep = 2
                 ; entries =
                     [| { e_in_ev = 5.0e6
                        ; nd = 0
                        ; e_out_ev = [| 2.5e5; 4.0e5 |]
                        ; b_coeffs = [| [| 1.0 |]; [| 1.0 |] |]
                        }
                     |]
                 }
           }
        |]
    }
  in
  let mf6_mt38 = { mf6_mt5 with mt = 38 } in
  let b_2g = [| 1.0e7; 1.0e6; 1.0e5 |] in
  let csr_mt5 =
    Groupr.elastic_transfer_csr
      ~awr:55.0
      ~max_l:0
      ~bounds_ev:b_2g
      ~flux:[| 1.0; 1.0 |]
      ~sigma_el:{ Reconr.energies_ev = [| 1.0e5; 1.0e7 |]; sigma_b = [| 0.0; 0.0 |] }
      ~mf4_el:None
      ~mf6_sections:[ mf6_mt5 ]
      ~mf3:[ mf3_5 ]
      ~iwt4:p
      ()
  in
  let csr_mt38 =
    Groupr.elastic_transfer_csr
      ~awr:55.0
      ~max_l:0
      ~bounds_ev:b_2g
      ~flux:[| 1.0; 1.0 |]
      ~sigma_el:{ Reconr.energies_ev = [| 1.0e5; 1.0e7 |]; sigma_b = [| 0.0; 0.0 |] }
      ~mf4_el:None
      ~mf6_sections:[ mf6_mt38 ]
      ~mf3:[ mf3_38 ]
      ~iwt4:p
      ()
  in
  let ds01 (csr : Gendf.csr_scatter array) =
    let c0 = csr.(0) in
    let mutable acc = 0.0 in
    for k = c0.indptr.(1) to c0.indptr.(2) - 1 do
      if c0.indices.(k) = 0 then acc <- acc +. c0.values.(k)
    done;
    acc
  in
  Alcotest.(check (float 1e-3)) "MF=6 MT=5 transfers 0->1" 2.0 (ds01 csr_mt5);
  Alcotest.(check (float 1e-12)) "MF=6 MT=38 excluded" 0.0 (ds01 csr_mt38);
  (* 3. Pointwise P1 elastic self-shielding integrates mu1_lab_el(E) inside w1. *)
  let fe_zai =
    match Nuclide_id.make ~z:26 ~a:56 ~isomer:0 with
    | Ok id -> id
    | Error e -> Alcotest.fail (Atome_error.Nuclide_id.to_string e)
  in
  let es_p1 = [| 1.0e4; 2.999e4; 3.001e4; 5.0e4 |] in
  let xs_p1 : Reconr.reconstructed_nuclide =
    { total =
        { grid = { energies_ev = es_p1; sigma_b = [| 50.0; 50.0; 5.0; 5.0 |] }
        ; n_intervals_split = 0
        ; max_rel_error = 0.0
        }
    ; elastic = { energies_ev = es_p1; sigma_b = [| 50.0; 50.0; 5.0; 5.0 |] }
    ; capture = { energies_ev = es_p1; sigma_b = [| 0.0; 0.0; 0.0; 0.0 |] }
    ; fission = { energies_ev = es_p1; sigma_b = [| 0.0; 0.0; 0.0; 0.0 |] }
    ; other = { energies_ev = es_p1; sigma_b = [| 0.0; 0.0; 0.0; 0.0 |] }
    }
  in
  let mf4_aniso : Mf4_angle.mf4_section =
    { mt = 2
    ; frame = Mf4_angle.Cm
    ; data =
        Mf4_angle.Legendre
          [| { energy_ev = 1.0e4; coeffs = [| 0.0 |] }
           ; { energy_ev = 2.999e4; coeffs = [| 0.0 |] }
           ; { energy_ev = 3.001e4; coeffs = [| 0.5 |] }
           ; { energy_ev = 5.0e4; coeffs = [| 0.5 |] }
          |]
    }
  in
  let cfg_p1 : Njoy_pipeline.groupr_config =
    { energy_bounds_ev = Units.ev_array [| 5.0e4; 1.0e4 |]
    ; legendre_order_max = 1
    ; weight_mode = Njoy_pipeline.Iwt4_analytic p
    ; temps_k = [| Units.kelvin 300.0 |]
    ; sigma0_b = Units.barn_array [| 1.0e10; 10.0 |]
    }
  in
  let run_p1 mf4_list =
    let ni : Groupr.nuclide_inputs =
      { zai = fe_zai
      ; awr = 55.45
      ; temps = [| { temp_k = Units.kelvin 300.0; xs = xs_p1; urr_tables = [||] } |]
      ; nubars = []
      ; mf4 = mf4_list
      ; mf5 = []
      ; mf6 = []
      }
    in
    match Groupr.collapse_nuclide ~cfg:cfg_p1 ni with
    | Error e -> Alcotest.fail (Atome_error.Groupr.to_string e)
    | Ok gn -> gn.f_factors.((4 * 2) + 1)
  in
  let fp1_aniso = run_p1 [ mf4_aniso ] in
  let fp1_iso = run_p1 [] in
  Alcotest.(check bool)
    (Printf.sprintf
       "Pointwise P1 elastic shielding fp1_aniso=%.6f < fp1_iso=%.6f"
       fp1_aniso
       fp1_iso)
    true
    (fp1_aniso < fp1_iso -. 0.05);
  (* 4. GENDF prefers fast fission_mat_dst over ig=0 and includes MT=105 in absorption. *)
  let rx_by_mt = Hashtbl.create 8 in
  Hashtbl.replace rx_by_mt 1 [| 5.0; 5.0 |];
  Hashtbl.replace rx_by_mt 2 [| 2.0; 2.0 |];
  Hashtbl.replace rx_by_mt 102 [| 1.0; 1.0 |];
  Hashtbl.replace rx_by_mt 105 [| 2.0; 2.0 |];
  let fission_chi_ig0 = Hashtbl.create 2 in
  Hashtbl.replace fission_chi_ig0 0 [| 0.2; 0.8 |];
  let b10_zai =
    match Nuclide_id.make ~z:5 ~a:10 ~isomer:0 with
    | Ok id -> id
    | Error e -> Alcotest.fail (Atome_error.Nuclide_id.to_string e)
  in
  let blk : Gendf.gendf_temp_block =
    { mat = 525
    ; za = 5010
    ; zai = b10_zai
    ; awr = 9.927
    ; temp_k = Units.kelvin 293.6
    ; sigma0_b = Units.barn_array [| 1.0e10 |]
    ; energy_bounds_ev = Units.ev_array [| 1.0e7; 1.0e5; 1.0 |]
    ; rx_by_mt
    ; rx_p1_by_mt = Hashtbl.create 1
    ; flux_by_mt = Hashtbl.create 1
    ; p1_out_scatter = [| 0.0; 0.0 |]
    ; scatter_inf_csr = [||]
    ; fission_mat_dst = [| 0.9; 0.1 |]
    ; fission_chi_buckets = [||]
    ; fission_chi_ig0
    ; delayed_lambda_s_inv = None
    ; nu_delayed_by_family = Hashtbl.create 1
    ; chi_delayed_by_family = None
    ; chi_delayed_abundances = None
    ; legendre_max = 0
    }
  in
  match Gendf.merge_temp_blocks [ blk ] with
  | Error e -> Alcotest.fail (Atome_error.Gendf.to_string e)
  | Ok gn ->
    Alcotest.(check (float 1e-12)) "GENDF fast matrix beats ig=0" 0.9 gn.chi_prompt.(0);
    Alcotest.(check (float 1e-12)) "GENDF MT=105 included in abs" 3.0 gn.sigma_inf.(2)
;;

(* - v7 and v8 ERRORR parity tests section - *)

let test_errorr_v7_physics_parity () =
  let iwt4 = Njoy_pipeline.default_iwt4_params in
  let find_blk (t : Errorr.tape) mt mt1 =
    List.find (fun (b : Errorr.cov_block) -> b.mt = mt && b.mt1 = mt1) t.blocks
  in
  (* 1. MF=35 LB=7 absolute -> relative conversion with chi_prompt + tail cancellation. *)
  let bounds_chi = [| 1.0e7; 1.0e6; 1.0e3; 1.0 |] in
  let ni_chi : Mf3x_cov.ni_sub =
    { lb = 7
    ; ls = 1
    ; ek = [| 1.0; 1.0e3; 1.0e6; 1.0e7 |]
    ; el = [||]
    ; (* 3x3 upper triangle: var(1e-3)=1e-10, cov(0,1)=0, cov(0,2)=0, var(mid)=0.04,
         cov(1,2)=0.01, var(fast)=0.01 *)
      f_vals = [| 1.0e-10; 0.0; 0.0; 0.04; 0.01; 0.01 |]
    }
  in
  let sec_chi : Mf3x_cov.cov_section =
    { mf = 35
    ; mt = 18
    ; za = 92238
    ; awr = 236.0
    ; subsections = [| { mat1 = 0; mt1 = 18; nc = [||]; ni = [| ni_chi |] } |]
    }
  in
  (* Also include a tiny tail group with chi=1e-20 to verify zero blowup. *)
  let ctx_chi : Errorr_native.weight_context =
    { iwt4
    ; broadened_t0 = None
    ; mf3 = []
    ; nubars = []
    ; mf5_fission = None
    ; chi_prompt = Some [| 0.5; 0.4; 1.0e-20 |]
    }
  in
  let tape_chi =
    Errorr_native.collapse_to_errorr_tape
      ~xs_ctx:ctx_chi
      ~mat:9237
      ~za:92238
      ~awr:236.0
      ~temp_k:293.6
      ~energy_bounds_ev:bounds_chi
      [ sec_chi ]
  in
  let b_chi = find_blk tape_chi Errorr.chi_mt Errorr.chi_mt in
  Alcotest.(check (float 1e-10)) "MF35 rel var(0,0)" (0.01 /. 0.25) b_chi.matrix.(0);
  Alcotest.(check (float 1e-10)) "MF35 rel cov(0,1)" (0.01 /. 0.20) b_chi.matrix.(1);
  Alcotest.(check (float 1e-10)) "MF35 rel var(1,1)" (0.04 /. 0.16) b_chi.matrix.(4);
  Alcotest.(check (float 1e-12)) "MF35 tail group zeroed" 0.0 b_chi.matrix.(8);
  (* 2. MF=33 LB=0 absolute -> relative variance AND cross-group correlation across a
     single wide ENDF bin spanning two user groups. *)
  let mk_mf3 mt xs_pts =
    let xs = Array.map fst xs_pts in
    let ys = Array.map snd xs_pts in
    { Mf3_xs.mt
    ; qm_ev = Units.ev 0.0
    ; qi_ev = Units.ev 0.0
    ; lr = 0
    ; table =
        { Endf_tab.c1 = 0.0
        ; c2 = 0.0
        ; l1 = 0
        ; l2 = 0
        ; regions = [| { nbt = Array.length xs; law = Endf_tab.Lin_lin } |]
        ; x = xs
        ; y = ys
        }
    }
  in
  let bounds_2g = [| 100.0; 50.0; 10.0 |] in
  let mf3_const2 = mk_mf3 2 [| 10.0, 4.0; 100.0, 4.0 |] in
  let ni_lb0 : Mf3x_cov.ni_sub =
    { lb = 0; ls = 0; ek = [| 10.0; 100.0 |]; el = [||]; f_vals = [| 0.16 |] }
  in
  let ni_lb1 : Mf3x_cov.ni_sub =
    { lb = 1; ls = 0; ek = [| 10.0; 100.0 |]; el = [||]; f_vals = [| 0.09 |] }
  in
  let ctx_2g : Errorr_native.weight_context =
    { iwt4
    ; broadened_t0 = None
    ; mf3 = [ mf3_const2 ]
    ; nubars = []
    ; mf5_fission = None
    ; chi_prompt = None
    }
  in
  let sec_lb0 : Mf3x_cov.cov_section =
    { mf = 33
    ; mt = 2
    ; za = 11023
    ; awr = 22.8
    ; subsections = [| { mat1 = 0; mt1 = 2; nc = [||]; ni = [| ni_lb0 |] } |]
    }
  in
  let t_lb0 =
    Errorr_native.collapse_to_errorr_tape
      ~xs_ctx:ctx_2g
      ~mat:1125
      ~za:11023
      ~awr:22.8
      ~temp_k:293.6
      ~energy_bounds_ev:bounds_2g
      [ sec_lb0 ]
  in
  let b_lb0 = find_blk t_lb0 2 2 in
  (* Relative var = 0.16 / (4.0 * 4.0) = 0.01 on both diagonal and off-diagonal! *)
  Alcotest.(check (float 1e-10)) "LB=0 rel var(0,0)" 0.01 b_lb0.matrix.(0);
  Alcotest.(check (float 1e-10)) "LB=0 rel cov(0,1)" 0.01 b_lb0.matrix.(1);
  Alcotest.(check (float 1e-10)) "LB=0 rel var(1,1)" 0.01 b_lb0.matrix.(3);
  let sec_lb1 : Mf3x_cov.cov_section =
    { mf = 33
    ; mt = 2
    ; za = 11023
    ; awr = 22.8
    ; subsections = [| { mat1 = 0; mt1 = 2; nc = [||]; ni = [| ni_lb1 |] } |]
    }
  in
  let t_lb1 =
    Errorr_native.collapse_to_errorr_tape
      ~xs_ctx:ctx_2g
      ~mat:1125
      ~za:11023
      ~awr:22.8
      ~temp_k:293.6
      ~energy_bounds_ev:bounds_2g
      [ sec_lb1 ]
  in
  let b_lb1 = find_blk t_lb1 2 2 in
  Alcotest.(check (float 1e-10)) "LB=1 off-diag cov(0,1)" 0.09 b_lb1.matrix.(1);
  (* 3. Threshold reaction MT=16 straddling group 0, zero in group 1. *)
  let bounds_thr = [| 2.0e7; 5.0e6; 1.0e5 |] in
  let mf3_16 = mk_mf3 16 [| 1.0e7, 0.0; 2.0e7, 2.0 |] in
  let ni_16 : Mf3x_cov.ni_sub =
    { lb = 1; ls = 0; ek = [| 1.0e5; 2.0e7 |]; el = [||]; f_vals = [| 0.04 |] }
  in
  let ctx_thr : Errorr_native.weight_context =
    { iwt4
    ; broadened_t0 = None
    ; mf3 = [ mf3_16 ]
    ; nubars = []
    ; mf5_fission = None
    ; chi_prompt = None
    }
  in
  let t_thr =
    Errorr_native.collapse_to_errorr_tape
      ~xs_ctx:ctx_thr
      ~mat:9237
      ~za:92238
      ~awr:236.0
      ~temp_k:293.6
      ~energy_bounds_ev:bounds_thr
      [ { mf = 33
        ; mt = 16
        ; za = 92238
        ; awr = 236.0
        ; subsections = [| { mat1 = 0; mt1 = 16; nc = [||]; ni = [| ni_16 |] } |]
        }
      ]
  in
  let b_16 = find_blk t_thr 16 16 in
  Alcotest.(check (float 1e-10)) "MT=16 var(0,0) above threshold" 0.04 b_16.matrix.(0);
  Alcotest.(check (float 1e-12)) "MT=16 var(1,1) below threshold" 0.0 b_16.matrix.(3);
  (* 4. NC LTY=0 cross-section ratio weighting + symmetric partner + synthesized cross. *)
  let mf3_51 = mk_mf3 51 [| 10.0, 1.0; 100.0, 1.0 |] in
  let mf3_52 = mk_mf3 52 [| 10.0, 3.0; 100.0, 3.0 |] in
  let mf3_4 = mk_mf3 4 [| 10.0, 4.0; 100.0, 4.0 |] in
  let mf3_102 = mk_mf3 102 [| 10.0, 2.0; 100.0, 2.0 |] in
  let ctx_nc : Errorr_native.weight_context =
    { iwt4
    ; broadened_t0 = None
    ; mf3 = [ mf3_51; mf3_52; mf3_4; mf3_102 ]
    ; nubars = []
    ; mf5_fission = None
    ; chi_prompt = None
    }
  in
  let mk_const_ni v : Mf3x_cov.ni_sub =
    { lb = 1; ls = 0; ek = [| 10.0; 100.0 |]; el = [||]; f_vals = [| v |] }
  in
  let t_nc =
    Errorr_native.collapse_to_errorr_tape
      ~xs_ctx:ctx_nc
      ~mat:2631
      ~za:26056
      ~awr:55.4
      ~temp_k:293.6
      ~energy_bounds_ev:[| 100.0; 10.0 |]
      [ { mf = 33
        ; mt = 51
        ; za = 26056
        ; awr = 55.4
        ; subsections =
            [| { mat1 = 0; mt1 = 51; nc = [||]; ni = [| mk_const_ni 0.16 |] }
             ; { mat1 = 0; mt1 = 52; nc = [||]; ni = [| mk_const_ni 0.04 |] }
             ; { mat1 = 0; mt1 = 102; nc = [||]; ni = [| mk_const_ni 0.08 |] }
            |]
        }
      ; { mf = 33
        ; mt = 52
        ; za = 26056
        ; awr = 55.4
        ; subsections =
            [| { mat1 = 0; mt1 = 52; nc = [||]; ni = [| mk_const_ni 0.04 |] } |]
        }
      ; { mf = 33
        ; mt = 102
        ; za = 26056
        ; awr = 55.4
        ; subsections =
            [| { mat1 = 0; mt1 = 102; nc = [||]; ni = [| mk_const_ni 0.09 |] } |]
        }
      ; { mf = 33
        ; mt = 4
        ; za = 26056
        ; awr = 55.4
        ; subsections =
            [| { mat1 = 0
               ; mt1 = 4
               ; nc =
                   [| { e1 = 10.0
                      ; e2 = 100.0
                      ; coeffs = [| 1.0; 1.0 |]
                      ; mts = [| 51; 52 |]
                      }
                   |]
               ; ni = [||]
               }
            |]
        }
      ]
  in
  (* r_51 = 1/4 = 0.25, r_52 = 3/4 = 0.75 Var(4,4) = 0.25^2*0.16 + 0.75^2*0.04 +
     2*0.25*0.75*0.04 = 0.01 + 0.0225 + 0.015 = 0.0475 Cov(4,102) = 0.25*0.08 + 0.75*0.0 =
     0.02 *)
  let b44 = find_blk t_nc 4 4 in
  let b4_102 = find_blk t_nc 4 102 in
  Alcotest.(check (float 1e-10)) "NC weighted Var(4,4)" 0.0475 b44.matrix.(0);
  Alcotest.(check (float 1e-10)) "NC synthesized Cov(4,102)" 0.02 b4_102.matrix.(0);
  (* 5. Real ENDF/B-VIII.0 Pu-241 native MG with covariances: MT=16 below threshold = 0. *)
  let endf_path =
    let p = Test_support.find_fixture "endfb80_pu241_real.endf" in
    if Filename.is_relative p then Filename.concat (Sys.getcwd ()) p else p
  in
  let cfg_mg = Filename.temp_file "atome_pu241_v7_mg_" ".json" in
  let out_mg = Filename.temp_file "atome_pu241_v7_out_" "" in
  Sys.remove out_mg;
  Fun.protect
    ~finally:(fun () ->
      if Sys.file_exists cfg_mg then Sys.remove cfg_mg;
      let rec rm_rf p =
        if Sys.file_exists p
        then
          if Sys.is_directory p
          then (
            Array.iter (fun e -> rm_rf (Filename.concat p e)) (Sys.readdir p);
            Sys.rmdir p)
          else Sys.remove p
      in
      rm_rf out_mg)
    (fun () ->
      let oc = open_out_bin cfg_mg in
      Fun.protect
        ~finally:(fun () -> close_out oc)
        (fun () ->
          output_string
            oc
            (String.concat
               ""
               [ "{\"library_id\":\"ENDFB-VIII.0-PU241-V7-COV\",\"endf_files\":[\""
               ; endf_path
               ; "\"],\"temperature_grid_k\":[293.6,900.0],\"sigma0_grid_b\":[1.0e10,1.0e2]"
               ; ",\"with_covariances\":true,\"reconr_err\":0.005,\"broadr_err\":0.005"
               ; ",\"purr_bins\":16,\"purr_ladders\":16,\"purr_seed\":1337}"
               ]));
      match
        Native_pipeline.build_native_mg_from_json
          ~log:Atome_log.noop
          ~cfg_path:cfg_mg
          ~out_dir:out_mg
      with
      | Error e -> Alcotest.fail (Atome_error.App.to_string e)
      | Ok _sha ->
        (match Reader.read_bundle out_mg with
         | Error e -> Alcotest.fail (Atome_error.Reader.to_string e)
         | Ok b ->
           let cov = b.covariances.(0) in
           let g = cov.n_groups in
           let ord = Array.length cov.reactions * g in
           Array.iter
             (fun v -> Alcotest.(check bool) "v7 rel_cov finite" true (Float.is_finite v))
             cov.rel_cov;
           let rec find_r i =
             if i >= Array.length cov.reactions
             then -1
             else if cov.reactions.(i) = 16
             then i
             else find_r (i + 1)
           in
           let r16 = find_r 0 in
           Alcotest.(check bool) "MT=16 present in Pu-241 cov" true (r16 >= 0);
           (* Pu-241 MT=16 threshold is ~5.27 MeV; group g-1 (thermal) must be 0.0. *)
           let th_idx = (r16 * g) + (g - 1) in
           Alcotest.(check (float 1e-12))
             "Pu-241 MT=16 thermal var == 0"
             0.0
             cov.rel_cov.((th_idx * ord) + th_idx)))
;;

let test_v8_unit_base_and_errorr_npend0 () =
  let mk_tab1_xy xs ys c2 : Endf_tab.tab1 =
    { Endf_tab.c1 = 0.0
    ; c2
    ; l1 = 0
    ; l2 = 0
    ; regions = [| { nbt = Array.length xs; law = Endf_tab.Lin_lin } |]
    ; x = xs
    ; y = ys
    }
  in
  let mk_mf3 mt xs_pts =
    let xs = Array.map fst xs_pts in
    let ys = Array.map snd xs_pts in
    { Mf3_xs.mt
    ; qm_ev = Units.ev 0.0
    ; qi_ev = Units.ev 0.0
    ; lr = 0
    ; table = mk_tab1_xy xs ys 0.0
    }
  in
  let find_blk (t : Errorr.tape) mt mt1 =
    List.find (fun (b : Errorr.cov_block) -> b.mt = mt && b.mt1 = mt1) t.blocks
  in
  let iwt4 = Njoy_pipeline.default_iwt4_params in
  (* (a) MF=5 LF=1 threshold unit-base interpolation: zero low-energy leak. *)
  let t0_mf5 = mk_tab1_xy [| 100.0; 200.0; 300.0 |] [| 0.0; 1.0e-2; 0.0 |] 6.2e6 in
  let t1_mf5 = mk_tab1_xy [| 1.0e4; 5.05e5; 1.0e6 |] [| 0.0; 2.020202e-6; 0.0 |] 7.0e6 in
  let tab2_thr : Endf_tab.tab2 =
    { Endf_tab.c1 = 0.0
    ; c2 = 0.0
    ; l1 = 0
    ; l2 = 0
    ; regions = [| { nbt = 2; law = Endf_tab.Lin_lin } |]
    ; z = [| 6.2e6; 7.0e6 |]
    ; tables = [| t0_mf5; t1_mf5 |]
    }
  in
  let sec_mf5_thr : Mf5_energy.mf5_section =
    { mt = 16
    ; subsections =
        [| { lf = 1
           ; p_e = mk_tab1_xy [| 6.2e6; 2.0e7 |] [| 1.0; 1.0 |] 0.0
           ; law = Mf5_energy.Tabulated_lf1 tab2_thr
           }
        |]
    }
  in
  let bounds_ub = [| 1.0e6; 5.0015e5; 5.05e3; 300.0; 100.0 |] in
  let sp_mid = Mf5_energy.group_spectrum sec_mf5_thr ~e_in_ev:6.6e6 bounds_ub in
  Alcotest.(check (float 1e-12))
    "MF=5 unit-base zero leak into [100, 300 eV]"
    0.0
    sp_mid.(3);
  Alcotest.(check (float 1e-12))
    "MF=5 unit-base zero leak into [300, 5.05 keV]"
    0.0
    sp_mid.(2);
  Alcotest.(check (float 1e-12))
    "MF=5 unit-base sum == 1.0 inside [5.05 keV, 500.15 keV]"
    1.0
    (sp_mid.(0) +. sp_mid.(1));
  (* (b) MF=6 LAW=1 threshold unit-base interpolation: zero low-energy leak. *)
  let mf6_thr : Mf6_correlated.mf6_section =
    { mt = 16
    ; frame_lab = true
    ; products =
        [| { zap = 1.0
           ; awp = 1.0
           ; lip = 0
           ; law = 1
           ; yield = mk_tab1_xy [| 6.2e6; 2.0e7 |] [| 1.0; 1.0 |] 0.0
           ; data =
               Mf6_correlated.Continuum_law1
                 { lang = 1
                 ; lep = 2
                 ; entries =
                     [| { e_in_ev = 6.2e6
                        ; nd = 0
                        ; e_out_ev = [| 100.0; 200.0; 300.0 |]
                        ; b_coeffs = [| [| 0.0 |]; [| 1.0e-2 |]; [| 0.0 |] |]
                        }
                      ; { e_in_ev = 7.0e6
                        ; nd = 0
                        ; e_out_ev = [| 1.0e4; 5.05e5; 1.0e6 |]
                        ; b_coeffs = [| [| 0.0 |]; [| 2.020202e-6 |]; [| 0.0 |] |]
                        }
                     |]
                 }
           }
        |]
    }
  in
  let tm_mid =
    Mf6_correlated.transfer_moments mf6_thr ~e_in_ev:6.6e6 ~bounds_ev:bounds_ub ~max_l:0
  in
  Alcotest.(check (float 1e-12))
    "MF=6 unit-base zero leak into [100, 300 eV]"
    0.0
    tm_mid.(0).(3);
  Alcotest.(check (float 1e-12))
    "MF=6 unit-base zero leak into [300, 5.05 keV]"
    0.0
    tm_mid.(0).(2);
  Alcotest.(check (float 1e-12))
    "MF=6 unit-base sum == 1.0 inside [5.05 keV, 500.15 keV]"
    1.0
    (tm_mid.(0).(0) +. tm_mid.(0).(1));
  (* (c) ERRORR partial-group NC LTY=0 (B-10 MT=4 g=6 analog). *)
  let e_lo_b = 497870.7 in
  let e_hi_b = 820850.0 in
  let e_nc_b = 790713.8 in
  let bounds_b10 = [| e_hi_b; e_lo_b |] in
  let f_phi_b = (e_hi_b -. e_nc_b) /. (e_hi_b -. e_lo_b) in
  let ctx_b10 : Errorr_native.weight_context =
    { iwt4
    ; broadened_t0 = None
    ; mf3 =
        [ mk_mf3 1 [| e_lo_b, 10.0; e_hi_b, 10.0 |]
        ; mk_mf3 2 [| e_lo_b, 8.0; e_hi_b, 8.0 |]
        ; mk_mf3 4 [| e_nc_b, 0.0; e_hi_b, 0.1 |]
        ]
    ; nubars = []
    ; mf5_fission = None
    ; chi_prompt = None
    }
  in
  let mk_ni_b v : Mf3x_cov.ni_sub =
    { lb = 1; ls = 0; ek = [| e_lo_b; e_hi_b |]; el = [||]; f_vals = [| v |] }
  in
  let t_b10 =
    Errorr_native.collapse_to_errorr_tape
      ~xs_ctx:ctx_b10
      ~mat:525
      ~za:5010
      ~awr:9.93
      ~temp_k:293.6
      ~energy_bounds_ev:bounds_b10
      [ { mf = 33
        ; mt = 1
        ; za = 5010
        ; awr = 9.93
        ; subsections = [| { mat1 = 0; mt1 = 1; nc = [||]; ni = [| mk_ni_b 0.04 |] } |]
        }
      ; { mf = 33
        ; mt = 2
        ; za = 5010
        ; awr = 9.93
        ; subsections = [| { mat1 = 0; mt1 = 2; nc = [||]; ni = [| mk_ni_b 0.01 |] } |]
        }
      ; { mf = 33
        ; mt = 4
        ; za = 5010
        ; awr = 9.93
        ; subsections =
            [| { mat1 = 0
               ; mt1 = 4
               ; nc =
                   [| { e1 = e_nc_b
                      ; e2 = e_hi_b
                      ; coeffs = [| 1.0; -1.0 |]
                      ; mts = [| 1; 2 |]
                      }
                   |]
               ; ni = [||]
               }
            |]
        }
      ]
  in
  let b44_b10 = find_blk t_b10 4 4 in
  let s4_g =
    let de = e_hi_b -. e_nc_b in
    let phi_ov = log (e_hi_b /. e_nc_b) in
    let phi_tot = log (e_hi_b /. e_lo_b) in
    let num = 0.1 *. (e_hi_b -. e_nc_b -. (e_nc_b *. log (e_hi_b /. e_nc_b))) /. de in
    let _ = phi_ov in
    num /. phi_tot
  in
  let unmasked_var =
    (10.0 /. s4_g *. (10.0 /. s4_g) *. 0.04) +. (8.0 /. s4_g *. (8.0 /. s4_g) *. 0.01)
  in
  let expected_var = f_phi_b *. f_phi_b *. unmasked_var in
  let rel_err = abs_float (b44_b10.matrix.(0) -. expected_var) /. expected_var in
  Alcotest.(check bool)
    (Printf.sprintf
       "NC partial-group B-10 Var(4,4)=%.3e matches masked %.3e (rel=%.4f)"
       b44_b10.matrix.(0)
       expected_var
       rel_err)
    true
    (rel_err < 0.02);
  (* (d) ERRORR resonant MT=102 uses flat-in-group GENDF weights (not broadened_t0
     spikes). *)
  let bounds_na = [| 2.0e7; 5.0e6; 200.0; 100.0 |] in
  let cap_pw : Reconr.pointwise_xs =
    { energies_ev = [| 100.0; 149.9; 150.0; 175.0; 200.0 |]
    ; sigma_b = [| 1.0; 1.0; 1000.0; 1000.0; 1000.0 |]
    }
  in
  let flat_pw : Reconr.pointwise_xs =
    { energies_ev = [| 100.0; 200.0 |]; sigma_b = [| 1.0; 1.0 |] }
  in
  let broadened_na : Reconr.reconstructed_nuclide =
    { total = { grid = flat_pw; n_intervals_split = 0; max_rel_error = 0.0 }
    ; elastic = flat_pw
    ; fission = { energies_ev = [| 100.0; 200.0 |]; sigma_b = [| 0.0; 0.0 |] }
    ; capture = cap_pw
    ; other = { energies_ev = [| 100.0; 200.0 |]; sigma_b = [| 0.0; 0.0 |] }
    }
  in
  let ctx_na : Errorr_native.weight_context =
    { iwt4
    ; broadened_t0 = Some broadened_na
    ; mf3 = [ mk_mf3 16 [| 1.0e7, 0.0; 2.0e7, 2.0 |] ]
    ; nubars = []
    ; mf5_fission = None
    ; chi_prompt = None
    }
  in
  let t_na =
    Errorr_native.collapse_to_errorr_tape
      ~xs_ctx:ctx_na
      ~mat:1125
      ~za:11023
      ~awr:22.79
      ~temp_k:293.6
      ~energy_bounds_ev:bounds_na
      [ { mf = 33
        ; mt = 102
        ; za = 11023
        ; awr = 22.79
        ; subsections =
            [| { mat1 = 0
               ; mt1 = 102
               ; nc = [||]
               ; ni =
                   [| { lb = 1
                      ; ls = 0
                      ; ek = [| 100.0; 150.0; 200.0 |]
                      ; el = [||]
                      ; f_vals = [| 0.01; 1.0 |]
                      }
                   |]
               }
            |]
        }
      ; { mf = 33
        ; mt = 16
        ; za = 11023
        ; awr = 22.79
        ; subsections =
            [| { mat1 = 0
               ; mt1 = 16
               ; nc = [||]
               ; ni =
                   [| { lb = 1
                      ; ls = 0
                      ; ek = [| 100.0; 2.0e7 |]
                      ; el = [||]
                      ; f_vals = [| 0.25 |]
                      }
                   |]
               }
            |]
        }
      ]
  in
  let w0 = 0.5 in
  let w1 = 0.5 in
  let exp_na_var = (w0 *. w0 *. 0.01) +. (w1 *. w1 *. 1.0) in
  let b102 = find_blk t_na 102 102 in
  let b16 = find_blk t_na 16 16 in
  Alcotest.(check (float 1e-6))
    "MT=102 flat-in-group Var(102,102) ignores broadened_t0 spike"
    exp_na_var
    b102.matrix.(8);
  Alcotest.(check (float 1e-12))
    "MT=16 below-threshold group Var(16,16) == 0"
    0.0
    b16.matrix.(8)
;;

(* - suite section - *)

let suite =
  [ Alcotest.test_case
      "groupr_iwt4_and_elastic_transfer"
      `Quick
      test_groupr_iwt4_and_elastic_transfer
  ; Alcotest.test_case
      "groupr_slowing_down_collapse"
      `Quick
      test_groupr_slowing_down_collapse
  ; Alcotest.test_case
      "errorr_native_collapse_and_psd"
      `Quick
      test_errorr_native_collapse_and_psd
  ; Alcotest.test_case "mf35_lb5_lb6_and_nc_lty0" `Quick test_mf35_lb5_lb6_and_nc_lty0
  ; Alcotest.test_case "native_ce_and_mg_pipelines" `Quick test_native_ce_and_mg_pipelines
  ; Alcotest.test_case
      "real_endf_pu241_mg_and_ce_integration"
      `Quick
      test_real_endf_pu241_integration
  ; Alcotest.test_case
      "groupr_parity_physics_fixes"
      `Quick
      test_groupr_parity_physics_fixes
  ; Alcotest.test_case
      "groupr_upscatter_p1_mf6_chi_fixes"
      `Quick
      test_groupr_upscatter_p1_mf6_chi_fixes
  ; Alcotest.test_case
      "groupr_v4_parity_physics_fixes"
      `Quick
      test_groupr_v4_parity_physics_fixes
  ; Alcotest.test_case
      "groupr_v5_parity_physics_fixes"
      `Quick
      test_groupr_v5_parity_physics_fixes
  ; Alcotest.test_case
      "groupr_v6_parity_physics_fixes"
      `Quick
      test_groupr_v6_parity_physics_fixes
  ; Alcotest.test_case "errorr_v7_physics_parity" `Quick test_errorr_v7_physics_parity
  ; Alcotest.test_case
      "v8_unit_base_and_errorr_npend0"
      `Quick
      test_v8_unit_base_and_errorr_npend0
  ]
;;
