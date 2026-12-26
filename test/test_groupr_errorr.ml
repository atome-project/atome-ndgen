(* SPDX-License-Identifier: MIT *)

(** Native [GROUPR], [ERRORR_native], and end-to-end CE/MG pipeline tests. *)

open Atome_units
open Atome_endf
open Atome_bundle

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
  ]
;;
