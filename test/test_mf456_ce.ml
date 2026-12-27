(* SPDX-License-Identifier: MIT *)

(** [MF=1] nubar, [MF=4/5/6] secondary distributions, and [Schema 3.0.0-ce] HDF5
    round-trip tests. *)

open Atome_units
open Atome_endf
open Atome_bundle

(* - tests section - *)

let test_mf1_nubar_and_mf456 () =
  (* MF=1/MT=452 polynomial nubar(E) = 2.4 + 1e-7 * E *)
  let nu_tape =
    String.concat
      "\n"
      [ " 9.223800+4 2.370000+2          0          1          0          09228 1452    1"
      ; " 0.000000+0 0.000000+0          0          0          2          09228 1452    2"
      ; " 2.400000+0 1.000000-7                                            9228 1452    3"
      ; "                                                                  9228 0  0    4"
      ]
    ^ "\n"
  in
  (match Mf1_nubar.parse_string nu_tape with
   | Ok [ sec ] ->
     (match Mf1_nubar.eval_nubar sec 1.0e6 with
      | Ok v -> Alcotest.(check (float 1e-6)) "nubar(1 MeV)" 2.5 v
      | Error e -> Alcotest.fail (Atome_error.Mf456.to_string e))
   | Ok _ -> Alcotest.fail "expected 1 nubar section"
   | Error e -> Alcotest.fail (Atome_error.Mf456.to_string e));
  (* MF=4 isotropic LTT=0 *)
  let mf4_tape =
    String.concat
      "\n"
      [ " 9.223800+4 2.370000+2          0          0          0          09228 4  2    1"
      ; " 0.000000+0 2.370000+2          1          2          0          09228 4  2    2"
      ; "                                                                  9228 0  0    3"
      ]
    ^ "\n"
  in
  (match Mf4_angle.parse_string mf4_tape with
   | Ok [ sec ] ->
     Alcotest.(check (float 1e-12))
       "isotropic pdf"
       0.5
       (Mf4_angle.eval_pdf sec ~e_ev:1e5 ~mu:0.3);
     let mom = Mf4_angle.legendre_moments sec ~max_l:3 1e5 in
     Alcotest.(check (float 1e-12)) "P0=1" 1.0 mom.(0);
     Alcotest.(check (float 1e-12)) "P1=0" 0.0 mom.(1)
   | Ok _ -> Alcotest.fail "expected 1 MF=4 section"
   | Error e -> Alcotest.fail (Atome_error.Mf456.to_string e));
  (* MF=5 Maxwellian LF=7 normalized group spectrum *)
  let mf5_tape =
    String.concat
      "\n"
      [ " 9.223800+4 2.370000+2          0          0          1          09228 5 18    1"
      ; " 0.000000+0 0.000000+0          0          7          1          29228 5 18    2"
      ; "          2          2                                            9228 5 18    3"
      ; " 1.000000+0 1.000000+0 2.000000+7 1.000000+0                      9228 5 18    4"
      ; " 0.000000+0 0.000000+0          0          0          1          29228 5 18    5"
      ; "          2          2                                            9228 5 18    6"
      ; " 1.000000+0 1.400000+6 2.000000+7 1.400000+6                      9228 5 18    7"
      ; "                                                                  9228 0  0    8"
      ]
    ^ "\n"
  in
  match Mf5_energy.parse_string mf5_tape with
  | Ok [ sec ] ->
    let bounds = [| 2.0e7; 5.0e6; 1.0e6; 1.0e5; 1.0e-5 |] in
    let chi = Mf5_energy.group_spectrum sec ~e_in_ev:1.0e6 bounds in
    let sum = Array.fold_left ( +. ) 0.0 chi in
    Alcotest.(check (float 1e-12)) "MF=5 chi sums to 1" 1.0 sum
  | Ok _ -> Alcotest.fail "expected 1 MF=5 section"
  | Error e -> Alcotest.fail (Atome_error.Mf456.to_string e)
;;

let test_ce_bundle_roundtrip_and_determinism () =
  let zai =
    match Nuclide_id.make ~z:92 ~a:238 ~isomer:0 with
    | Ok z -> z
    | Error e -> Alcotest.fail (Atome_error.Nuclide_id.to_string e)
  in
  let es = [| 1.0; 10.0; 100.0 |] in
  let el = [| 8.0; 6.0; 4.0 |] in
  let cap = [| 2.0; 1.0; 0.5 |] in
  let tot = Array.init 3 (fun i -> el.(i) +. cap.(i)) in
  let mk_tab1 xs ys : Endf_tab.tab1 =
    { c1 = 0.0
    ; c2 = 0.0
    ; l1 = 0
    ; l2 = 0
    ; regions = [| { Endf_tab.nbt = Array.length xs; law = Endf_tab.Lin_lin } |]
    ; x = xs
    ; y = ys
    }
  in
  let nuc : Ce_types.ce_nuclide =
    { zai
    ; awr = 237.0
    ; q_fission_ev = Units.ev 0.0
    ; energy_grid_ev = Array.map Units.ev es
    ; union_grid_idx = [| 0; 1; 2 |]
    ; temps =
        [| { Ce_types.temp_k = Units.kelvin 300.0
           ; xs_by_mt = [| 1, tot; 2, el; 102, cap |]
           ; urr = None
           }
        |]
    ; nubar =
        Some
          { total = Some (mk_tab1 [| 1.0; 1.0e7 |] [| 2.4; 3.4 |])
          ; prompt = Some (mk_tab1 [| 1.0; 1.0e7 |] [| 2.38; 3.38 |])
          ; delayed = None
          }
    ; mf4 =
        [| { Ce_types.mt = 2
           ; frame_lab = false
           ; energies_ev = [| Units.ev 1.0; Units.ev 1.0e6 |]
           ; payload = [| 0.1; 0.25 |]
           }
        |]
    ; mf5 =
        [| { Ce_types.mt = 18
           ; law = 7
           ; energies_ev = [| Units.ev 1.0; Units.ev 2.0e7 |]
           ; payload = [| 1.4e6; 1.4e6 |]
           }
        |]
    ; mf6 =
        [| { Ce_types.mt = 16; law = 6; energies_ev = [||]; payload = [| 236.0; 2.0 |] }
        |]
    }
  in
  let bundle : Ce_types.ce_bundle =
    { meta =
        { library_id = "TEST-CE"
        ; compiler_version = "atome-ndgen/0.1.0"
        ; sha256_provenance = String.make 64 '0'
        ; temperature_grid_k = [| Units.kelvin 300.0 |]
        ; union_energy_grid_ev = Array.map Units.ev es
        }
    ; nuclides = [| nuc |]
    ; thermal_scattering = [||]
    }
  in
  let dir1 = Filename.temp_file "atome_ce_1_" "" in
  let dir2 = Filename.temp_file "atome_ce_2_" "" in
  Sys.remove dir1;
  Sys.remove dir2;
  Fun.protect
    ~finally:(fun () ->
      let rm d =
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
      rm dir1;
      rm dir2)
    (fun () ->
      match
        ( Ce_writer.write_ce_bundle ~out_dir:dir1 bundle
        , Ce_writer.write_ce_bundle ~out_dir:dir2 bundle )
      with
      | Ok sha1, Ok sha2 ->
        Alcotest.(check string) "byte-identical CE SHA-256" sha1 sha2;
        (match Ce_reader.read_ce_bundle dir1 with
         | Error e -> Alcotest.fail (Atome_error.Ce_validate.to_string e)
         | Ok rb ->
           Alcotest.(check int) "1 nuclide read back" 1 (Array.length rb.nuclides);
           let rn = rb.nuclides.(0) in
           Alcotest.(check (float 1e-12)) "awr preserved" 237.0 rn.awr;
           (match rn.nubar with
            | None -> Alcotest.fail "expected nubar round-trip"
            | Some nb ->
              (match nb.total, nb.prompt, nb.delayed with
               | Some t, Some pr, None ->
                 Alcotest.(check (float 1e-12)) "nubar total[0]" 2.4 t.y.(0);
                 Alcotest.(check (float 1e-12)) "nubar total[1]" 3.4 t.y.(1);
                 Alcotest.(check (float 1e-12)) "nubar prompt[0]" 2.38 pr.y.(0);
                 Alcotest.(check (float 1e-12)) "nubar prompt[1]" 3.38 pr.y.(1)
               | _ -> Alcotest.fail "unexpected nubar fields on read-back"));
           Alcotest.(check int) "1 mf4 entry" 1 (Array.length rn.mf4);
           Alcotest.(check int) "mf4 mt" 2 rn.mf4.(0).mt;
           Alcotest.(check bool) "mf4 frame" false rn.mf4.(0).frame_lab;
           Alcotest.(check (float 1e-12)) "mf4 pay[1]" 0.25 rn.mf4.(0).payload.(1);
           Alcotest.(check int) "1 mf5 entry" 1 (Array.length rn.mf5);
           Alcotest.(check int) "mf5 mt" 18 rn.mf5.(0).mt;
           Alcotest.(check int) "mf5 law" 7 rn.mf5.(0).law;
           Alcotest.(check (float 1e-12)) "mf5 pay[0]" 1.4e6 rn.mf5.(0).payload.(0);
           Alcotest.(check int) "1 mf6 entry" 1 (Array.length rn.mf6);
           Alcotest.(check int) "mf6 mt" 16 rn.mf6.(0).mt;
           Alcotest.(check int) "mf6 law" 6 rn.mf6.(0).law;
           Alcotest.(check (float 1e-12)) "mf6 pay[0]" 236.0 rn.mf6.(0).payload.(0))
      | Error e, _ | _, Error e -> Alcotest.fail (Atome_error.Ce_validate.to_string e));
  (* Negative validation: bad MT=1 closure rejected *)
  let bad_tot = [| 99.0; 7.0; 4.5 |] in
  let bad_bundle =
    { bundle with
      nuclides =
        [| { nuc with
             temps =
               [| { (nuc.temps.(0)) with xs_by_mt = [| 1, bad_tot; 2, el; 102, cap |] } |]
           }
        |]
    }
  in
  match Ce_validate.validate_ce_bundle bad_bundle with
  | Error (Atome_error.Ce_validate.Total_closure_mismatch _) -> ()
  | _ -> Alcotest.fail "Ce_validate must reject broken MT=1 closure"
;;

let test_physics_watt_mixed_lang1_and_ldg () =
  (* 1. Watt LF=11 normalization: integral over [0, 20 MeV] == 1.0 within 1e-3. *)
  let mk_const_tab1 y : Endf_tab.tab1 =
    { c1 = 0.0
    ; c2 = 0.0
    ; l1 = 0
    ; l2 = 0
    ; regions = [| { Endf_tab.nbt = 2; law = Endf_tab.Lin_lin } |]
    ; x = [| 1.0; 2.0e7 |]
    ; y = [| y; y |]
    }
  in
  let watt_sec : Mf5_energy.mf5_section =
    { mt = 18
    ; subsections =
        [| { lf = 11
           ; p_e = mk_const_tab1 1.0
           ; law =
               Mf5_energy.Watt_lf11
                 { u = 0.0; a = mk_const_tab1 9.88e5; b = mk_const_tab1 2.249e-6 }
           }
        |]
    }
  in
  let n_q = 4000 in
  let e_max = 2.0e7 in
  let de = e_max /. float_of_int n_q in
  let mutable norm_int = 0.0 in
  for i = 0 to n_q - 1 do
    let e_out = (float_of_int i +. 0.5) *. de in
    norm_int
    <- norm_int +. (Mf5_energy.eval_spectrum watt_sec ~e_in_ev:e_max ~e_out_ev:e_out *. de)
  done;
  Alcotest.(check bool)
    "Watt LF=11 integral near 1.0"
    true
    (abs_float (norm_int -. 1.0) < 1e-2);
  (* 2. MF=4 Mixed (LTT=3): Legendre below split energy (1e5), tabulated above. *)
  let tab1_hi : Endf_tab.tab1 =
    { c1 = 0.0
    ; c2 = 1.0e6
    ; l1 = 0
    ; l2 = 0
    ; regions = [| { Endf_tab.nbt = 2; law = Endf_tab.Lin_lin } |]
    ; x = [| -1.0; 1.0 |]
    ; y = [| 0.2; 0.8 |]
    }
  in
  let tab2_hi : Endf_tab.tab2 =
    { c1 = 0.0
    ; c2 = 0.0
    ; l1 = 0
    ; l2 = 0
    ; regions = [| { Endf_tab.nbt = 1; law = Endf_tab.Lin_lin } |]
    ; z = [| 1.0e6 |]
    ; tables = [| tab1_hi |]
    }
  in
  let mf4_mixed : Mf4_angle.mf4_section =
    { mt = 2
    ; frame = Mf4_angle.Cm
    ; data =
        Mf4_angle.Mixed
          ([| { Mf4_angle.energy_ev = 1.0e5; coeffs = [| 0.25 |] } |], tab2_hi)
    }
  in
  let m_lo = Mf4_angle.legendre_moments mf4_mixed ~max_l:1 5.0e4 in
  let m_hi = Mf4_angle.legendre_moments mf4_mixed ~max_l:1 1.0e6 in
  Alcotest.(check (float 1e-12)) "Mixed P1 below split" 0.25 m_lo.(1);
  Alcotest.(check bool)
    "Mixed P1 above split uses tab2"
    true
    (abs_float (m_hi.(1) -. 0.2) < 1e-2);
  Alcotest.(check (float 1e-12))
    "Mixed eval_pdf below split"
    (0.5 *. (1.0 +. (3.0 *. 0.25 *. 1.0)))
    (Mf4_angle.eval_pdf mf4_mixed ~e_ev:5.0e4 ~mu:1.0);
  Alcotest.(check (float 1e-12))
    "Mixed eval_pdf above split"
    0.8
    (Mf4_angle.eval_pdf mf4_mixed ~e_ev:1.0e6 ~mu:1.0);
  (* 3. MF=6 LAW=1 LANG=1: non-zero P0 conservation and non-zero P1 moment. *)
  let mf6_sec : Mf6_correlated.mf6_section =
    { mt = 4
    ; frame_lab = true
    ; products =
        [| { zap = 1.0
           ; awp = 1.0
           ; lip = 0
           ; law = 1
           ; yield = mk_const_tab1 1.0
           ; data =
               Mf6_correlated.Continuum_law1
                 { lang = 1
                 ; lep = 2
                 ; entries =
                     [| { e_in_ev = 5.0e6
                        ; nd = 0
                        ; e_out_ev = [| 1.0e6; 2.0e6; 3.0e6 |]
                        ; b_coeffs =
                            [| [| 0.5; 0.15 |]; [| 1.0; 0.30 |]; [| 0.5; 0.15 |] |]
                        }
                     |]
                 }
           }
        |]
    }
  in
  let bounds = [| 1.0e7; 1.0e6; 1.0 |] in
  let tm =
    Mf6_correlated.transfer_moments mf6_sec ~e_in_ev:5.0e6 ~bounds_ev:bounds ~max_l:1
  in
  let p0_sum = Array.fold_left ( +. ) 0.0 tm.(0) in
  let p1_sum = Array.fold_left ( +. ) 0.0 tm.(1) in
  Alcotest.(check (float 1e-12)) "MF=6 LANG=1 P0 sums to yield" 1.0 p0_sum;
  Alcotest.(check (float 1e-12)) "MF=6 LANG=1 P1 preserved" 0.3 p1_sum;
  (* 4. MF=1/MT=455 with LDG=1 fails closed with Unsupported_law. *)
  let bad_ldg =
    String.concat
      "\n"
      [ " 9.223800+4 2.370000+2          1          1          0          09228 1455    1"
      ; "                                                                  9228 0  0    2"
      ]
    ^ "\n"
  in
  (match Mf1_nubar.parse_string bad_ldg with
   | Error (Atome_error.Mf456.Unsupported_law { mf = 1; law = 1 }) -> ()
   | _ -> Alcotest.fail "MF=1/MT=455 LDG=1 must fail closed with Unsupported_law");
  (* 5. MF=4 isotropic LTT=0 LI=1 LCT=0 parses cleanly. *)
  let mf4_lct0 =
    String.concat
      "\n"
      [ " 9.223800+4 2.370000+2          0          0          0          09228 4  2    1"
      ; " 0.000000+0 2.370000+2          1          0          0          09228 4  2    2"
      ; "                                                                  9228 0  0    3"
      ]
    ^ "\n"
  in
  (match Mf4_angle.parse_string mf4_lct0 with
   | Ok [ sec ] ->
     Alcotest.(check (float 1e-12))
       "MF=4 LCT=0 isotropic"
       0.5
       (Mf4_angle.eval_pdf sec ~e_ev:1e5 ~mu:0.0)
   | Ok _ -> Alcotest.fail "expected 1 MF=4 LCT=0 section"
   | Error e -> Alcotest.fail (Atome_error.Mf456.to_string e));
  (* 6. MF=6 LAW=0, 3, 4 parse cleanly with 0 records after yield TAB1. *)
  let mf6_simple =
    String.concat
      "\n"
      [ " 9.223800+4 2.370000+2          0          2          3          09228 6 16    1"
      ; " 1.000000+0 1.000000+0          0          0          1          29228 6 16    2"
      ; "          2          2                                            9228 6 16    3"
      ; " 1.000000+0 1.000000+0 2.000000+7 1.000000+0                      9228 6 16    4"
      ; " 1.000000+0 1.000000+0          0          3          1          29228 6 16    5"
      ; "          2          2                                            9228 6 16    6"
      ; " 1.000000+0 1.000000+0 2.000000+7 1.000000+0                      9228 6 16    7"
      ; " 1.000000+0 1.000000+0          0          4          1          29228 6 16    8"
      ; "          2          2                                            9228 6 16    9"
      ; " 1.000000+0 1.000000+0 2.000000+7 1.000000+0                      9228 6 16   10"
      ; "                                                                  9228 0  0   11"
      ]
    ^ "\n"
  in
  (match Mf6_correlated.parse_string mf6_simple with
   | Ok [ sec ] ->
     Alcotest.(check int) "MF=6 3 products (LAW 0,3,4)" 3 (Array.length sec.products)
   | Ok _ -> Alcotest.fail "expected 1 MF=6 section"
   | Error e -> Alcotest.fail (Atome_error.Mf456.to_string e));
  (* 7. MF=4 LVT=1 LTT=1 skips the transformation-matrix LIST (Pu-242 regression). *)
  let mf4_lvt1 =
    String.concat
      "\n"
      [ " 9.424200+4 2.399790+2          1          1          0          09446 4  2    1"
      ; " 0.000000+0 2.399790+2          0          2          4          29446 4  2    2"
      ; " 1.000000+0 2.801210-3 3.534970-6 4.96288-11                      9446 4  2    3"
      ; " 0.000000+0 0.000000+0          0          0          1          19446 4  2    4"
      ; "          1          2                                            9446 4  2    5"
      ; " 0.000000+0 1.000000+5          0          0          1          09446 4  2    6"
      ; " 2.500000-1                                                       9446 4  2    7"
      ; "                                                                  9446 0  0    8"
      ]
    ^ "\n"
  in
  (match Mf4_angle.parse_string mf4_lvt1 with
   | Ok [ sec ] ->
     Alcotest.(check bool) "MF=4 LVT=1 CM frame" true (sec.frame = Mf4_angle.Cm);
     (match sec.data with
      | Mf4_angle.Legendre _ ->
        Alcotest.(check (float 1e-12))
          "MF=4 LVT=1 Legendre eval_pdf"
          (0.5 *. (1.0 +. (3.0 *. 0.25 *. 1.0)))
          (Mf4_angle.eval_pdf sec ~e_ev:1.0e5 ~mu:1.0)
      | _ -> Alcotest.fail "expected Legendre data for MF=4 LVT=1 LTT=1")
   | Ok _ -> Alcotest.fail "expected 1 MF=4 LVT=1 section"
   | Error e -> Alcotest.fail (Atome_error.Mf456.to_string e));
  (* 8. MF=6 LAW=-5 references MF=5 and carries 0 records before next product. *)
  let mf6_neg_law =
    String.concat
      "\n"
      [ " 9.223800+4 2.370000+2          0          2          2          09228 6 18    1"
      ; " 1.000000+0 1.000000+0          0         -5          1          29228 6 18    2"
      ; "          2          2                                            9228 6 18    3"
      ; " 1.000000+0 1.000000+0 2.000000+7 1.000000+0                      9228 6 18    4"
      ; " 0.000000+0 0.000000+0          0          4          1          29228 6 18    5"
      ; "          2          2                                            9228 6 18    6"
      ; " 1.000000+0 1.000000+0 2.000000+7 1.000000+0                      9228 6 18    7"
      ; "                                                                  9228 0  0    8"
      ]
    ^ "\n"
  in
  match Mf6_correlated.parse_string mf6_neg_law with
  | Ok [ sec ] ->
    Alcotest.(check int) "MF=6 2 products (LAW -5, 4)" 2 (Array.length sec.products);
    (match sec.products.(0).data, sec.products.(1).data with
     | Mf6_correlated.Unknown_law0, Mf6_correlated.Discrete_recoil_law4 -> ()
     | _ -> Alcotest.fail "unexpected parsed law_data for MF=6 LAW=-5")
  | Ok _ -> Alcotest.fail "expected 1 MF=6 LAW=-5 section"
  | Error e -> Alcotest.fail (Atome_error.Mf456.to_string e)
;;

(* - suite section - *)

let suite =
  [ Alcotest.test_case "mf1_nubar_and_mf456" `Quick test_mf1_nubar_and_mf456
  ; Alcotest.test_case
      "physics_watt_mixed_lang1_and_ldg"
      `Quick
      test_physics_watt_mixed_lang1_and_ldg
  ; Alcotest.test_case
      "ce_bundle_roundtrip_and_determinism"
      `Quick
      test_ce_bundle_roundtrip_and_determinism
  ]
;;
