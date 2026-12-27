(* SPDX-License-Identifier: MIT *)

(** [MF=7], [THERMR], [HEATR], and [GAMINR] test suite. *)

open Atome_endf
open Atome_units

(* - endf card helpers section - *)

let fmt_endf_float (x : float) : string =
  if x = 0.0
  then " 0.000000+0"
  else (
    let s = Printf.sprintf "%11.6e" x in
    (* Replace "e+00" / "e-05" with compact ENDF-6 "+0" / "-5" (no 'e') *)
    match String.index_opt s 'e' with
    | None -> Printf.sprintf "%11s" s
    | Some idx ->
      let mant = String.sub s 0 idx in
      let exp_str = String.sub s (idx + 1) (String.length s - idx - 1) in
      let exp_val = int_of_string exp_str in
      let sign = if exp_val >= 0 then "+" else "-" in
      let abs_e = abs exp_val in
      let e_compact = Printf.sprintf "%s%d" sign abs_e in
      let mant_len = 11 - String.length e_compact in
      let mant_trimmed =
        if String.length mant > mant_len then String.sub mant 0 mant_len else mant
      in
      Printf.sprintf "%*s%s" mant_len mant_trimmed e_compact)
;;

let endf_card
  ~(mat : int)
  ~(mf : int)
  ~(mt : int)
  ~(ns : int)
  (f1 : string)
  (f2 : string)
  (f3 : string)
  (f4 : string)
  (f5 : string)
  (f6 : string)
  : string
  =
  Printf.sprintf "%11s%11s%11s%11s%11s%11s%4d%2d%3d%5d" f1 f2 f3 f4 f5 f6 mat mf mt ns
;;

let cont_card ~mat ~mf ~mt ~ns c1 c2 l1 l2 n1 n2 =
  endf_card
    ~mat
    ~mf
    ~mt
    ~ns
    (fmt_endf_float c1)
    (fmt_endf_float c2)
    (Printf.sprintf "%11d" l1)
    (Printf.sprintf "%11d" l2)
    (Printf.sprintf "%11d" n1)
    (Printf.sprintf "%11d" n2)
;;

let int_pair_card ~mat ~mf ~mt ~ns a b =
  endf_card
    ~mat
    ~mf
    ~mt
    ~ns
    (Printf.sprintf "%11d" a)
    (Printf.sprintf "%11d" b)
    "           "
    "           "
    "           "
    "           "
;;

let float_data_cards ~mat ~mf ~mt ~ns_start (vals : float array) : string list =
  let n = Array.length vals in
  let rec loop i ns acc =
    if i >= n
    then List.rev acc
    else (
      let get k = if i + k < n then fmt_endf_float vals.(i + k) else "           " in
      let c =
        endf_card ~mat ~mf ~mt ~ns (get 0) (get 1) (get 2) (get 3) (get 4) (get 5)
      in
      loop (i + 6) (ns + 1) (c :: acc))
  in
  loop 0 ns_start []
;;

let tab1_cards ~mat ~mf ~mt ~ns_start c1 c2 l1 l2 xs ys : string list =
  let np = Array.length xs in
  let pairs = Array.make (2 * np) 0.0 in
  for i = 0 to np - 1 do
    pairs.(2 * i) <- xs.(i);
    pairs.((2 * i) + 1) <- ys.(i)
  done;
  let head = cont_card ~mat ~mf ~mt ~ns:ns_start c1 c2 l1 l2 1 np in
  let reg = int_pair_card ~mat ~mf ~mt ~ns:(ns_start + 1) np 2 in
  head :: reg :: float_data_cards ~mat ~mf ~mt ~ns_start:(ns_start + 2) pairs
;;

let list_cards ~mat ~mf ~mt ~ns_start c1 c2 l1 l2 vals : string list =
  let npl = Array.length vals in
  let head = cont_card ~mat ~mf ~mt ~ns:ns_start c1 c2 l1 l2 npl 0 in
  head :: float_data_cards ~mat ~mf ~mt ~ns_start:(ns_start + 1) vals
;;

let send_card ~mat ~mf ~ns =
  endf_card
    ~mat
    ~mf
    ~mt:0
    ~ns
    "           "
    "           "
    "           "
    "           "
    "           "
    "           "
;;

let build_tape (lines : string list) : string = String.concat "\n" lines ^ "\n"

(* - mf7 thermal tests section - *)

let test_mf7_mt2_and_mt4_parsing () =
  (* Synthetic MF=7/MT=2 (LTHR=1 coherent elastic with 2 temperatures) + MF=7/MT=4
     (symmetric S(alpha, beta, T) with 2 beta tables and 2 temperatures). *)
  let mat = 31 in
  let edges = [| 0.002; 0.005; 0.010 |] in
  let sf_293 = [| 0.02; 0.05; 0.09 |] in
  let sf_600 = [| 0.018; 0.044; 0.075 |] in
  let mt2_head = cont_card ~mat ~mf:7 ~mt:2 ~ns:1 6000.0 11.8969 1 0 0 0 in
  let mt2_tab1 = tab1_cards ~mat ~mf:7 ~mt:2 ~ns_start:2 293.6 0.0 1 0 edges sf_293 in
  let mt2_t2 = list_cards ~mat ~mf:7 ~mt:2 ~ns_start:10 600.0 0.0 0 0 sf_600 in
  let mt2_end = send_card ~mat ~mf:7 ~ns:20 in
  let b_params = [| 4.74; 0.0; 11.8969; 4.0; 0.0; 1.0 |] in
  let alphas = [| 0.1; 1.0; 5.0 |] in
  let s_b0_293 = [| 0.50; 0.25; 0.08 |] in
  let s_b0_600 = [| 0.45; 0.28; 0.10 |] in
  let s_b1_293 = [| 0.20; 0.18; 0.06 |] in
  let s_b1_600 = [| 0.22; 0.20; 0.08 |] in
  let mt4_head = cont_card ~mat ~mf:7 ~mt:4 ~ns:21 6000.0 11.8969 0 0 0 0 in
  let mt4_b = list_cards ~mat ~mf:7 ~mt:4 ~ns_start:22 0.0 0.0 0 0 b_params in
  let mt4_t2_head = cont_card ~mat ~mf:7 ~mt:4 ~ns:30 0.0 0.0 0 0 1 2 in
  let mt4_t2_reg = int_pair_card ~mat ~mf:7 ~mt:4 ~ns:31 2 2 in
  let mt4_b0 = tab1_cards ~mat ~mf:7 ~mt:4 ~ns_start:32 293.6 0.0 1 0 alphas s_b0_293 in
  let mt4_b0_t2 = list_cards ~mat ~mf:7 ~mt:4 ~ns_start:40 600.0 0.0 0 0 s_b0_600 in
  let mt4_b1 = tab1_cards ~mat ~mf:7 ~mt:4 ~ns_start:45 293.6 1.0 1 0 alphas s_b1_293 in
  let mt4_b1_t2 = list_cards ~mat ~mf:7 ~mt:4 ~ns_start:55 600.0 1.0 0 0 s_b1_600 in
  let mt4_end = send_card ~mat ~mf:7 ~ns:60 in
  let tape =
    build_tape
      ((mt2_head :: mt2_tab1)
       @ mt2_t2
       @ [ mt2_end; mt4_head ]
       @ mt4_b
       @ [ mt4_t2_head; mt4_t2_reg ]
       @ mt4_b0
       @ mt4_b0_t2
       @ mt4_b1
       @ mt4_b1_t2
       @ [ mt4_end ])
  in
  match Mf7_thermal.parse_string tape with
  | Error e -> Alcotest.fail (Atome_error.Mf456.to_string e)
  | Ok (None, _) -> Alcotest.fail "expected MF=7/MT=2 section"
  | Ok (_, None) -> Alcotest.fail "expected MF=7/MT=4 section"
  | Ok (Some mt2, Some mt4) ->
    Alcotest.(check int) "MT=2 LTHR=1 coherent" 1 mt2.lthr;
    (* Below first Bragg edge (0.002 eV), coherent elastic XS is 0 *)
    Alcotest.(check (float 1e-12))
      "coherent elastic below first Bragg edge"
      0.0
      (Mf7_thermal.eval_mt2_xs mt2 ~temp_k:293.6 ~e_ev:0.001);
    (* Above second Bragg edge (0.005 eV): S / E = 0.05 / 0.006 *)
    Alcotest.(check (float 1e-6))
      "coherent elastic above 2nd Bragg edge"
      (0.05 /. 0.006)
      (Mf7_thermal.eval_mt2_xs mt2 ~temp_k:293.6 ~e_ev:0.006);
    (* Above last Bragg edge (0.010 eV): S / E = 0.09 / 0.020 *)
    Alcotest.(check (float 1e-6))
      "coherent elastic above last Bragg edge"
      (0.09 /. 0.020)
      (Mf7_thermal.eval_mt2_xs mt2 ~temp_k:293.6 ~e_ev:0.020);
    (* MT=4 parsed correctly *)
    Alcotest.(check int) "MT=4 2 beta tables" 2 (Array.length mt4.beta_tables);
    Alcotest.(check (float 1e-6)) "MT=4 e_max_ev" 4.0 mt4.e_max_ev;
    (* Detailed balance check < 1e-10 on parsed MT=4 *)
    let s_pos = Mf7_thermal.eval_s_alpha_beta mt4 ~temp_k:293.6 ~alpha:1.0 ~beta:0.75 in
    let s_neg =
      Mf7_thermal.eval_s_alpha_beta mt4 ~temp_k:293.6 ~alpha:1.0 ~beta:(-0.75)
    in
    let rel = abs_float (s_neg -. (exp (-0.75) *. s_pos)) /. (exp (-0.75) *. s_pos) in
    Alcotest.(check bool) "parsed MT=4 detailed balance < 1e-10" true (rel < 1e-10);
    (* Outside table falls back to free-gas S_fg and still obeys detailed balance *)
    let s_fg_p = Mf7_thermal.eval_s_alpha_beta mt4 ~temp_k:293.6 ~alpha:10.0 ~beta:3.5 in
    let s_fg_m =
      Mf7_thermal.eval_s_alpha_beta mt4 ~temp_k:293.6 ~alpha:10.0 ~beta:(-3.5)
    in
    let rel_fg = abs_float (s_fg_m -. (exp (-3.5) *. s_fg_p)) /. (exp (-3.5) *. s_fg_p) in
    Alcotest.(check bool)
      "free-gas fallback detailed balance < 1e-10"
      true
      (rel_fg < 1e-10)
;;

let test_mf7_presets_and_detailed_balance () =
  let presets =
    [ Mf7_thermal.H2O; Mf7_thermal.D2O; Mf7_thermal.Graphite; Mf7_thermal.BeO ]
  in
  List.iter
    (fun p ->
      let mat = Mf7_thermal.make_preset p in
      Alcotest.(check bool)
        (mat.name ^ " bound XS positive")
        true
        (mat.inelastic.bound_xs_b > 0.0);
      (* Crystalline presets have Bragg elastic MT=2; liquid moderators do not *)
      (match p with
       | Graphite | BeO ->
         Alcotest.(check bool)
           (mat.name ^ " has MT=2 coherent elastic")
           true
           (mat.elastic <> None)
       | H2O | D2O ->
         Alcotest.(check bool) (mat.name ^ " no MT=2 elastic") true (mat.elastic = None));
      (* Detailed balance S(alpha, -beta) = exp(-beta) * S(alpha, beta) < 1e-10 *)
      let alphas = [| 0.05; 0.5; 2.0; 10.0 |] in
      let betas = [| 0.1; 0.5; 1.5; 4.0 |] in
      Array.iter
        (fun alpha ->
          Array.iter
            (fun beta ->
              let sp =
                Mf7_thermal.eval_s_alpha_beta mat.inelastic ~temp_k:293.6 ~alpha ~beta
              in
              let sm =
                Mf7_thermal.eval_s_alpha_beta
                  mat.inelastic
                  ~temp_k:293.6
                  ~alpha
                  ~beta:(-.beta)
              in
              let expected = exp (-.beta) *. sp in
              Alcotest.(check bool) (mat.name ^ " S > 0") true (sp > 0.0 && expected > 0.0);
              let rel = abs_float (sm -. expected) /. expected in
              Alcotest.(check bool)
                (Printf.sprintf
                   "%s detailed balance (%.2f,%.2f) < 1e-10"
                   mat.name
                   alpha
                   beta)
                true
                (rel < 1e-10))
            betas)
        alphas)
    presets
;;

(* - thermr tests section - *)

let check_strictly_descending name bounds expected_len expected_hi expected_lo =
  Alcotest.(check int) (name ^ " length") expected_len (Array.length bounds);
  Alcotest.(check (float 1e-6)) (name ^ " E_max") expected_hi bounds.(0);
  Alcotest.(check (float 1e-10))
    (name ^ " E_min")
    expected_lo
    bounds.(Array.length bounds - 1);
  for i = 1 to Array.length bounds - 1 do
    Alcotest.(check bool)
      (Printf.sprintf "%s strictly descending at %d" name i)
      true
      (bounds.(i) > 0.0 && bounds.(i) < bounds.(i - 1))
  done
;;

let test_thermr_grids_and_schema_config () =
  let xmas = Thermr.xmas_172_bounds_ev () in
  let shem = Thermr.shem_361_bounds_ev () in
  check_strictly_descending "XMAS-172" xmas 173 1.96403e+07 1.0e-5;
  check_strictly_descending "SHEM-361" shem 362 1.96403e+07 1.100027e-4;
  match
    Thermr.make_schema_3_0_0_config
      ~preset:Mf7_thermal.H2O
      ~upscatter_cutoff_ev:4.0
      ~legendre_order_max:3
      ~temperature_k:293.6
      ~grid:`Xmas_172
      ()
  with
  | Error e -> Alcotest.fail (Atome_error.Groupr.to_string e)
  | Ok cfg ->
    Alcotest.(check string) "schema version 3.0.0" "3.0.0" cfg.schema_version;
    Alcotest.(check bool) "allow_upscatter enabled" true cfg.allow_upscatter;
    Alcotest.(check bool) "detailed_balance_enforced" true cfg.detailed_balance_enforced;
    Alcotest.(check (float 1e-9))
      "cutoff 4.0 eV"
      4.0
      (Units.to_float cfg.upscatter_cutoff_ev);
    let json = Thermr.schema_3_0_0_manifest_json cfg in
    Alcotest.(check bool)
      "manifest JSON mentions 3.0.0"
      true
      (String.length json > 0 && String.sub json 0 26 = "{\"schema_version\":\"3.0.0\",");
    let gcfg = Thermr.to_groupr_config cfg in
    Alcotest.(check int)
      "groupr_config has 173 bounds"
      173
      (Array.length gcfg.energy_bounds_ev)
;;

let test_thermr_upscatter_and_detailed_balance () =
  let h2o = Mf7_thermal.make_preset Mf7_thermal.H2O in
  let bounds = [| 10.0; 4.0; 1.0; 0.4; 0.14; 0.06; 0.0253; 0.01; 0.001; 1.0e-5 |] in
  match Thermr.build_thermal_transfer h2o ~temp_k:293.6 ~bounds_ev:bounds ~max_l:2 () with
  | Error e -> Alcotest.fail (Atome_error.Groupr.to_string e)
  | Ok res ->
    Alcotest.(check int) "P0..P2 matrices" 3 (Array.length res.scatter_l);
    Alcotest.(check bool)
      "thermal upscatter entries (dst < src) > 0"
      true
      (res.upscatter_entries > 0);
    Alcotest.(check int)
      "helper matches upscatter count"
      res.upscatter_entries
      (Thermr.count_upscatter_entries res.scatter_l.(0));
    Alcotest.(check bool)
      "discrete Maxwellian detailed balance < 1e-10"
      true
      (res.max_detailed_balance_err < 1e-10);
    (* Ensure fast group 0 (4..10 eV) has NO thermal upscatter entries *)
    let p0 = res.scatter_l.(0) in
    let mutable fast_upscat = 0 in
    for dst = 0 to 0 do
      for idx = p0.indptr.(dst) to p0.indptr.(dst + 1) - 1 do
        if p0.indices.(idx) > dst then fast_upscat <- fast_upscat + 1
      done
    done;
    Alcotest.(check int) "no upscatter into fast group > 4 eV" 0 fast_upscat;
    (* Total thermal XS positive inside thermal range *)
    let sig_th = Thermr.sigma_thermal_total h2o ~temp_k:293.6 ~e_ev:0.0253 in
    Alcotest.(check bool) "H2O thermal XS positive at 0.0253 eV" true (sig_th > 0.0)
;;

(* - heatr tests section - *)

let test_heatr_elastic_kerma_and_nrt_lindhard () =
  (* Exact elastic recoil KERMA formula: 2A / (A+1)^2 * (1 - mu_bar) * E * sigma_el *)
  let k_h =
    Heatr_gaminr.elastic_recoil_kerma
      ~awr:1.0
      ~energy_ev:1.0e6
      ~mu_bar_cm:0.0
      ~sigma_el_b:4.0
  in
  Alcotest.(check (float 1e-6)) "H isotropic recoil KERMA = 0.5 * E * sig" 2.0e6 k_h;
  let k_c =
    Heatr_gaminr.elastic_recoil_kerma
      ~awr:12.0
      ~energy_ev:2.0e6
      ~mu_bar_cm:0.25
      ~sigma_el_b:3.0
  in
  let expected_c = 2.0 *. 12.0 /. (13.0 *. 13.0) *. 0.75 *. 2.0e6 *. 3.0 in
  Alcotest.(check (float 1e-6)) "C anisotropic recoil KERMA exact" expected_c k_c;
  (* MT=301 includes prompt gamma; MT=443 excludes escaping prompt gamma *)
  let kr =
    Heatr_gaminr.compute_kerma
      ~awr:12.0
      ~energy_ev:2.0e6
      [ { mt = 2
        ; q_ev = 0.0
        ; sigma_b = 3.0
        ; avg_e_neutron_out_ev = 0.0
        ; avg_e_gamma_out_ev = 0.0
        ; mu_bar_cm = 0.25
        }
      ; { mt = 102
        ; q_ev = 4.946e6
        ; sigma_b = 0.5
        ; avg_e_neutron_out_ev = 0.0
        ; avg_e_gamma_out_ev = 4.946e6
        ; mu_bar_cm = 0.0
        }
      ]
  in
  Alcotest.(check (float 1e-6)) "elastic recoil stored" expected_c kr.elastic_recoil_ev_b;
  Alcotest.(check bool)
    "MT=301 > MT=443 when gamma escapes"
    true
    (kr.mt301_total_ev_b > kr.mt443_kinematic_ev_b);
  (* NRT Lindhard damage energy strictly monotonically increasing across 1 eV..10 MeV *)
  let energies = [| 1.0; 10.0; 50.0; 200.0; 1.0e3; 1.0e4; 1.0e5; 1.0e6; 1.0e7 |] in
  let mutable prev = -1.0 in
  for i = 0 to Array.length energies - 1 do
    let e = energies.(i) in
    let td = Heatr_gaminr.lindhard_damage_energy ~z:26 ~a:55.845 ~recoil_energy_ev:e in
    Alcotest.(check bool)
      (Printf.sprintf "Lindhard T_dam(%.1f) strictly increasing and <= T" e)
      true
      (td > prev && td <= e);
    prev <- td
  done;
  (* NRT displacements thresholds & MT=444 / DPA *)
  Alcotest.(check (float 1e-12))
    "NRT below E_d is 0"
    0.0
    (Heatr_gaminr.nrt_displacements ~ed_ev:40.0 ~damage_energy_ev:30.0);
  Alcotest.(check (float 1e-12))
    "NRT plateau [E_d, 2.5 E_d) is 1"
    1.0
    (Heatr_gaminr.nrt_displacements ~ed_ev:40.0 ~damage_energy_ev:60.0);
  let dm =
    Heatr_gaminr.elastic_damage_mt444
      ~z:26
      ~a:55.845
      ~ed_ev:40.0
      ~energy_ev:1.0e6
      ~sigma_el_b:3.0
      ()
  in
  Alcotest.(check bool) "MT=444 damage XS > 0" true (dm.mt444_damage_xs_ev_b > 0.0);
  Alcotest.(check (float 1e-8))
    "DPA XS matches 0.8 * MT444 / (2 E_d)"
    (0.8 *. dm.mt444_damage_xs_ev_b /. 80.0)
    dm.dpa_xs_b
;;

(* - gaminr tests section - *)

let test_gaminr_mf12_13_15_and_energy_conservation () =
  let mat = 2631 in
  (* MF=12/MT=102: 1 discrete gamma (LF=2, EG=1.5 MeV) with multiplicity Y=2.0 *)
  let m12_head = cont_card ~mat ~mf:12 ~mt:102 ~ns:1 26056.0 55.45 1 0 1 0 in
  let m12_tab1 =
    tab1_cards
      ~mat
      ~mf:12
      ~mt:102
      ~ns_start:2
      1.5e6
      0.0
      0
      2
      [| 1.0e-5; 2.0e7 |]
      [| 2.0; 2.0 |]
  in
  let m12_end = send_card ~mat ~mf:12 ~ns:10 in
  (* MF=13/MT=4: 1 continuum photon production XS (LF=1, sigma=0.5 b) *)
  let m13_head = cont_card ~mat ~mf:13 ~mt:4 ~ns:11 26056.0 55.45 0 0 1 0 in
  let m13_tab1 =
    tab1_cards
      ~mat
      ~mf:13
      ~mt:4
      ~ns_start:12
      0.0
      0.0
      0
      1
      [| 1.0e-5; 2.0e7 |]
      [| 0.5; 0.5 |]
  in
  let m13_end = send_card ~mat ~mf:13 ~ns:20 in
  (* MF=15/MT=4: 1 flat continuum spectrum on [0, 2.0 MeV] (mean E = 1.0 MeV) *)
  let m15_head = cont_card ~mat ~mf:15 ~mt:4 ~ns:21 26056.0 55.45 0 0 1 0 in
  let m15_pe =
    tab1_cards
      ~mat
      ~mf:15
      ~mt:4
      ~ns_start:22
      0.0
      0.0
      0
      1
      [| 1.0e-5; 2.0e7 |]
      [| 1.0; 1.0 |]
  in
  let m15_t2_head = cont_card ~mat ~mf:15 ~mt:4 ~ns:30 0.0 0.0 0 0 1 2 in
  let m15_t2_reg = int_pair_card ~mat ~mf:15 ~mt:4 ~ns:31 2 2 in
  let m15_e1 =
    tab1_cards
      ~mat
      ~mf:15
      ~mt:4
      ~ns_start:32
      0.0
      1.0e-5
      0
      0
      [| 0.0; 2.0e6 |]
      [| 5.0e-7; 5.0e-7 |]
  in
  let m15_e2 =
    tab1_cards
      ~mat
      ~mf:15
      ~mt:4
      ~ns_start:40
      0.0
      2.0e7
      0
      0
      [| 0.0; 2.0e6 |]
      [| 5.0e-7; 5.0e-7 |]
  in
  let m15_end = send_card ~mat ~mf:15 ~ns:50 in
  let tape =
    build_tape
      ((m12_head :: m12_tab1)
       @ [ m12_end; m13_head ]
       @ m13_tab1
       @ [ m13_end; m15_head ]
       @ m15_pe
       @ [ m15_t2_head; m15_t2_reg ]
       @ m15_e1
       @ m15_e2
       @ [ m15_end ])
  in
  match Heatr_gaminr.parse_gaminr_string tape with
  | Error e -> Alcotest.fail (Atome_error.Mf456.to_string e)
  | Ok (mf12, mf13, mf15) ->
    Alcotest.(check int) "1 MF=12 section" 1 (List.length mf12);
    Alcotest.(check int) "1 MF=13 section" 1 (List.length mf13);
    Alcotest.(check int) "1 MF=15 section" 1 (List.length mf15);
    let n_bounds = [| 1.0e7; 1.0e6; 1.0 |] in
    (* Choose photon group [1.0e6, 2.0e6] whose midpoint is EXACTLY 1.5 MeV *)
    let g_bounds = [| 2.0e6; 1.0e6; 1.0e5 |] in
    let sig_102 = 3.0 in
    (match
       Heatr_gaminr.collapse_gaminr
         ~neutron_bounds_ev:n_bounds
         ~photon_bounds_ev:g_bounds
         ~mf3_xs:[ (102, fun _ -> sig_102) ]
         ~mf12
         ~mf13:[]
         ~mf15:[]
         ~photon_xs:(fun _ -> 0.2, 1.0, 0.1)
         ()
     with
     | Error e -> Alcotest.fail (Atome_error.Groupr.to_string e)
     | Ok res_disc ->
       (* Exact energy conservation for discrete gamma at group midpoint 1.5 MeV *)
       for src = 0 to 1 do
         Alcotest.(check (float 1e-6))
           "discrete gamma emitted energy == Y * sig * EG"
           (2.0 *. sig_102 *. 1.5e6)
           res_disc.emitted_photon_energy_ev_b.(src);
         Alcotest.(check (float 1e-6))
           "discrete gamma collapsed energy == emitted energy"
           res_disc.emitted_photon_energy_ev_b.(src)
           res_disc.collapsed_photon_energy_ev_b.(src)
       done;
       (* Gamma heating positive and pair production active above 1.022 MeV *)
       Alcotest.(check bool)
         "gamma heating grp0 (1.5 MeV) > grp1 (0.55 MeV)"
         true
         (res_disc.gamma_heating_ev_b.(0) > res_disc.gamma_heating_ev_b.(1));
       (* Continuum MF=13 + MF=15: verify photon yield conservation and energy accuracy *)
       (match
          Heatr_gaminr.collapse_gaminr
            ~neutron_bounds_ev:n_bounds
            ~photon_bounds_ev:[| 2.0e6; 1.5e6; 1.0e6; 0.5e6; 1.0e-3 |]
            ~mf13
            ~mf15
            ()
        with
        | Error e -> Alcotest.fail (Atome_error.Groupr.to_string e)
        | Ok res_cont ->
          let csr = res_cont.transfer_csr in
          let mutable col0_sum = 0.0 in
          for r = 0 to csr.n_rows - 1 do
            for idx = csr.indptr.(r) to csr.indptr.(r + 1) - 1 do
              if csr.indices.(idx) = 0 then col0_sum <- col0_sum +. csr.values.(idx)
            done
          done;
          Alcotest.(check (float 1e-6))
            "MF=13/15 photon yield conserved (0.5 b)"
            0.5
            col0_sum;
          let rel_e =
            abs_float
              (res_cont.collapsed_photon_energy_ev_b.(0)
               -. res_cont.emitted_photon_energy_ev_b.(0))
            /. res_cont.emitted_photon_energy_ev_b.(0)
          in
          Alcotest.(check bool)
            "MF=13/15 flat spectrum energy conserved (< 1e-6)"
            true
            (rel_e < 1e-6)))
;;

(* - group grids and end-to-end schema 3.0.0 tests section - *)

let check_strict_desc_pos name arr expected_len =
  Alcotest.(check int) (name ^ " length") expected_len (Array.length arr);
  Alcotest.(check bool) (name ^ " min > 0") true (arr.(expected_len - 1) > 0.0);
  for i = 0 to expected_len - 2 do
    Alcotest.(check bool)
      (Printf.sprintf "%s strictly desc @%d" name i)
      true
      (arr.(i) > arr.(i + 1) && Float.is_finite arr.(i))
  done
;;

let test_exact_group_grids () =
  check_strict_desc_pos "ECCO-33" (Group_grids.ecco_33_bounds_ev ()) 34;
  check_strict_desc_pos "XMAS-172" (Group_grids.xmas_172_bounds_ev ()) 173;
  check_strict_desc_pos "SHEM-281" (Group_grids.shem_281_bounds_ev ()) 282;
  check_strict_desc_pos "SHEM-361" (Group_grids.shem_361_bounds_ev ()) 362;
  check_strict_desc_pos "ECCO-1968" (Group_grids.ecco_1968_bounds_ev ()) 1969;
  Alcotest.(check bool)
    "by_name resolves SHEM-281"
    true
    (Option.is_some (Group_grids.by_name "SHEM-281"));
  Alcotest.(check bool)
    "by_name resolves ecco_1968"
    true
    (Option.is_some (Group_grids.by_name "ecco_1968"));
  Alcotest.(check bool)
    "by_name rejects unknown"
    true
    (Option.is_none (Group_grids.by_name "not-a-grid"));
  let s281 = Group_grids.shem_281_bounds_ev () in
  let s361 = Group_grids.shem_361_bounds_ev () in
  Alcotest.(check (float 1e-9)) "SHEM-281 lower bound" 1.100027e-4 s281.(281);
  Alcotest.(check (float 1e-9)) "SHEM-361 lower bound" 1.100027e-4 s361.(361)
;;

let test_mf7_fixture_and_parallel_thermr () =
  let path = "fixtures/endf_mf7_h_in_h2o_mini.endf" in
  let text = Endf_record.read_file_string path in
  match Mf7_thermal.parse_string text with
  | Error e -> Alcotest.fail (Atome_error.Mf456.to_string e)
  | Ok (_, None) -> Alcotest.fail "expected MT=4 in H_in_H2O fixture"
  | Ok (mt2_opt, Some mt4) ->
    Alcotest.(check int) "6 beta tables" 6 (Array.length mt4.beta_tables);
    let mat : Mf7_thermal.thermal_material =
      { name = "H_in_H2O"
      ; preset = None
      ; za = mt4.za
      ; awr = mt4.awr
      ; elastic = mt2_opt
      ; inelastic = mt4
      }
    in
    (* 36-group thermal grid triggers the parallel Par_endf.map path (nt >= 32). *)
    let bounds =
      Array.init 37 (fun i ->
        let t = Float.of_int i /. 36.0 in
        3.5 *. Float.exp (t *. Float.log (1.0e-4 /. 3.5)))
    in
    (match
       Thermr.build_thermal_transfer
         mat
         ~temp_k:293.6
         ~bounds_ev:bounds
         ~max_l:1
         ~n_energy_quad:2
         ~n_mu_quad:4
         ()
     with
     | Error e -> Alcotest.fail (Atome_error.Groupr.to_string e)
     | Ok res ->
       Alcotest.(check bool) "upscatter > 0" true (res.upscatter_entries > 0);
       Alcotest.(check bool)
         "parallel detailed balance < 1e-12"
         true
         (res.max_detailed_balance_err < 1e-12))
;;

let test_native_pipeline_schema_3_0_0_roundtrip () =
  let tmp_root = Printf.sprintf "/tmp/atome_ndgen_s30_%d" (Unix.getpid ()) in
  let rec rm_rf p =
    if Sys.file_exists p
    then
      if Sys.is_directory p
      then (
        Array.iter (fun e -> rm_rf (Filename.concat p e)) (Sys.readdir p);
        Sys.rmdir p)
      else Sys.remove p
  in
  rm_rf tmp_root;
  Sys.mkdir tmp_root 0o755;
  Fun.protect
    ~finally:(fun () -> rm_rf tmp_root)
    (fun () ->
      let pu_src = Filename.concat (Sys.getcwd ()) "fixtures/endfb80_pu241_real.endf" in
      let tsl_src =
        Filename.concat (Sys.getcwd ()) "fixtures/endf_mf7_h_in_h2o_mini.endf"
      in
      let dec_src = Filename.concat (Sys.getcwd ()) "fixtures/pu239_mf8_457.endf" in
      let mg_cfg = Filename.concat tmp_root "mg.json" in
      let mg_out = Filename.concat tmp_root "mg_out" in
      let ce_cfg = Filename.concat tmp_root "ce.json" in
      let ce_out = Filename.concat tmp_root "ce_out" in
      let mg_json =
        Printf.sprintf
          "{\"library_id\":\"S30-MG\",\"endf_files\":[\"%s\"],\"decay_files\":[\"%s\"],\"energy_grid\":\"ecco33\",\"temperature_grid_k\":[293.6,600.0],\"sigma0_grid_b\":[1.0e10,10.0],\"legendre_order_max\":1,\"allow_upscatter\":true,\"reconr_err\":0.05,\"broadr_err\":0.05,\"broadr_emax_ev\":1.0e4,\"purr_bins\":8,\"purr_ladders\":8,\"tsl_files\":[{\"name\":\"H_in_H2O\",\"bound_zai\":10010,\"path\":\"%s\"}]}"
          pu_src
          dec_src
          tsl_src
      in
      let write_str p s =
        let oc = open_out_bin p in
        output_string oc s;
        close_out oc
      in
      write_str mg_cfg mg_json;
      (match
         Atome_bundle.Native_pipeline.build_native_mg_from_json
           ~log:Atome_log.noop
           ~cfg_path:mg_cfg
           ~out_dir:mg_out
       with
       | Error e -> Alcotest.fail (Atome_error.App.to_string e)
       | Ok _ ->
         let manifest = Yojson.Safe.from_file (Filename.concat mg_out "manifest.json") in
         let schema =
           match manifest with
           | `Assoc kv ->
             (match List.assoc_opt "schema_version" kv with
              | Some (`String s) -> s
              | _ -> "")
           | _ -> ""
         in
         Alcotest.(check string) "MG schema_version is 3.0.0" "3.0.0" schema;
         (match Atome_bundle.Reader.read_bundle mg_out with
          | Error e -> Alcotest.fail (Atome_error.Reader.to_string e)
          | Ok b ->
            Alcotest.(check bool)
              "allow_upscatter round-tripped"
              true
              b.meta.allow_upscatter;
            Alcotest.(check int)
              "1 thermal scattering entry round-tripped"
              1
              (Array.length b.thermal_scattering);
            Alcotest.(check string)
              "TSL name H_in_H2O"
              "H_in_H2O"
              b.thermal_scattering.(0).name;
            Alcotest.(check bool)
              "TSL upscatter entries > 0"
              true
              (let csr = b.thermal_scattering.(0).scatter_l0_by_t.(0) in
               let mutable up = 0 in
               for dst = 0 to csr.n_rows - 1 do
                 for idx = csr.indptr.(dst) to csr.indptr.(dst + 1) - 1 do
                   if dst < csr.indices.(idx) && abs_float csr.values.(idx) > 0.0
                   then up <- up + 1
                 done
               done;
               up > 0)));
      let ce_json =
        Printf.sprintf
          "{\"library_id\":\"S30-CE\",\"endf_files\":[\"%s\"],\"temperature_grid_k\":[293.6],\"reconr_err\":0.05,\"broadr_err\":0.05,\"broadr_emax_ev\":1.0e4,\"purr_bins\":8,\"purr_ladders\":8,\"tsl_files\":[{\"name\":\"H_in_H2O\",\"bound_zai\":10010,\"path\":\"%s\"}]}"
          pu_src
          tsl_src
      in
      write_str ce_cfg ce_json;
      match
        Atome_bundle.Native_pipeline.build_ce_from_json
          ~log:Atome_log.noop
          ~cfg_path:ce_cfg
          ~out_dir:ce_out
      with
      | Error e -> Alcotest.fail (Atome_error.App.to_string e)
      | Ok _ ->
        (match Atome_bundle.Ce_reader.read_ce_bundle ce_out with
         | Error e -> Alcotest.fail (Atome_error.Ce_validate.to_string e)
         | Ok cb ->
           Alcotest.(check int)
             "CE bundle has 1 thermal scattering entry"
             1
             (Array.length cb.thermal_scattering);
           Alcotest.(check string)
             "CE TSL name H_in_H2O"
             "H_in_H2O"
             cb.thermal_scattering.(0).name))
;;

let suite =
  [ Alcotest.test_case "mf7_mt2_and_mt4_parsing" `Quick test_mf7_mt2_and_mt4_parsing
  ; Alcotest.test_case
      "mf7_presets_and_detailed_balance"
      `Quick
      test_mf7_presets_and_detailed_balance
  ; Alcotest.test_case
      "thermr_grids_and_schema_config"
      `Quick
      test_thermr_grids_and_schema_config
  ; Alcotest.test_case
      "thermr_upscatter_and_detailed_balance"
      `Quick
      test_thermr_upscatter_and_detailed_balance
  ; Alcotest.test_case
      "heatr_elastic_kerma_and_nrt_lindhard"
      `Quick
      test_heatr_elastic_kerma_and_nrt_lindhard
  ; Alcotest.test_case
      "gaminr_mf12_13_15_and_energy_conservation"
      `Quick
      test_gaminr_mf12_13_15_and_energy_conservation
  ; Alcotest.test_case "exact_group_grids" `Quick test_exact_group_grids
  ; Alcotest.test_case
      "mf7_fixture_and_parallel_thermr"
      `Quick
      test_mf7_fixture_and_parallel_thermr
  ; Alcotest.test_case
      "native_pipeline_schema_3_0_0_roundtrip"
      `Quick
      test_native_pipeline_schema_3_0_0_roundtrip
  ]
;;
