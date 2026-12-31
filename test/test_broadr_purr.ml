(* SPDX-License-Identifier: MIT *)

(** Native [BROADR] (exact [SIGMA1] Doppler broadening), [PURR] ([SplitMix64] URR
    probability tables), and zero-allocation unboxed kernel test suites. *)

open Atome_units
open Atome_endf

(* - BROADR SIGMA1 tests section - *)

let test_broadr_inv_v_and_constant () =
  (* 1. Exact constant free-gas formula check: sigma(E) = 10.0 *)
  let es = [| 1e-4; 1e-3; 1e-2; 1e-1; 1.0; 10.0; 100.0; 1e4 |] in
  let const_g =
    { Reconr.energies_ev = es; sigma_b = Array.make (Array.length es) 10.0 }
  in
  let awr = 238.0 in
  let dt = 300.0 in
  let alpha = awr /. (Broadr.k_boltzmann_ev_per_k *. dt) in
  let inv_sqrt_pi = 1.0 /. sqrt (4.0 *. atan 1.0) in
  let prep_const = Broadr.prepare_point ~awr ~delta_t_k:dt const_g in
  List.iter
    (fun e ->
      let got = Broadr.broaden_point ~awr ~delta_t_k:dt const_g e in
      let got_p = Broadr.broaden_point_prepared prep_const e in
      Alcotest.(check int64)
        "prepared matches broaden_point bitwise"
        (Int64.bits_of_float got)
        (Int64.bits_of_float got_p);
      let y = sqrt (alpha *. e) in
      let expected =
        10.0
        *. (((1.0 +. (0.5 /. (y *. y))) *. Float.erf y)
            +. (exp (-.(y *. y)) *. inv_sqrt_pi /. y))
      in
      Alcotest.(check (float 1e-7)) "constant free-gas SIGMA1" expected got)
    [ 1e-3; 1e-2; 1.0; 100.0 ];
  (* 2. 1/v invariance: sigma(E) = 10 / sqrt(E) broadened from 0 K to 300 K / 1500 K *)
  let nv = 400 in
  let log_lo = log 1e-5 in
  let log_hi = log 1e4 in
  let e_inv =
    Array.init nv (fun i ->
      exp (log_lo +. (float_of_int i /. float_of_int (nv - 1) *. (log_hi -. log_lo))))
  in
  let g_inv =
    { Reconr.energies_ev = e_inv; sigma_b = Array.map (fun e -> 10.0 /. sqrt e) e_inv }
  in
  List.iter
    (fun tk ->
      List.iter
        (fun e ->
          let got = Broadr.broaden_point ~awr ~delta_t_k:tk g_inv e in
          let expected = 10.0 /. sqrt e in
          let rel = abs_float (got -. expected) /. expected in
          Alcotest.(check bool) "1/v invariance < 0.1%" true (rel < 1e-3))
        [ 1e-2; 1.0; 100.0; 1000.0 ])
    [ 300.0; 1500.0 ]
;;

let test_broadr_resonance_and_semigroup () =
  let path = Test_support.find_fixture "mf2_slbw_single.endf" in
  match Mf2_resonance.parse_file path with
  | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e)
  | Ok [ sec ] ->
    let cfg_r = Njoy_pipeline.default_reconr_config in
    (match Reconr.reconstruct_resolved ~mf2:(Some sec) ~mf3:[] ~cfg:cfg_r with
     | Error e -> Alcotest.fail (Atome_error.Reconr.to_string e)
     | Ok nuc0 ->
       let cfg_b = { Njoy_pipeline.default_broadr_config with err = 0.005 } in
       (match
          ( Broadr.broaden_nuclide
              ~awr:237.0
              ~t_ref_k:0.0
              ~t_target_k:300.0
              ~cfg:cfg_b
              nuc0
          , Broadr.broaden_nuclide
              ~awr:237.0
              ~t_ref_k:0.0
              ~t_target_k:1200.0
              ~cfg:cfg_b
              nuc0 )
        with
        | Ok nuc300, Ok nuc1200 ->
          let peak0 = Reconr.eval_linear nuc0.capture 100.0 in
          let peak300 = Reconr.eval_linear nuc300.capture 100.0 in
          let peak1200 = Reconr.eval_linear nuc1200.capture 100.0 in
          Alcotest.(check bool) "peak drops 0 -> 300 K" true (peak300 < peak0);
          Alcotest.(check bool) "peak drops 300 -> 1200 K" true (peak1200 < peak300);
          (* Semigroup: 0 -> 300 -> 1200 K matches direct 0 -> 1200 K *)
          (match
             Broadr.broaden_nuclide
               ~awr:237.0
               ~t_ref_k:300.0
               ~t_target_k:1200.0
               ~cfg:cfg_b
               nuc300
           with
           | Error e -> Alcotest.fail (Atome_error.Broadr.to_string e)
           | Ok nuc_step ->
             let p_step = Reconr.eval_linear nuc_step.capture 100.0 in
             let rel = abs_float (p_step -. peak1200) /. Float.max 1e-6 peak1200 in
             Alcotest.(check bool) "semigroup peak agrees < 1%" true (rel < 0.01));
          (* Domain-parallel broadening matches sequential bit-for-bit *)
          let ts = [: 300.0; 1200.0 :] in
          let par_out =
            Atome_bundle.Par.map
              (fun tk ->
                let cfg_b_local =
                  { Njoy_pipeline.err = 0.005; emax_ev = Units.ev 2.0e6; temps_k = [||] }
                in
                match Mf2_resonance.parse_file path with
                | Error e -> Error (Atome_error.Broadr.Reconr_error (Mf2_error e))
                | Ok [ s ] ->
                  (match
                     Reconr.reconstruct_resolved
                       ~mf2:(Some s)
                       ~mf3:[]
                       ~cfg:Njoy_pipeline.default_reconr_config
                   with
                   | Error e -> Error (Atome_error.Broadr.Reconr_error e)
                   | Ok n0 ->
                     Broadr.broaden_nuclide
                       ~awr:237.0
                       ~t_ref_k:0.0
                       ~t_target_k:tk
                       ~cfg:cfg_b_local
                       n0)
                | Ok _ -> Error Atome_error.Broadr.Empty_grid)
              ts
          in
          (match par_out.(0), par_out.(1) with
           | Ok (Ok p300), Ok (Ok p1200) ->
             Alcotest.(check (float 0.0))
               "par==seq 300 K"
               peak300
               (Reconr.eval_linear p300.capture 100.0);
             Alcotest.(check (float 0.0))
               "par==seq 1200 K"
               peak1200
               (Reconr.eval_linear p1200.capture 100.0)
           | _ -> Alcotest.fail "parallel broaden failed")
        | Error e, _ | _, Error e -> Alcotest.fail (Atome_error.Broadr.to_string e)))
  | Ok _ -> Alcotest.fail "expected 1 section"
;;

(* - PURR probability-table tests section - *)

let test_purr_splitmix64_and_tables () =
  (* Exact SplitMix64 reference vectors matching atome-core uq_sampler.rs *)
  Alcotest.(check int64) "splitmix64(0)" 0xE220A8397B1DCDAFL (Purr.splitmix64 0L);
  let u0 = Purr.uniform_draw 42L 0L in
  Alcotest.(check bool) "uniform_draw in [0,1)" true (u0 >= 0.0 && u0 < 1.0);
  Alcotest.(check (float 0.0)) "uniform_draw deterministic" u0 (Purr.uniform_draw 42L 0L);
  (* Build synthetic URR range and check invariants *)
  let zai =
    match Nuclide_id.make ~z:92 ~a:238 ~isomer:0 with
    | Ok z -> z
    | Error e -> Alcotest.fail (Atome_error.Nuclide_id.to_string e)
  in
  let pt : Mf2_resonance.urr_energy_point =
    { energy_ev = Units.ev 2.0e4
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
    { e_lo_ev = Units.ev 1.0e4
    ; e_hi_ev = Units.ev 1.0e5
    ; lrf = 2
    ; lssf = 0
    ; spin = 0.0
    ; ap_1e12cm = 0.94
    ; points = [| pt |]
    ; groups = [| grp |]
    }
  in
  let cfg = Njoy_pipeline.default_purr_config in
  match
    ( Purr.generate_table ~zai ~temp_idx:0 ~e_idx:0 ~temp_k:600.0 ~energy_ev:2.0e4 ~cfg ur
    , Purr.generate_table ~zai ~temp_idx:0 ~e_idx:0 ~temp_k:600.0 ~energy_ev:2.0e4 ~cfg ur
    )
  with
  | Ok t1, Ok t2 ->
    Alcotest.(check int) "20 probability bands" 20 (Array.length t1.bands);
    let p_sum = ref 0.0 in
    Array.iteri
      (fun i (b : Njoy_pipeline.prob_table_band) ->
        p_sum := !p_sum +. b.prob;
        Alcotest.(check bool) "prob >= 0" true (b.prob >= 0.0);
        Alcotest.(check (float 0.0))
          "deterministic tot_b"
          (Units.to_float b.tot_b)
          (Units.to_float t2.bands.(i).tot_b);
        if i > 0
        then
          Alcotest.(check bool)
            "ascending tot_b"
            true
            (Units.to_float b.tot_b >= Units.to_float t1.bands.(i - 1).tot_b);
        let sum_p =
          Units.to_float b.ela_b +. Units.to_float b.fis_b +. Units.to_float b.cap_b
        in
        Alcotest.(check (float 1e-12))
          "tot == ela + fis + cap"
          (Units.to_float b.tot_b)
          sum_p)
      t1.bands;
    Alcotest.(check (float 1e-14)) "sum prob == 1.0" 1.0 !p_sum;
    (* Bondarenko self-shielding monotonicity with sigma0 *)
    let s1, _, _, _ = Purr.bondarenko_shielded t1 ~sigma0_b:1.0 in
    let s2, _, _, _ = Purr.bondarenko_shielded t1 ~sigma0_b:100.0 in
    let s3, _, _, _ = Purr.bondarenko_shielded t1 ~sigma0_b:1e10 in
    Alcotest.(check bool) "shielding mono 1<=100" true (s1 <= s2 +. 1e-12);
    Alcotest.(check bool) "shielding mono 100<=inf" true (s2 <= s3 +. 1e-12)
  | Error e, _ | _, Error e -> Alcotest.fail (Atome_error.Purr.to_string e)
;;

let test_zero_alloc_unboxed_kernels () =
  let module F = Stdlib_upstream_compatible.Float_u in
  let module I64 = Stdlib_upstream_compatible.Int64_u in
  let grid =
    { Reconr.energies_ev = [| 0.01; 0.1; 1.0; 10.0; 100.0; 1000.0 |]
    ; sigma_b = [| 12.0; 8.5; 6.0; 15.0; 9.0; 5.0 |]
    }
  in
  let h2o = Mf7_thermal.make_preset Mf7_thermal.H2O in
  let iters = 1000 in
  let seed = I64.of_int64 0x9e3779b97f4a7c15L in
  (* Warm up so lazy/initial runtime state is excluded. *)
  let _ = Purr.splitmix64_u seed in
  let _ = Purr.draw_word_u seed (I64.of_int64 1L) in
  let _ = Purr.uniform_draw_u seed (I64.of_int64 1L) in
  let _ = Reconr.eval_linear_u grid (F.of_float 3.5) in
  let _ =
    Mf7_thermal.eval_s_alpha_beta_u
      h2o.inelastic
      ~temp_k:(F.of_float 293.6)
      ~alpha:(F.of_float 1.2)
      ~beta:(F.of_float 0.8)
  in
  let _ = Mf4_angle.legendre_p_u 5 (F.of_float 0.35) in
  let minor_delta f =
    let s0 = Gc.stat () in
    f ();
    let s1 = Gc.stat () in
    s1.minor_words -. s0.minor_words
  in
  let d_prng =
    minor_delta (fun () ->
      let mutable acc = I64.of_int64 0L in
      let mutable uacc = F.of_float 0.0 in
      for i = 0 to iters - 1 do
        let c = I64.of_int64 (Int64.of_int i) in
        acc <- I64.logxor acc (Purr.splitmix64_u c);
        acc <- I64.logxor acc (Purr.draw_word_u seed c);
        uacc <- F.add uacc (Purr.uniform_draw_u seed c)
      done;
      ignore (Sys.opaque_identity (I64.to_int64 acc));
      ignore (Sys.opaque_identity (F.to_float uacc)))
  in
  let d_eval =
    minor_delta (fun () ->
      let mutable racc = F.of_float 0.0 in
      for i = 0 to iters - 1 do
        let e = F.of_float (0.05 +. Float.of_int i) in
        racc <- F.add racc (Reconr.eval_linear_u grid e)
      done;
      ignore (Sys.opaque_identity (F.to_float racc)))
  in
  let d_sab =
    minor_delta (fun () ->
      let mutable sacc = F.of_float 0.0 in
      for i = 0 to iters - 1 do
        let a = F.of_float (0.2 +. (0.003 *. Float.of_int i)) in
        let b = F.of_float (0.1 +. (0.002 *. Float.of_int (i mod 50))) in
        sacc
        <- F.add
             sacc
             (Mf7_thermal.eval_s_alpha_beta_u
                h2o.inelastic
                ~temp_k:(F.of_float 293.6)
                ~alpha:a
                ~beta:b)
      done;
      ignore (Sys.opaque_identity (F.to_float sacc)))
  in
  let d_leg =
    minor_delta (fun () ->
      let mutable lacc = F.of_float 0.0 in
      for i = 0 to iters - 1 do
        let mu = F.of_float (-0.9 +. (0.0018 *. Float.of_int i)) in
        lacc <- F.add lacc (Mf4_angle.legendre_p_u (i land 7) mu)
      done;
      ignore (Sys.opaque_identity (F.to_float lacc)))
  in
  (* Prepared MF=7 log-space S(alpha, beta) kernel: parity + 0 minor words. *)
  let check_prep_parity tk =
    let prep = Mf7_thermal.prepare_mt4_temp h2o.inelastic ~temp_k:tk in
    let betas = [| -3.5; -0.4; 0.0; 0.35; 2.2; 120.0 |] in
    let alphas = [| 0.05; 0.8; 3.5; 250.0 |] in
    for ib = 0 to Array.length betas - 1 do
      let b = F.of_float betas.(ib) in
      let #(lo, hi, tb, exp_hb) = Mf7_thermal.find_beta_bracket_u prep ~beta:b in
      for ia = 0 to Array.length alphas - 1 do
        let a = F.of_float alphas.(ia) in
        let v_prep =
          F.to_float
            (Mf7_thermal.eval_prepared_alpha_u prep ~lo ~hi ~tb ~exp_hb ~alpha:a ~beta:b)
        in
        let v_ref =
          F.to_float
            (Mf7_thermal.eval_s_alpha_beta_u
               h2o.inelastic
               ~temp_k:(F.of_float tk)
               ~alpha:a
               ~beta:b)
        in
        let scale = Float.max 1e-30 (Float.abs v_ref) in
        Alcotest.(check bool)
          (Printf.sprintf
             "prepared MF=7 parity T=%.1f a=%.2f b=%.2f (%.15g vs %.15g)"
             tk
             alphas.(ia)
             betas.(ib)
             v_prep
             v_ref)
          true
          (Float.abs (v_prep -. v_ref) <= 1e-13 *. scale)
      done
    done
  in
  check_prep_parity 293.6;
  check_prep_parity 400.0;
  let prep_293 = Mf7_thermal.prepare_mt4_temp h2o.inelastic ~temp_k:293.6 in
  let d_sab_prep =
    minor_delta (fun () ->
      let mutable sacc = F.of_float 0.0 in
      for i = 0 to iters - 1 do
        let b = F.of_float (0.1 +. (0.002 *. Float.of_int (i mod 50))) in
        let #(lo, hi, tb, exp_hb) = Mf7_thermal.find_beta_bracket_u prep_293 ~beta:b in
        let a = F.of_float (0.2 +. (0.003 *. Float.of_int i)) in
        sacc
        <- F.add
             sacc
             (Mf7_thermal.eval_prepared_alpha_u
                prep_293
                ~lo
                ~hi
                ~tb
                ~exp_hb
                ~alpha:a
                ~beta:b)
      done;
      ignore (Sys.opaque_identity (F.to_float sacc)))
  in
  (* MF=2 scratch-based eval_section_into_arr: parity + 0 minor words across all 4
     formalisms (SLBW, MLBW, Reich-Moore, RML). *)
  let scratch = Mf2_resonance.make_eval_scratch () in
  let out_arr = Array.make 4 0.0 in
  let check_mf2_zero_alloc fname =
    let sec =
      match Mf2_resonance.parse_file (Test_support.find_fixture fname) with
      | Ok [ s ] -> s
      | _ -> Alcotest.fail ("failed to parse " ^ fname)
    in
    let e_test = 6.5 in
    let ref_el, ref_cap, ref_fis =
      match Mf2_resonance.eval_section sec e_test with
      | Ok x -> x
      | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e)
    in
    (match
       Mf2_resonance.eval_section_into_arr
         scratch
         sec
         (F.of_float e_test)
         out_arr
         ~offset:1
     with
     | Some e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e)
     | None ->
       Alcotest.(check bool)
         (fname ^ " el exact")
         true
         (Int64.equal (Int64.bits_of_float out_arr.(1)) (Int64.bits_of_float ref_el));
       Alcotest.(check bool)
         (fname ^ " cap exact")
         true
         (Int64.equal (Int64.bits_of_float out_arr.(2)) (Int64.bits_of_float ref_cap));
       Alcotest.(check bool)
         (fname ^ " fis exact")
         true
         (Int64.equal (Int64.bits_of_float out_arr.(3)) (Int64.bits_of_float ref_fis)));
    minor_delta (fun () ->
      let mutable acc = F.of_float 0.0 in
      for i = 0 to iters - 1 do
        let e = F.of_float (1.0 +. (0.01 *. Float.of_int i)) in
        ignore (Mf2_resonance.eval_section_into_arr scratch sec e out_arr ~offset:1);
        acc <- F.add acc (F.of_float out_arr.(1))
      done;
      ignore (Sys.opaque_identity (F.to_float acc)))
  in
  let d_slbw = check_mf2_zero_alloc "mf2_slbw_single.endf" in
  let d_mlbw = check_mf2_zero_alloc "mf2_mlbw_two.endf" in
  let d_rm = check_mf2_zero_alloc "mf2_rm_two.endf" in
  let d_rml = check_mf2_zero_alloc "mf2_rml_single.endf" in
  (* Allow 0 minor words in the loop bodies themselves (the outer [Gc.stat()] call itself
     allocates only its returned stat record, outside the delta). *)
  let check_zero label d =
    Alcotest.(check bool)
      (Printf.sprintf "%s allocates 0 minor words (got %.0f)" label d)
      true
      (d <= 64.0)
  in
  check_zero "Purr.{splitmix64,draw_word,uniform_draw}_u" d_prng;
  check_zero "Reconr.eval_linear_u" d_eval;
  check_zero "Mf7_thermal.eval_s_alpha_beta_u" d_sab;
  check_zero "Mf7_thermal.eval_prepared_alpha_u" d_sab_prep;
  check_zero "Mf4_angle.legendre_p_u" d_leg;
  check_zero "Mf2_resonance.eval_section_into_arr(SLBW)" d_slbw;
  check_zero "Mf2_resonance.eval_section_into_arr(MLBW)" d_mlbw;
  check_zero "Mf2_resonance.eval_section_into_arr(RM)" d_rm;
  check_zero "Mf2_resonance.eval_section_into_arr(RML)" d_rml
;;

let test_prepared_mf2_parity_and_zero_alloc () =
  let module F = Stdlib_upstream_compatible.Float_u in
  let make_zai z a =
    match Nuclide_id.make ~z ~a ~isomer:0 with
    | Ok id -> id
    | Error e -> Alcotest.fail (Atome_error.Nuclide_id.to_string e)
  in
  let make_rm_sec ~zai ~gfa ~gfb =
    let awri = 236.0 in
    let r0 : Mf2_resonance.rm_resonance =
      { er_ev = Units.ev 6.67
      ; aj = 0.5
      ; gn_ev = 1.5e-3
      ; gg_ev = 2.3e-2
      ; gfa_ev = gfa
      ; gfb_ev = gfb
      }
    in
    let r1 : Mf2_resonance.rm_resonance =
      { er_ev = Units.ev 20.87
      ; aj = 0.5
      ; gn_ev = 1.0e-2
      ; gg_ev = 2.3e-2
      ; gfa_ev = -0.5 *. gfa
      ; gfb_ev = 0.7 *. gfb
      }
    in
    let rp : Mf2_resonance.rm_resonance =
      { er_ev = Units.ev 10.2
      ; aj = 1.5
      ; gn_ev = 3.0e-5
      ; gg_ev = 2.3e-2
      ; gfa_ev = 0.3 *. gfa
      ; gfb_ev = -0.2 *. gfb
      }
    in
    let lw_s : Mf2_resonance.l_wave =
      { l = 0
      ; awri
      ; qx_ev = 0.0
      ; apl_1e12cm = 0.948
      ; resonances_bw = [||]
      ; resonances_rm = [| r0; r1 |]
      }
    in
    let lw_p : Mf2_resonance.l_wave =
      { l = 1
      ; awri
      ; qx_ev = 0.0
      ; apl_1e12cm = 0.948
      ; resonances_bw = [||]
      ; resonances_rm = [| rp |]
      }
    in
    let rr : Mf2_resonance.resolved_range =
      { e_lo_ev = Units.ev 0.1
      ; e_hi_ev = Units.ev 100.0
      ; formalism = Mf2_resonance.Reich_moore
      ; naps = 1
      ; spin = 0.0
      ; ap_1e12cm = 0.948
      ; ap_tab = None
      ; l_waves = [| lw_s; lw_p |]
      ; rml = None
      }
    in
    { Mf2_resonance.zai; awr = awri; abn = 1.0; resolved = [| rr |]; unresolved = [||] }
  in
  let load_fixture fname =
    match Mf2_resonance.parse_file (Test_support.find_fixture fname) with
    | Ok [ s ] -> s
    | _ -> Alcotest.fail ("failed to parse " ^ fname)
  in
  let scratch = Mf2_resonance.make_eval_scratch () in
  let out_ref = Array.make 3 0.0 in
  let out_prep = Array.make 3 0.0 in
  let energies = [| 1.25; 6.5; 6.67; 10.2; 15.0; 20.87; 42.3 |] in
  let iters = 1000 in
  let check_case label sec =
    let psec =
      match Mf2_resonance.prepare_section sec with
      | Ok p -> p
      | Error e -> Alcotest.fail (label ^ ": " ^ Atome_error.Mf2_resonance.to_string e)
    in
    Array.iter
      (fun e ->
        let eu = F.of_float e in
        (match Mf2_resonance.eval_section_into_arr scratch sec eu out_ref ~offset:0 with
         | Some err -> Alcotest.fail (Atome_error.Mf2_resonance.to_string err)
         | None -> ());
        (match
           Mf2_resonance.eval_prepared_into_arr scratch psec eu out_prep ~offset:0
         with
         | Some err -> Alcotest.fail (Atome_error.Mf2_resonance.to_string err)
         | None -> ());
        for ch = 0 to 2 do
          let r = out_ref.(ch) in
          let p = out_prep.(ch) in
          let scale = Float.max 1e-30 (Float.abs r) in
          Alcotest.(check bool)
            (Printf.sprintf "%s parity ch=%d E=%.2f (%.15g vs %.15g)" label ch e p r)
            true
            (Float.abs (p -. r) <= 1e-13 *. scale)
        done)
      energies;
    (* Zero-alloc check over 1000 evaluations. *)
    ignore
      (Mf2_resonance.eval_prepared_into_arr
         scratch
         psec
         (F.of_float 6.5)
         out_prep
         ~offset:0);
    let s0 = Gc.stat () in
    let mutable acc = F.of_float 0.0 in
    for i = 0 to iters - 1 do
      let e = F.of_float (1.0 +. (0.02 *. Float.of_int i)) in
      ignore (Mf2_resonance.eval_prepared_into_arr scratch psec e out_prep ~offset:0);
      acc <- F.add acc (F.of_float out_prep.(0))
    done;
    ignore (Sys.opaque_identity (F.to_float acc));
    let s1 = Gc.stat () in
    let d = s1.minor_words -. s0.minor_words in
    Alcotest.(check bool)
      (Printf.sprintf "prepared %s allocates 0 minor words (got %.0f)" label d)
      true
      (d <= 64.0)
  in
  check_case "SLBW" (load_fixture "mf2_slbw_single.endf");
  check_case "MLBW" (load_fixture "mf2_mlbw_two.endf");
  check_case "RM_fixture" (load_fixture "mf2_rm_two.endf");
  check_case "RM_dim1" (make_rm_sec ~zai:(make_zai 92 238) ~gfa:0.0 ~gfb:0.0);
  check_case "RM_dim2" (make_rm_sec ~zai:(make_zai 92 235) ~gfa:0.08 ~gfb:0.0);
  check_case "RM_dim3" (make_rm_sec ~zai:(make_zai 94 239) ~gfa:0.08 ~gfb:0.05);
  check_case "RML" (load_fixture "mf2_rml_single.endf")
;;

let test_parallel_reconr_and_broadr_bit_identity () =
  let zai =
    match Nuclide_id.make ~z:92 ~a:238 ~isomer:0 with
    | Ok id -> id
    | Error e -> Alcotest.fail (Atome_error.Nuclide_id.to_string e)
  in
  let awri = 236.0058 in
  let res_s =
    Array.init 25 (fun i ->
      { Mf2_resonance.er_ev = Units.ev (6.67 +. (float_of_int i *. 18.0))
      ; aj = 0.5
      ; gn_ev = 1.5e-3 +. (float_of_int (i mod 5) *. 3e-4)
      ; gg_ev = 2.3e-2
      ; gfa_ev = 0.0
      ; gfb_ev = 0.0
      })
  in
  let res_p =
    Array.init 20 (fun i ->
      { Mf2_resonance.er_ev = Units.ev (10.2 +. (float_of_int i *. 20.0))
      ; aj = (if i mod 2 = 0 then 0.5 else 1.5)
      ; gn_ev = 3.0e-5 +. (float_of_int (i mod 3) *. 2e-5)
      ; gg_ev = 2.3e-2
      ; gfa_ev = 0.0
      ; gfb_ev = 0.0
      })
  in
  let sec : Mf2_resonance.mf2_section =
    { zai
    ; awr = awri
    ; abn = 1.0
    ; resolved =
        [| { e_lo_ev = Units.ev 1.0
           ; e_hi_ev = Units.ev 500.0
           ; formalism = Mf2_resonance.Reich_moore
           ; naps = 1
           ; spin = 0.0
           ; ap_1e12cm = 0.948
           ; ap_tab = None
           ; l_waves =
               [| { l = 0
                  ; awri
                  ; qx_ev = 0.0
                  ; apl_1e12cm = 0.948
                  ; resonances_bw = [||]
                  ; resonances_rm = res_s
                  }
                ; { l = 1
                  ; awri
                  ; qx_ev = 0.0
                  ; apl_1e12cm = 0.948
                  ; resonances_bw = [||]
                  ; resonances_rm = res_p
                  }
               |]
           ; rml = None
           }
        |]
    ; unresolved = [||]
    }
  in
  let check_arr_exact label a b =
    Alcotest.(check int) (label ^ " length") (Array.length a) (Array.length b);
    for i = 0 to Array.length a - 1 do
      if not (Int64.equal (Int64.bits_of_float a.(i)) (Int64.bits_of_float b.(i)))
      then
        Alcotest.fail
          (Printf.sprintf "%s mismatch at %d: %.17g vs %.17g" label i a.(i) b.(i))
    done
  in
  let check_nuc_exact
    label
    (a : Reconr.reconstructed_nuclide)
    (b : Reconr.reconstructed_nuclide)
    =
    check_arr_exact
      (label ^ ".energies")
      a.total.grid.energies_ev
      b.total.grid.energies_ev;
    check_arr_exact (label ^ ".total") a.total.grid.sigma_b b.total.grid.sigma_b;
    check_arr_exact (label ^ ".elastic") a.elastic.sigma_b b.elastic.sigma_b;
    check_arr_exact (label ^ ".capture") a.capture.sigma_b b.capture.sigma_b;
    check_arr_exact (label ^ ".fission") a.fission.sigma_b b.fission.sigma_b;
    check_arr_exact (label ^ ".other") a.other.sigma_b b.other.sigma_b;
    Alcotest.(check int)
      (label ^ ".splits")
      a.total.n_intervals_split
      b.total.n_intervals_split;
    Alcotest.(check bool)
      (label ^ ".max_rel")
      true
      (Int64.equal
         (Int64.bits_of_float a.total.max_rel_error)
         (Int64.bits_of_float b.total.max_rel_error))
  in
  let cfg_r =
    { Njoy_pipeline.err = 0.005; err_floor_b = 1e-8; temp_k = Units.kelvin 0.0 }
  in
  let r1, r4 =
    match
      ( Reconr.reconstruct_resolved_par ~domains:1 ~mf2:(Some sec) ~mf3:[] ~cfg:cfg_r
      , Reconr.reconstruct_resolved_par ~domains:4 ~mf2:(Some sec) ~mf3:[] ~cfg:cfg_r )
    with
    | Ok a, Ok b -> a, b
    | Error e, _ | _, Error e -> Alcotest.fail (Atome_error.Reconr.to_string e)
  in
  Alcotest.(check bool)
    "reconr grid >= 64 knots"
    true
    (Array.length r1.total.grid.energies_ev >= 64);
  check_nuc_exact "reconr_1_vs_4" r1 r4;
  let cfg_b =
    { Njoy_pipeline.err = 0.005
    ; emax_ev = Units.ev 500.0
    ; temps_k = [| Units.kelvin 300.0 |]
    }
  in
  let b1, b4 =
    match
      ( Broadr.broaden_nuclide_par
          ~domains:1
          ~awr:awri
          ~t_ref_k:0.0
          ~t_target_k:300.0
          ~cfg:cfg_b
          r1
      , Broadr.broaden_nuclide_par
          ~domains:4
          ~awr:awri
          ~t_ref_k:0.0
          ~t_target_k:300.0
          ~cfg:cfg_b
          r1 )
    with
    | Ok a, Ok b -> a, b
    | Error e, _ | _, Error e -> Alcotest.fail (Atome_error.Broadr.to_string e)
  in
  check_nuc_exact "broadr_1_vs_4" b1 b4
;;

let suite =
  [ Alcotest.test_case "broadr_inv_v_and_constant" `Quick test_broadr_inv_v_and_constant
  ; Alcotest.test_case
      "broadr_resonance_and_semigroup"
      `Quick
      test_broadr_resonance_and_semigroup
  ; Alcotest.test_case "purr_splitmix64_and_tables" `Quick test_purr_splitmix64_and_tables
  ; Alcotest.test_case "zero_alloc_unboxed_kernels" `Quick test_zero_alloc_unboxed_kernels
  ; Alcotest.test_case
      "prepared_mf2_parity_and_zero_alloc"
      `Quick
      test_prepared_mf2_parity_and_zero_alloc
  ; Alcotest.test_case
      "parallel_reconr_and_broadr_bit_identity"
      `Quick
      test_parallel_reconr_and_broadr_bit_identity
  ]
;;
