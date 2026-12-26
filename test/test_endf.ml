(* SPDX-License-Identifier: MIT *)

(** Unit and property tests bounded to [Atome_endf]:
    - [Endf_record] (float fast path vs reference, in-place [read_cards], SoA [read_tape])
    - [Mf1_mt458] (prompt and decay fission energy release)
    - [Mf8_mt457] (radioactive decay modes, RTYP digit chains, SF decay constants)
    - [Mf8_mt454_459] (independent/cumulative fission product yields) *)

open Atome_units
open Atome_endf

(* - internal helpers section - *)

(* ENDF/Fortran float fields: optional sign, digits with an optional '.', and an exponent
   written e/E/d/D or as a bare sign (1.234567+5), padded with blanks; ~1 in 8 fields
   injects an invalid character so fallback and error paths are also covered. *)
let gen_endf_float_field =
  let open QCheck.Gen in
  let digits lo hi = string_size ~gen:(char_range '0' '9') (int_range lo hi) in
  let* sign = oneof_list [ ""; "-"; "+" ] in
  let* int_part = digits 0 4 in
  let* frac = option (digits 0 16) in
  let* exp =
    oneof
      [ return ""
      ; map2 (fun s d -> s ^ d) (oneof_list [ "+"; "-" ]) (digits 1 3)
      ; map3
          (fun m s d -> m ^ s ^ d)
          (oneof_list [ "e"; "E"; "d"; "D" ])
          (oneof_list [ ""; "+"; "-" ])
          (digits 0 3)
      ]
  in
  let core =
    sign
    ^ int_part
    ^ (match frac with
       | None -> ""
       | Some f -> "." ^ f)
    ^ exp
  in
  let* core =
    oneof_weighted
      [ 7, return core
      ; ( 1
        , map2
            (fun pos c ->
              let k = if core = "" then 0 else pos mod (String.length core + 1) in
              String.sub core 0 k
              ^ String.make 1 c
              ^ String.sub core k (String.length core - k))
            nat
            (oneof_list [ ' '; '.'; 'x'; '_'; '\t'; '+'; 'e' ]) )
      ]
  in
  let* left = int_range 0 4 in
  let* right = int_range 0 2 in
  return (String.make left ' ' ^ core ^ String.make right ' ')
;;

(* -------------------------------------------------------------------------- *)
(* - tests section - *)
(* -------------------------------------------------------------------------- *)

(** Fast float path must match [parse_endf_float_reference] bit-for-bit on IEEE 754
    binary64 representation and produce identical error strings on malformed inputs. *)
let qcheck_endf_float_fast_path_matches_reference =
  QCheck.Test.make
    ~count:5000
    ~name:"parse_endf_float fast path = float_of_string reference (bitwise, same errors)"
    (QCheck.make ~print:(Printf.sprintf "%S") gen_endf_float_field)
    (fun raw ->
      match
        Endf_record.parse_endf_float raw, Endf_record.parse_endf_float_reference raw
      with
      | Ok a, Ok b -> Int64.equal (Int64.bits_of_float a) (Int64.bits_of_float b)
      | Error a, Error b -> a = b
      | _ -> false)
;;

(** [parse_endf_float_into] writes the same bits to slot [k] without disturbing adjacent
    slots or mutating on error. *)
let qcheck_endf_float_store_matches_parse =
  QCheck.Test.make
    ~count:3000
    ~name:"parse_endf_float_into stores exactly parse_endf_float's bits"
    (QCheck.make ~print:(Printf.sprintf "%S") gen_endf_float_field)
    (fun raw ->
      let dst = [| Float.nan; 7.0 |] in
      match
        Endf_record.parse_endf_float_into raw dst 1, Endf_record.parse_endf_float raw
      with
      | None, Ok v ->
        Int64.equal (Int64.bits_of_float dst.(1)) (Int64.bits_of_float v)
        && Float.is_nan dst.(0)
      | Some a, Error b -> a = b && Float.equal dst.(1) 7.0
      | _ -> false)
;;

(* Synthetic ENDF tapes mixing 80-column cards (some with CR), short cards, blank lines,
   and cards with junk MAT/MF/MT columns to test edge compatibility across parsers. *)
let gen_endf_tape =
  let open QCheck.Gen in
  let printable = char_range ' ' '~' in
  let num w =
    map
      (fun v -> Printf.sprintf "%*d" w v)
      (int_range 0 (int_of_float (10. ** float_of_int w) - 1))
  in
  let card =
    let* body = string_size ~gen:printable (return 66) in
    let* mat = oneof_weighted [ 9, num 4; 1, string_size ~gen:printable (return 4) ] in
    let* mf = num 2 in
    let* mt = num 3 in
    let* seq = num 5 in
    let* cr = oneof_weighted [ 4, return ""; 1, return "\r" ] in
    return (body ^ mat ^ mf ^ mt ^ seq ^ cr)
  in
  let line =
    oneof_weighted
      [ 8, card
      ; 1, string_size ~gen:printable (int_range 0 79)
      ; 1, string_size ~gen:(oneof_list [ ' '; '\t'; '\r' ]) (int_range 0 6)
      ]
  in
  let* lines = list_size (int_range 0 25) line in
  let* trailing = bool in
  return (String.concat "\n" lines ^ if trailing then "\n" else "")
;;

let reference_read_cards text =
  let rec loop acc = function
    | [] -> Ok (Array.of_list (List.rev acc))
    | line :: rest ->
      if String.trim line = ""
      then loop acc rest
      else (
        match Endf_record.parse_card line with
        | Ok c -> loop (c :: acc) rest
        | Error _ as e -> e)
  in
  loop [] (String.split_on_char '\n' text)
;;

(** Verifies [read_cards] equals splitting lines and calling [parse_card]. *)
let qcheck_read_cards_matches_line_reference =
  QCheck.Test.make
    ~count:2000
    ~name:"in-place read_cards = split-lines parse_card reference"
    (QCheck.make ~print:(Printf.sprintf "%S") gen_endf_tape)
    (fun text -> Endf_record.read_cards text = reference_read_cards text)
;;

(** Verifies [read_tape] + [parse_cont_tape] matches [read_cards] + [parse_cont] across
    both valid cards and malformed MAT/MF/MT errors. *)
let qcheck_read_tape_matches_read_cards =
  QCheck.Test.make
    ~count:2000
    ~name:"SoA read_tape + parse_cont_tape = read_cards + parse_cont"
    (QCheck.make ~print:(Printf.sprintf "%S") gen_endf_tape)
    (fun text ->
      match Endf_record.read_cards text, Endf_record.read_tape text with
      | Error e1, Error e2 -> e1 = e2
      | Ok cards, Ok tape ->
        let n = Array.length cards in
        n = Endf_record.tape_length tape
        &&
        let mutable ok = true in
        for i = 0 to n - 1 do
          if ok
          then
            if cards.(i).mat <> tape.mat.(i)
               || cards.(i).mf <> tape.mf.(i)
               || cards.(i).mt <> tape.mt.(i)
               || Endf_record.parse_cont cards.(i) <> Endf_record.parse_cont_tape tape i
            then ok <- false
        done;
        ok
      | _ -> false)
;;

(** Verifies ENDF float exponent shorthands and MF1/MT458 prompt/decay kappa sums
    (specifically, delayed neutron energy E_nd goes to [kappa_decay]). *)
let test_endf_float_and_mf1_458 () =
  let check_flt raw expected =
    match Endf_record.parse_endf_float raw with
    | Error err -> Alcotest.fail (Atome_error.Endf_record.to_string err)
    | Ok v -> Alcotest.(check (float 1e-12)) raw expected v
  in
  check_flt " 1.234567+5" 1.234567e5;
  check_flt "-3.14159-10" (-3.14159e-10);
  check_flt "           " 0.0;
  match Mf1_mt458.parse_file (Test_support.find_fixture "u235_mf1_458.endf") with
  | Error err -> Alcotest.fail (Atome_error.Mf1_mt458.to_string err)
  | Ok [ fe ] ->
    Alcotest.(check int) "U235 ZAI" 922350 (Nuclide_id.to_int fe.zai);
    (* E_nd (7.0e3 eV) is delayed-neutron energy, counted in kappa_decay *)
    let expected_prompt = 169.127e6 +. 4.79e6 +. 6.60e6 in
    let expected_decay = 7.0e3 +. 6.50e6 +. 6.33e6 in
    Alcotest.(check (float 1.0))
      "kappa_prompt eV (no Enu, no End)"
      expected_prompt
      (Units.to_float fe.kappa_prompt);
    Alcotest.(check (float 1.0))
      "kappa_decay eV (includes End)"
      expected_decay
      (Units.to_float fe.kappa_decay)
  | Ok _ -> Alcotest.fail "expected exactly 1 MF1/MT458 record"
;;

(** Verifies MF8/MT457 decay modes & branching normalization, MF8/MT454/459 independent vs
    cumulative fission product yields, RTYP=10 rejection, and MF1/MT451 LISO isomer
    lookup. *)
let test_mf8_decay_and_yields () =
  (match Mf8_mt457.parse_file (Test_support.find_fixture "pu239_mf8_457.endf") with
   | Error err -> Alcotest.fail (Atome_error.Mf8_mt457.to_string err)
   | Ok [ pu239; am242m ] ->
     Alcotest.(check int) "Pu239 ZAI" 942390 (Nuclide_id.to_int pu239.zai);
     Alcotest.(check bool)
       "Pu239 SF lambda > 0"
       true
       (Units.to_float pu239.lambda_sf > 0.0);
     Alcotest.(check int) "Am242m ZAI" 952421 (Nuclide_id.to_int am242m.zai);
     Alcotest.(check int) "Am242m 2 modes" 2 (Array.length am242m.modes);
     let br_sum =
       Array.fold_left (fun a m -> a +. m.Mf8_mt457.branching_ratio) 0.0 am242m.modes
     in
     Alcotest.(check (float 1e-10)) "Am242m BR sum = 1" 1.0 br_sum
   | Ok _ -> Alcotest.fail "expected 2 MF8/MT457 records");
  (match
     ( Mf8_mt454_459.parse_file
         ~target_mt:454
         (Test_support.find_fixture "u235_mf8_454_459.endf")
     , Mf8_mt454_459.parse_file
         ~target_mt:459
         (Test_support.find_fixture "u235_mf8_454_459.endf") )
   with
   | Ok [ indep ], Ok [ cum ] ->
     Alcotest.(check int)
       "U235 2 yield energies"
       2
       (Array.length indep.incident_energies_ev);
     Alcotest.(check int) "U235 3 FP products" 3 (Array.length indep.product_zais);
     Alcotest.(check int) "I135 ZAI" 531350 cum.product_zais.(0);
     Alcotest.(check int) "Xe135 ZAI" 541350 cum.product_zais.(1);
     Alcotest.(check bool)
       "cum >= indep for Xe135"
       true
       (cum.yields.(1) > indep.yields.(1))
   | Error err, _ | _, Error err ->
     Alcotest.fail (Atome_error.Mf8_mt454_459.to_string err)
   | Ok _, Ok _ -> Alcotest.fail "unexpected yield table count");
  (match Mf8_mt457.classify_rtyp ~z:35 ~a:87 ~rtyp:10.0 ~rfs:0 with
   | Error (Atome_error.Mf8_mt457.Unsupported_primary_code { code = 10; _ }) -> ()
   | _ -> Alcotest.fail "RTYP=10.0 must be rejected with Unsupported_primary_code");
  let am242m_cards =
    [| { Endf_record.f1 = " 9.524200+4"
       ; f2 = " 2.400000+2"
       ; f3 = "          0"
       ; f4 = "          0"
       ; f5 = "          0"
       ; f6 = "          0"
       ; mat = 9547
       ; mf = 1
       ; mt = 451
       }
     ; { Endf_record.f1 = " 0.000000+0"
       ; f2 = " 0.000000+0"
       ; f3 = "          0"
       ; f4 = "          1"
       ; f5 = "          0"
       ; f6 = "          0"
       ; mat = 9547
       ; mf = 1
       ; mt = 451
       }
     ; { Endf_record.f1 = " 9.524200+4"
       ; f2 = " 2.400000+2"
       ; f3 = "          0"
       ; f4 = "          0"
       ; f5 = "          0"
       ; f6 = "          0"
       ; mat = 9547
       ; mf = 1
       ; mt = 458
       }
     ; { Endf_record.f1 = " 0.000000+0"
       ; f2 = " 0.000000+0"
       ; f3 = "          0"
       ; f4 = "          0"
       ; f5 = "         18"
       ; f6 = "          0"
       ; mat = 9547
       ; mf = 1
       ; mt = 458
       }
     ; { Endf_record.f1 = " 1.700000+8"
       ; f2 = " 0.000000+0"
       ; f3 = " 1.000000+6"
       ; f4 = " 0.000000+0"
       ; f5 = " 5.000000+5"
       ; f6 = " 0.000000+0"
       ; mat = 9547
       ; mf = 1
       ; mt = 458
       }
     ; { Endf_record.f1 = " 7.000000+6"
       ; f2 = " 0.000000+0"
       ; f3 = " 6.000000+6"
       ; f4 = " 0.000000+0"
       ; f5 = " 6.000000+6"
       ; f6 = " 0.000000+0"
       ; mat = 9547
       ; mf = 1
       ; mt = 458
       }
     ; { Endf_record.f1 = " 8.000000+6"
       ; f2 = " 0.000000+0"
       ; f3 = " 1.970000+8"
       ; f4 = " 0.000000+0"
       ; f5 = " 2.050000+8"
       ; f6 = " 0.000000+0"
       ; mat = 9547
       ; mf = 1
       ; mt = 458
       }
    |]
  in
  match Mf1_mt458.parse_cards am242m_cards with
  | Ok [ fe ] ->
    Alcotest.(check int) "MF1/MT458 LISO=1 Am-242m ZAI" 952421 (Nuclide_id.to_int fe.zai)
  | _ -> Alcotest.fail "MF1/MT458 LISO=1 test failed"
;;

(** Hostile-input robustness test: arbitrary raw bytes (including NUL, control bytes, and
    truncated lines) must never trigger uncaught exceptions in any [Endf_record] parser. *)
let qcheck_endf_arbitrary_bytes_no_crash =
  QCheck.Test.make
    ~count:2000
    ~name:"Endf_record parsers never crash on arbitrary bytes"
    (QCheck.make
       ~print:(Printf.sprintf "%S")
       QCheck.Gen.(string_size ~gen:char (int_range 0 256)))
    (fun raw ->
      let check_res = function
        | Ok _ | Error _ -> true
      in
      check_res (Endf_record.parse_endf_float raw)
      && check_res (Endf_record.parse_endf_int raw)
      && check_res (Endf_record.parse_card raw)
      && check_res (Endf_record.read_cards raw)
      && check_res (Endf_record.read_tape raw))
;;

(* - Endf_tab, Mf2_resonance, and Reconr tests section - *)

(** TAB1 interpolation laws: exact knot recovery and midpoint values for INT=1..5. *)
let test_endf_tab_interpolation () =
  let open Endf_tab in
  (* Build a synthetic TAB1 with known values *)
  let x = [| 1.0; 2.0; 4.0; 8.0 |] in
  let y = [| 10.0; 20.0; 40.0; 80.0 |] in
  let regions = [| { nbt = 2; law = Lin_lin }; { nbt = 4; law = Log_log } |] in
  let tab = { c1 = 0.0; c2 = 0.0; l1 = 0; l2 = 0; regions; x; y } in
  (* Exact knot recovery *)
  (match eval_tab1 tab 1.0 with
   | Ok v -> Alcotest.(check (float 1e-12)) "knot x=1" 10.0 v
   | Error e -> Alcotest.fail (Atome_error.Endf_tab.to_string e));
  (match eval_tab1 tab 4.0 with
   | Ok v -> Alcotest.(check (float 1e-12)) "knot x=4" 40.0 v
   | Error e -> Alcotest.fail (Atome_error.Endf_tab.to_string e));
  (* Lin_lin midpoint: x=1.5 between (1,10) and (2,20) -> 15 *)
  (match eval_tab1 tab 1.5 with
   | Ok v -> Alcotest.(check (float 1e-12)) "lin-lin mid" 15.0 v
   | Error e -> Alcotest.fail (Atome_error.Endf_tab.to_string e));
  (* Log_log midpoint: x=2*sqrt(2) between (2,20) and (4,40) -> 20*sqrt(2) *)
  let x_mid = 2.0 *. sqrt 2.0 in
  let expected = 20.0 *. sqrt 2.0 in
  (match eval_tab1 tab x_mid with
   | Ok v -> Alcotest.(check (float 1e-10)) "log-log mid" expected v
   | Error e -> Alcotest.fail (Atome_error.Endf_tab.to_string e));
  (* Out of range *)
  (match eval_tab1 tab 0.5 with
   | Error _ -> ()
   | Ok _ -> Alcotest.fail "expected out-of-range error");
  ()
;;

(** Channel kinematics: P_l, S_l, phi_l for l=0,1,2 at a known rho. *)
let test_mf2_channel_kinematics () =
  let open Mf2_resonance in
  let r = 0.5 in
  (* P_0 = rho *)
  (match penetrability 0 r with
   | Ok p -> Alcotest.(check (float 1e-12)) "P_0" r p
   | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e));
  (* P_1 = rho^3 / (1 + rho^2) *)
  let expected_p1 = r *. r *. r /. (1.0 +. (r *. r)) in
  (match penetrability 1 r with
   | Ok p -> Alcotest.(check (float 1e-12)) "P_1" expected_p1 p
   | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e));
  (* S_0 = 0 *)
  (match shift_factor 0 r with
   | Ok s -> Alcotest.(check (float 1e-12)) "S_0" 0.0 s
   | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e));
  (* S_1 = -1 / (1 + rho^2) *)
  let expected_s1 = -1.0 /. (1.0 +. (r *. r)) in
  (match shift_factor 1 r with
   | Ok s -> Alcotest.(check (float 1e-12)) "S_1" expected_s1 s
   | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e));
  (* phi_0 = rho *)
  (match phase_shift 0 r with
   | Ok phi -> Alcotest.(check (float 1e-12)) "phi_0" r phi
   | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e));
  (* phi_1 = rho - atan(rho) *)
  let expected_phi1 = r -. atan r in
  (match phase_shift 1 r with
   | Ok phi -> Alcotest.(check (float 1e-12)) "phi_1" expected_phi1 phi
   | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e));
  (* Higher orbital angular momentum l = 3 and l = 4 match closed-form ENDF-6 recurrence *)
  (match penetrability 3 r, shift_factor 3 r, phase_shift 3 r with
   | Ok p3, Ok s3, Ok phi3 ->
     let r2 = r *. r in
     let p2 = r *. r2 *. r2 /. (9.0 +. (3.0 *. r2) +. (r2 *. r2)) in
     let s2 = -.(18.0 +. (3.0 *. r2)) /. (9.0 +. (3.0 *. r2) +. (r2 *. r2)) in
     let lm_s = 3.0 -. s2 in
     let den = (lm_s *. lm_s) +. (p2 *. p2) in
     let exp_p3 = r2 *. p2 /. den in
     let exp_s3 = (r2 *. lm_s /. den) -. 3.0 in
     let exp_phi3 = r -. atan2 (3.0 *. r) (3.0 -. r2) -. atan2 p2 lm_s in
     Alcotest.(check (float 1e-12)) "P_3" exp_p3 p3;
     Alcotest.(check (float 1e-12)) "S_3" exp_s3 s3;
     Alcotest.(check (float 1e-12)) "phi_3" exp_phi3 phi3
   | _ -> Alcotest.fail "l=3 kinematics should succeed");
  (match penetrability 4 r, shift_factor 4 r, phase_shift 4 r with
   | Ok p4, Ok s4, Ok phi4 ->
     Alcotest.(check bool) "P_4 > 0" true (p4 > 0.0 && Float.is_finite p4);
     Alcotest.(check bool) "S_4 finite" true (Float.is_finite s4);
     Alcotest.(check bool) "phi_4 finite" true (Float.is_finite phi4)
   | _ -> Alcotest.fail "l=4 kinematics should succeed");
  (* Unsupported negative l *)
  (match penetrability (-1) r with
   | Error _ -> ()
   | Ok _ -> Alcotest.fail "expected unsupported-l error");
  ()
;;

(** SLBW single s-wave resonance: analytic peak value, potential scattering asymptote, and
    asymmetric wing (interference term). *)
let test_mf2_slbw_resonance () =
  let open Mf2_resonance in
  let open Atome_units in
  let awri = 238.0 in
  let spin = 0.0 in
  let er_ev = 100.0 in
  let gn_ev = 0.01 in
  let gg_ev = 0.02 in
  let gt_ev = gn_ev +. gg_ev in
  let res : bw_resonance =
    { er_ev = Units.ev er_ev; aj = 0.5; gt_ev; gn_ev; gg_ev; gf_ev = 0.0 }
  in
  let lw : l_wave =
    { l = 0
    ; awri
    ; qx_ev = 0.0
    ; apl_1e12cm = 0.0
    ; resonances_bw = [| res |]
    ; resonances_rm = [||]
    }
  in
  let rr : resolved_range =
    { e_lo_ev = Units.ev 1.0
    ; e_hi_ev = Units.ev 1000.0
    ; formalism = Slbw
    ; naps = 0
    ; spin
    ; ap_1e12cm = 0.0
    ; ap_tab = None
    ; l_waves = [| lw |]
    ; rml = None
    }
  in
  let zai =
    match Nuclide_id.make ~z:92 ~a:238 ~isomer:0 with
    | Ok z -> z
    | Error e -> Alcotest.fail (Atome_error.Nuclide_id.to_string e)
  in
  let sec : mf2_section =
    { zai; awr = 238.0; abn = 1.0; resolved = [| rr |]; unresolved = [||] }
  in
  (* --- Analytic capture peak at E = E_r --- For l=0, S_0=0 so E'_r = E_r. At E=E_r:
     diff=0, gn_e=gn_ev, gt_e=gt_ev. sigma_cap(E_r) = (pi/k^2) * g_J * 4 * Gn * Gg / Gt^2
     With aj=0.5, spin=0: g_J = (2*0.5+1)/(2*(2*0+1)) = 1.0 *)
  let k_er = wave_number awri er_ev in
  let pi = 4.0 *. atan 1.0 in
  let g_j = spin_factor 0.5 spin in
  let expected_cap_peak =
    pi /. (k_er *. k_er) *. g_j *. (4.0 *. gn_ev *. gg_ev) /. (gt_ev *. gt_ev)
  in
  (match eval_section sec er_ev with
   | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e)
   | Ok (_s_el, s_cap, _s_fis) ->
     Alcotest.(check (float 1e-6)) "capture analytic peak" expected_cap_peak s_cap);
  (* --- Potential scattering at off-resonance energy --- At E=500 eV (far from E_r=100
     eV, Γ=0.03 eV), the resonant tail is negligible and k*a << 1, so sin(phi_0) ≈ phi_0 =
     k*a and sigma_pot = (2l+1)*(4*pi/k^2)*sin^2(phi_0) ≈ 4*pi*a^2. Default radius: a =
     0.123*AWRI^(1/3) + 0.08 *)
  let a_default = default_scattering_radius awri in
  let expected_pot = 4.0 *. pi *. a_default *. a_default in
  (match eval_section sec 500.0 with
   | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e)
   | Ok (s_el, _s_cap, _s_fis) ->
     Alcotest.(check (float 0.5)) "potential scattering off-resonance" expected_pot s_el);
  (* --- Asymmetric wing: interference term breaks E_r symmetry --- The term
     +2*Gn*(E-E'_r)*sin(2*phi) is odd in (E-E'_r), so sigma_el(E_r + d) !=
     sigma_el(E_r - d) for d != 0. *)
  let d = 0.5 *. gt_ev in
  (match eval_section sec (er_ev +. d), eval_section sec (er_ev -. d) with
   | Ok (s_el_plus, _, _), Ok (s_el_minus, _, _) ->
     Alcotest.(check bool)
       "asymmetric wing (interference)"
       true
       (abs_float (s_el_plus -. s_el_minus) > 1e-6)
   | Error e, _ | _, Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e));
  ()
;;

(** RECONR adaptive linearization: a smooth function should converge with few splits. *)
let test_reconr_linearize () =
  let open Reconr in
  (* Exact function: sigma(E) = 10 + 5*sin(E/100) on [0, 1000] *)
  let exact_fn (e : float) : (float, Atome_error.Reconr.t) result =
    Ok (10.0 +. (5.0 *. sin (e /. 100.0)))
  in
  let init_knots = [| 0.0; 500.0; 1000.0 |] in
  match adaptive_linearize exact_fn 0.0 1000.0 init_knots 0.001 1e-10 with
  | Error e -> Alcotest.fail (Atome_error.Reconr.to_string e)
  | Ok result ->
    let grid = result.Reconr.grid in
    let n = Array.length grid.energies_ev in
    Alcotest.(check bool) "grid has knots" true (n >= 3);
    Alcotest.(check bool)
      "strictly ascending"
      true
      (Array.for_all
         (fun i -> i = 0 || grid.energies_ev.(i) > grid.energies_ev.(i - 1))
         (Array.init n (fun i -> i)));
    (* Verify linearization error at midpoints *)
    let rec check_midpoints i =
      if i >= n - 1
      then ()
      else (
        let e0 = grid.energies_ev.(i) in
        let e1 = grid.energies_ev.(i + 1) in
        let mid = 0.5 *. (e0 +. e1) in
        let s_lin = eval_linear grid mid in
        (match exact_fn mid with
         | Error e -> Alcotest.fail (Atome_error.Reconr.to_string e)
         | Ok s_exact ->
           let abs_err = abs_float (s_exact -. s_lin) in
           let tol = (0.001 *. abs_float s_exact) +. 1e-10 in
           Alcotest.(check bool) "midpoint within tolerance" true (abs_err <= tol));
        check_midpoints (i + 1))
    in
    check_midpoints 0;
    ()
;;

(* - fixture-based parser tests section - *)

(** Parse the synthetic MF=3 fixture and verify the cross-section curve. *)
let test_mf3_fixture_parse () =
  let path = Test_support.find_fixture "mf3_elastic.endf" in
  match Mf3_xs.parse_file path with
  | Error e -> Alcotest.fail (Atome_error.Endf_tab.to_string e)
  | Ok sections ->
    Alcotest.(check int) "one MF=3 section" 1 (List.length sections);
    let sec =
      match sections with
      | [ s ] -> s
      | _ -> Alcotest.fail "expected exactly one MF=3 section"
    in
    Alcotest.(check int) "MT=2 (elastic)" 2 sec.mt;
    (* Evaluate at known knots *)
    (match Mf3_xs.eval_section sec 1.0 with
     | Ok v -> Alcotest.(check (float 1e-6)) "sigma at 1 eV" 10.0 v
     | Error e -> Alcotest.fail (Atome_error.Endf_tab.to_string e));
    (match Mf3_xs.eval_section sec 100.0 with
     | Ok v -> Alcotest.(check (float 1e-6)) "sigma at 100 eV" 5.0 v
     | Error e -> Alcotest.fail (Atome_error.Endf_tab.to_string e));
    (* Interpolated midpoint: lin-lin between (10,8) and (100,5) at 55 -> 6.5 *)
    (match Mf3_xs.eval_section sec 55.0 with
     | Ok v -> Alcotest.(check (float 1e-6)) "sigma at 55 eV (interp)" 6.5 v
     | Error e -> Alcotest.fail (Atome_error.Endf_tab.to_string e));
    ()
;;

(** Parse the synthetic MF=2/MT=151 fixture and verify resonance parameters. *)
let test_mf2_fixture_parse () =
  let path = Test_support.find_fixture "mf2_slbw_single.endf" in
  match Mf2_resonance.parse_file path with
  | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e)
  | Ok sections ->
    Alcotest.(check int) "one MF=2 section" 1 (List.length sections);
    let sec =
      match sections with
      | [ s ] -> s
      | _ -> Alcotest.fail "expected exactly one MF=2 section"
    in
    Alcotest.(check int) "one resolved range" 1 (Array.length sec.resolved);
    Alcotest.(check (float 1e-6)) "AWR from section HEAD" 237.0 sec.awr;
    Alcotest.(check (float 1e-6)) "ABN from isotope CONT" 1.0 sec.abn;
    let rr = sec.resolved.(0) in
    Alcotest.(check int)
      "formalism is SLBW"
      0
      (match rr.formalism with
       | Mf2_resonance.Slbw -> 0
       | _ -> 1);
    Alcotest.(check int) "one l-wave" 1 (Array.length rr.l_waves);
    let lw = rr.l_waves.(0) in
    Alcotest.(check int) "l=0" 0 lw.l;
    Alcotest.(check int) "one resonance" 1 (Array.length lw.resonances_bw);
    let res = lw.resonances_bw.(0) in
    Alcotest.(check (float 1e-6)) "ER=100 eV" 100.0 (Atome_units.Units.to_float res.er_ev);
    Alcotest.(check (float 1e-6)) "GN=0.01" 0.01 res.gn_ev;
    Alcotest.(check (float 1e-6)) "GG=0.02" 0.02 res.gg_ev;
    (* Evaluate at resonance peak — should be non-zero *)
    (match Mf2_resonance.eval_section sec 100.0 with
     | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e)
     | Ok (s_el, s_cap, _s_fis) ->
       Alcotest.(check bool) "elastic positive at peak" true (s_el > 0.0);
       Alcotest.(check bool) "capture positive at peak" true (s_cap > 0.0));
    ()
;;

(** Parse and evaluate the synthetic TAB2 fixture. *)
let test_tab2_fixture_parse () =
  let path = Test_support.find_fixture "tab2_two_child.endf" in
  let text = Endf_record.read_file_string path in
  match Endf_record.read_tape text with
  | Error e -> Alcotest.fail (Atome_error.Endf_record.to_string e)
  | Ok tape ->
    (match Endf_tab.parse_tab2_tape tape 0 with
     | Error e -> Alcotest.fail (Atome_error.Endf_tab.to_string e)
     | Ok (tab2, _next_idx) ->
       Alcotest.(check int) "two z values" 2 (Array.length tab2.z);
       Alcotest.(check int) "two child tables" 2 (Array.length tab2.tables);
       (* At z=300 (first child), x=1.0 -> y=10.0 *)
       (match Endf_tab.eval_tab2 tab2 300.0 1.0 with
        | Ok v -> Alcotest.(check (float 1e-6)) "TAB2(z=300,x=1)" 10.0 v
        | Error e -> Alcotest.fail (Atome_error.Endf_tab.to_string e));
       (* At z=600 (second child), x=1.0 -> y=20.0 *)
       (match Endf_tab.eval_tab2 tab2 600.0 1.0 with
        | Ok v -> Alcotest.(check (float 1e-6)) "TAB2(z=600,x=1)" 20.0 v
        | Error e -> Alcotest.fail (Atome_error.Endf_tab.to_string e));
       (* At z=450 (midpoint, lin-lin), x=1.0 -> y=15.0 *)
       (match Endf_tab.eval_tab2 tab2 450.0 1.0 with
        | Ok v -> Alcotest.(check (float 1e-6)) "TAB2(z=450,x=1) interp" 15.0 v
        | Error e -> Alcotest.fail (Atome_error.Endf_tab.to_string e));
       ())
;;

(* - QCheck property tests section - *)

(** Property: lin-lin interpolation preserves monotonicity. If y is monotonic
    non-decreasing in x, then interpolated values are also monotonic. *)
let qcheck_lin_lin_monotonicity =
  QCheck.Test.make
    ~count:500
    ~name:"lin-lin interpolation preserves monotonicity"
    (QCheck.make
       (let open QCheck.Gen in
        let* n = int_range 2 20 in
        let* xs = list_size (return n) (float_range 0.1 1000.0) in
        let xs = List.sort Float.compare xs |> Array.of_list in
        (* Ensure strictly ascending *)
        let xs =
          Array.init n (fun i ->
            if i = 0 then xs.(0) else max (xs.(i - 1) +. 0.001) xs.(i))
        in
        let* ys = list_size (return n) (float_range 0.0 100.0) in
        let ys = List.sort Float.compare ys |> Array.of_list in
        return (xs, ys)))
    (fun (xs, ys) ->
      let n = Array.length xs in
      if n < 2
      then true
      else (
        let regions = [| { Endf_tab.nbt = n; law = Endf_tab.Lin_lin } |] in
        let tab =
          { Endf_tab.c1 = 0.0; c2 = 0.0; l1 = 0; l2 = 0; regions; x = xs; y = ys }
        in
        (* Check monotonicity at random query points *)
        let num_queries = 20 in
        let rec check_queries i prev_v =
          if i >= num_queries
          then true
          else (
            let frac = float_of_int i /. float_of_int num_queries in
            let q = xs.(0) +. (frac *. (xs.(n - 1) -. xs.(0))) in
            match Endf_tab.eval_tab1 tab q with
            | Error _ -> false
            | Ok v ->
              if i > 0 && v < prev_v -. 1e-10 then false else check_queries (i + 1) v)
        in
        check_queries 0 0.0))
;;

(** Property: adaptive linearization error is bounded by tolerance at midpoints. *)
let qcheck_linearization_bounds =
  QCheck.Test.make
    ~count:200
    ~name:"adaptive linearization midpoint error within tolerance"
    (QCheck.make
       (let open QCheck.Gen in
        let* n = int_range 3 10 in
        let* xs = list_size (return n) (float_range 1.0 1000.0) in
        let xs = List.sort Float.compare xs |> Array.of_list in
        let xs =
          Array.init n (fun i ->
            if i = 0 then max 0.1 xs.(0) else max (xs.(i - 1) +. 0.01) xs.(i))
        in
        let* ys = list_size (return n) (float_range 0.1 100.0) in
        let ys = Array.of_list ys in
        return (xs, ys)))
    (fun (xs, _ys) ->
      let n = Array.length xs in
      if n < 2
      then true
      else (
        (* Use a nonlinear Breit-Wigner curve as the exact function. A Lin_lin TAB1 would
           be tautological: adaptive_linearize would perform 0 splits because the initial
           knots already interpolate the exact function perfectly. *)
        let e_res = 0.5 *. (xs.(0) +. xs.(n - 1)) in
        let gamma = 0.1 *. (xs.(n - 1) -. xs.(0)) in
        let exact_fn (e : float) : (float, Atome_error.Reconr.t) result =
          let d = e -. e_res in
          Ok (gamma *. gamma /. ((d *. d) +. (gamma *. gamma)))
        in
        (* Use only the endpoints as initial knots so the linearizer must actually split
           to resolve the peak. *)
        let init_knots = [| xs.(0); xs.(n - 1) |] in
        let e_lo = xs.(0) in
        let e_hi = xs.(n - 1) in
        match Reconr.adaptive_linearize exact_fn e_lo e_hi init_knots 0.01 1e-10 with
        | Error _ -> false
        | Ok result ->
          let grid = result.Reconr.grid in
          let m = Array.length grid.energies_ev in
          (* Must have split at least once to resolve the peak *)
          if m <= 2
          then false
          else (
            let rec check i =
              if i >= m - 1
              then true
              else (
                let e0 = grid.energies_ev.(i) in
                let e1 = grid.energies_ev.(i + 1) in
                let mid = 0.5 *. (e0 +. e1) in
                let s_lin = Reconr.eval_linear grid mid in
                match exact_fn mid with
                | Error _ -> false
                | Ok s_exact ->
                  let abs_err = abs_float (s_exact -. s_lin) in
                  let tol = (0.01 *. abs_float s_exact) +. 1e-10 in
                  if abs_err > tol *. 1.01 then false else check (i + 1))
            in
            check 0)))
;;

(* - resonance physics and MLBW tests section - *)

(** Verify all 5 ENDF-6 INT laws, exact knot recovery (incl. y0=0.0 under log laws), NaN
    rejection in eval_tab1/eval_tab2, and non-ascending TAB2 z rejection. *)
let test_endf_tab_all_five_laws () =
  let open Endf_tab in
  let mk_tab law x y =
    let n = Array.length x in
    { c1 = 0.0; c2 = 0.0; l1 = 0; l2 = 0; regions = [| { nbt = n; law } |]; x; y }
  in
  let check_ok label expected = function
    | Ok v -> Alcotest.(check (float 1e-10)) label expected v
    | Error e -> Alcotest.failf "%s: %s" label (Atome_error.Endf_tab.to_string e)
  in
  let t_hist = mk_tab Histogram [| 1.0; 5.0 |] [| 10.0; 20.0 |] in
  check_ok "INT=1 hist mid" 10.0 (eval_tab1 t_hist 3.0);
  let t_lin = mk_tab Lin_lin [| 1.0; 5.0 |] [| 10.0; 30.0 |] in
  check_ok "INT=2 lin-lin mid" 20.0 (eval_tab1 t_lin 3.0);
  let t_linlog = mk_tab Lin_log [| 1.0; 100.0 |] [| 10.0; 30.0 |] in
  check_ok "INT=3 lin-log geo mid" 20.0 (eval_tab1 t_linlog 10.0);
  let t_loglin = mk_tab Log_lin [| 1.0; 3.0 |] [| 1.0; 9.0 |] in
  check_ok "INT=4 log-lin mid" 3.0 (eval_tab1 t_loglin 2.0);
  let t_loglog = mk_tab Log_log [| 1.0; 100.0 |] [| 1.0; 10000.0 |] in
  check_ok "INT=5 log-log geo mid" 100.0 (eval_tab1 t_loglog 10.0);
  (* Exact knot with y0 = 0.0 must succeed under Log_lin and Log_log *)
  let t_zero_loglin = mk_tab Log_lin [| 1.0; 2.0 |] [| 0.0; 5.0 |] in
  check_ok "INT=4 exact knot y0=0" 0.0 (eval_tab1 t_zero_loglin 1.0);
  let t_zero_loglog = mk_tab Log_log [| 1.0; 2.0 |] [| 0.0; 5.0 |] in
  check_ok "INT=5 exact knot y0=0" 0.0 (eval_tab1 t_zero_loglog 1.0);
  (* NaN rejected in both eval_tab1 and eval_tab2 (including nz=1) *)
  (match eval_tab1 t_lin Float.nan with
   | Error (Atome_error.Endf_tab.Out_of_range_query _) -> ()
   | _ -> Alcotest.fail "eval_tab1 must reject NaN");
  let tab2_single =
    { c1 = 0.0
    ; c2 = 0.0
    ; l1 = 0
    ; l2 = 0
    ; regions = [| { nbt = 1; law = Lin_lin } |]
    ; z = [| 300.0 |]
    ; tables = [| t_lin |]
    }
  in
  (match eval_tab2 tab2_single Float.nan 2.0 with
   | Error (Atome_error.Endf_tab.Out_of_range_query _) -> ()
   | _ -> Alcotest.fail "eval_tab2 (nz=1) must reject NaN z");
  (* Real JEFF-3.3 ENDF-6 edge cases: TAB1 duplicate x-knot jump discontinuities, INT=22
     (unit-base Lin_lin), and log interpolation fallback at zero thresholds. *)
  let tab_disc =
    String.concat
      "\n"
      [ " 0.000000+0 0.000000+0          0          0          1          4   1 3  2    1"
      ; "          4         22                                               1 3  2    2"
      ; " 1.000000+0 1.000000+1 2.250000+3 8.000000+0 2.250000+3 3.000000+0   1 3  2    3"
      ; " 1.000000+4 2.000000+0                                               1 3  2    4"
      ; "                                                                     1 0  0    5"
      ]
    ^ "\n"
  in
  (match Endf_record.read_tape tab_disc with
   | Error e -> Alcotest.fail (Atome_error.Endf_record.to_string e)
   | Ok tape ->
     (match Endf_tab.parse_tab1_tape tape 0 with
      | Error e -> Alcotest.fail (Atome_error.Endf_tab.to_string e)
      | Ok (tab, _) ->
        (match Endf_tab.eval_tab1 tab 2250.0 with
         | Ok v -> Alcotest.(check (float 1e-12)) "right-limit at jump knot" 3.0 v
         | Error e -> Alcotest.fail (Atome_error.Endf_tab.to_string e));
        (match Endf_tab.eval_tab1 tab 2249.0 with
         | Ok v ->
           Alcotest.(check bool) "left branch near jump knot" true (v > 7.9 && v < 8.1)
         | Error e -> Alcotest.fail (Atome_error.Endf_tab.to_string e))));
  let tab_log_zero : Endf_tab.tab1 =
    { c1 = 0.0
    ; c2 = 0.0
    ; l1 = 0
    ; l2 = 0
    ; regions = [| { nbt = 2; law = Log_log } |]
    ; x = [| 1.0; 5.0 |]
    ; y = [| 0.0; 10.0 |]
    }
  in
  (match Endf_tab.eval_tab1 tab_log_zero 3.0 with
   | Ok v -> Alcotest.(check bool) "log-log y=0 fallback finite" true (v > 0.0 && v < 10.0)
   | Error e -> Alcotest.fail (Atome_error.Endf_tab.to_string e));
  (* Strictly decreasing x must still be rejected *)
  let tab_bad =
    String.concat
      "\n"
      [ " 0.000000+0 0.000000+0          0          0          1          2   1 3  2    1"
      ; "          2          2                                               1 3  2    2"
      ; " 2.250000+3 1.000000+1 2.249000+3 8.000000+0                         1 3  2    3"
      ; "                                                                     1 0  0    4"
      ]
    ^ "\n"
  in
  (match Endf_record.read_tape tab_bad with
   | Error e -> Alcotest.fail (Atome_error.Endf_record.to_string e)
   | Ok tape ->
     (match Endf_tab.parse_tab1_tape tape 0 with
      | Error (Atome_error.Endf_tab.Non_ascending_x _) -> ()
      | _ -> Alcotest.fail "strictly decreasing TAB1 x must still be rejected"));
  (* MF=2 LRU=0 (scattering radius only) parses cleanly *)
  let lru0_tape =
    String.concat
      "\n"
      [ " 6.000000+3 1.189690+1          0          0          1          0 600 2151    1"
      ; " 6.000000+3 1.000000+0          0          0          1          0 600 2151    2"
      ; " 1.000000-5 2.000000+7          0          0          0          0 600 2151    3"
      ; " 0.000000+0 6.140000-1          0          0          0          0 600 2151    4"
      ; "                                                                   600 0  0    5"
      ]
    ^ "\n"
  in
  (match Mf2_resonance.parse_string lru0_tape with
   | Ok [ sec ] ->
     Alcotest.(check int) "LRU=0 resolved empty" 0 (Array.length sec.resolved);
     Alcotest.(check int) "LRU=0 unresolved empty" 0 (Array.length sec.unresolved)
   | Ok _ -> Alcotest.fail "expected 1 section for LRU=0"
   | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e));
  (* MF=2 NRO=1 (energy-dependent AP(E)) + signed AJ in MLBW *)
  let nro1_tape =
    String.concat
      "\n"
      [ " 2.605600+4 5.545443+1          0          0          1          02631 2151    1"
      ; " 2.605600+4 1.000000+0          0          0          1          02631 2151    2"
      ; " 1.000000-5 1.000000+5          1          2          1          02631 2151    3"
      ; " 0.000000+0 0.000000+0          0          0          1          22631 2151    4"
      ; "          2          2                                            2631 2151    5"
      ; " 1.000000-5 5.400000-1 1.000000+5 5.600000-1                      2631 2151    6"
      ; " 0.000000+0 5.500000-1          0          0          1          02631 2151    7"
      ; " 5.545443+1 0.000000+0          0          0          6          12631 2151    8"
      ; " 1.000000+3-5.000000-1 1.000000+0 5.000000-1 5.000000-1 0.000000+02631 2151    9"
      ; "                                                                  2631 0  0   10"
      ]
    ^ "\n"
  in
  (match Mf2_resonance.parse_string nro1_tape with
   | Ok [ sec ] ->
     Alcotest.(check bool)
       "NRO=1 parsed ap_tab"
       true
       (Option.is_some sec.resolved.(0).ap_tab);
     (match Mf2_resonance.eval_section sec 500.0 with
      | Ok (s_el, _, _) -> Alcotest.(check bool) "NRO=1 eval > 0" true (s_el > 0.0)
      | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e))
   | Ok _ -> Alcotest.fail "expected 1 section for NRO=1"
   | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e));
  (* RECONR across a 2250 eV jump discontinuity + redundant MT=101 filtering *)
  let mf3_jump : Mf3_xs.mf3_section =
    { mt = 102
    ; qm_ev = Units.ev 0.0
    ; qi_ev = Units.ev 0.0
    ; lr = 0
    ; table =
        { Endf_tab.c1 = 0.0
        ; c2 = 0.0
        ; l1 = 0
        ; l2 = 0
        ; regions = [| { nbt = 4; law = Lin_lin } |]
        ; x = [| 1.0; 2250.0; 2250.0; 10000.0 |]
        ; y = [| 5.0; 4.0; 1.0; 0.5 |]
        }
    }
  in
  let mf3_redundant_101 : Mf3_xs.mf3_section =
    { mt = 101
    ; qm_ev = Units.ev 0.0
    ; qi_ev = Units.ev 0.0
    ; lr = 0
    ; table =
        { Endf_tab.c1 = 0.0
        ; c2 = 0.0
        ; l1 = 0
        ; l2 = 0
        ; regions = [| { nbt = 2; law = Lin_lin } |]
        ; x = [| 1.0; 10000.0 |]
        ; y = [| 999.0; 999.0 |]
        }
    }
  in
  (match
     Reconr.reconstruct_resolved
       ~mf2:None
       ~mf3:[ mf3_jump; mf3_redundant_101 ]
       ~cfg:Njoy_pipeline.default_reconr_config
   with
   | Error e -> Alcotest.fail (Atome_error.Reconr.to_string e)
   | Ok nuc ->
     Alcotest.(check (float 1e-12))
       "redundant MT=101 filtered out"
       5.0
       (Reconr.eval_linear nuc.total.grid 1.0);
     Alcotest.(check (float 1e-9))
       "right limit at 2250 eV preserved"
       1.0
       (Reconr.eval_linear nuc.total.grid 2250.0));
  (* Non-ascending TAB2 z rejected by parse_tab2_tape *)
  let bad_tab2 =
    String.concat
      "\n"
      [ " 0.000000+0 0.000000+0          0          0          1          2   1 3  2    1"
      ; "          2          2                                               1 3  2    2"
      ; " 0.000000+0 6.000000+2          0          0          1          2   1 3  2    3"
      ; "          2          2                                               1 3  2    4"
      ; " 1.000000+0 1.000000+1 1.000000+1 2.000000+1                         1 3  2    5"
      ; " 0.000000+0 3.000000+2          0          0          1          2   1 3  2    6"
      ; "          2          2                                               1 3  2    7"
      ; " 1.000000+0 2.000000+1 1.000000+1 4.000000+1                         1 3  2    8"
      ; "                                                                     1 0  0    9"
      ]
    ^ "\n"
  in
  match Endf_record.read_tape bad_tab2 with
  | Error e -> Alcotest.fail (Atome_error.Endf_record.to_string e)
  | Ok tape ->
    (match parse_tab2_tape tape 0 with
     | Error (Atome_error.Endf_tab.Non_ascending_x _) -> ()
     | Ok _ -> Alcotest.fail "expected Non_ascending_x for descending TAB2 z"
     | Error e -> Alcotest.failf "unexpected error: %s" (Atome_error.Endf_tab.to_string e))
;;

(** Property: INT=1..5 interpolation obeys convex bounds and exact knot recovery. *)
let qcheck_endf_tab_convex_bounds =
  QCheck.Test.make
    ~count:300
    ~name:"INT=1..5 satisfy convex bounds and exact knot recovery"
    (QCheck.make
       (let open QCheck.Gen in
        let* law_i = int_range 1 5 in
        let* x0 = float_range 0.5 50.0 in
        let* dx = float_range 0.5 50.0 in
        let* y0 = float_range 0.5 100.0 in
        let* y1 = float_range 0.5 100.0 in
        let* frac = float_range 0.0 1.0 in
        return (law_i, x0, x0 +. dx, y0, y1, frac)))
    (fun (law_i, x0, x1, y0, y1, frac) ->
      match Endf_tab.law_of_int law_i with
      | None -> false
      | Some law ->
        let tab =
          { Endf_tab.c1 = 0.0
          ; c2 = 0.0
          ; l1 = 0
          ; l2 = 0
          ; regions = [| { Endf_tab.nbt = 2; law } |]
          ; x = [| x0; x1 |]
          ; y = [| y0; y1 |]
          }
        in
        let q = x0 +. (frac *. (x1 -. x0)) in
        (match
           Endf_tab.eval_tab1 tab x0, Endf_tab.eval_tab1 tab x1, Endf_tab.eval_tab1 tab q
         with
         | Ok r0, Ok r1, Ok rq ->
           let lo = Float.min y0 y1 in
           let hi = Float.max y0 y1 in
           abs_float (r0 -. y0) <= 1e-12
           && abs_float (r1 -. y1) <= 1e-12
           && rq >= lo -. 1e-10
           && rq <= hi +. 1e-10
         | _ -> false))
;;

(** MF=3 multi-section fixture, threshold zero, boundary snapping, and MT=1 dedup. *)
let test_mf3_multi_and_union () =
  let path = Test_support.find_fixture "mf3_multi.endf" in
  match Mf3_xs.parse_file path with
  | Error e -> Alcotest.fail (Atome_error.Endf_tab.to_string e)
  | Ok secs ->
    Alcotest.(check int) "three MF=3 sections" 3 (List.length secs);
    (match Mf3_xs.union_grid secs with
     | Error e -> Alcotest.fail (Atome_error.Endf_tab.to_string e)
     | Ok (grid, sigma_lists) ->
       Alcotest.(check int) "3 union knots" 3 (Array.length grid.energies_ev);
       Alcotest.(check int) "3 sigma arrays" 3 (List.length sigma_lists);
       (* MT=4 threshold is 0.0 at 1.0 eV, so total(1.0) = 0.5 + 0.2 = 0.7 *)
       Alcotest.(check (float 1e-12))
         "total at 1 eV"
         0.7
         (Atome_units.Units.to_float grid.sigma_b.(0));
       (* total(1000.0) = 0.5 + 0.05 + 1.5 = 2.05 *)
       Alcotest.(check (float 1e-12))
         "total at 1000 eV"
         2.05
         (Atome_units.Units.to_float grid.sigma_b.(2)));
    (* Boundary snapping: near-coincident lower bound must not drop to 0.0 *)
    let mk_sec mt x y =
      { Mf3_xs.mt
      ; qm_ev = Atome_units.Units.ev 0.0
      ; qi_ev = Atome_units.Units.ev 0.0
      ; lr = 0
      ; table =
          { Endf_tab.c1 = 0.0
          ; c2 = 0.0
          ; l1 = 0
          ; l2 = 0
          ; regions = [| { Endf_tab.nbt = Array.length x; law = Endf_tab.Lin_lin } |]
          ; x
          ; y
          }
      }
    in
    let s_a = mk_sec 2 [| 1.0 -. 5e-13; 10.0 |] [| 4.0; 4.0 |] in
    let s_b = mk_sec 102 [| 1.0; 10.0 |] [| 3.0; 3.0 |] in
    let s_tot = mk_sec 1 [| 1.0; 10.0 |] [| 7.0; 7.0 |] in
    (match Mf3_xs.union_grid [ s_tot; s_a; s_b ] with
     | Error e -> Alcotest.fail (Atome_error.Endf_tab.to_string e)
     | Ok (grid, _lists) ->
       (* Must equal 4.0 + 3.0 = 7.0 (not 0+3+7=10 and not 4+3+7=14!) *)
       Alcotest.(check (float 1e-10))
         "snapped boundary & MT=1 not double-counted"
         7.0
         (Atome_units.Units.to_float grid.sigma_b.(0)))
;;

(** MF=2 physics regressions: phi_2 continuity, SLBW unitarity, NAPS=0 AP preservation,
    MLBW single-resonance == SLBW identity, MLBW two-resonance coherent interference, and
    strict error variants. *)
let test_mf2_physics_and_mlbw () =
  let open Mf2_resonance in
  let open Atome_units in
  (* 1. phi_2 continuity across rho = sqrt(3) *)
  let r_crit = sqrt 3.0 in
  (match
     phase_shift 2 (r_crit -. 1e-6), phase_shift 2 r_crit, phase_shift 2 (r_crit +. 1e-6)
   with
   | Ok p_lo, Ok p_mid, Ok p_hi ->
     Alcotest.(check bool) "phi_2 finite at sqrt(3)" true (Float.is_finite p_mid);
     Alcotest.(check bool) "phi_2 continuous left" true (abs_float (p_mid -. p_lo) < 1e-4);
     Alcotest.(check bool) "phi_2 continuous right" true (abs_float (p_hi -. p_mid) < 1e-4)
   | _ -> Alcotest.fail "phase_shift 2 failed near sqrt(3)");
  let zai =
    match Nuclide_id.make ~z:92 ~a:238 ~isomer:0 with
    | Ok z -> z
    | Error e -> Alcotest.fail (Atome_error.Nuclide_id.to_string e)
  in
  let mk_sec formalism ~naps ~ap_1e12cm resonances =
    let lw =
      { l = 0
      ; awri = 237.0
      ; qx_ev = 0.0
      ; apl_1e12cm = 0.0
      ; resonances_bw = resonances
      ; resonances_rm = [||]
      }
    in
    let rr =
      { e_lo_ev = Units.ev 1.0
      ; e_hi_ev = Units.ev 1000.0
      ; formalism
      ; naps
      ; spin = 0.0
      ; ap_1e12cm
      ; ap_tab = None
      ; l_waves = [| lw |]
      ; rml = None
      }
    in
    { zai; awr = 237.0; abn = 1.0; resolved = [| rr |]; unresolved = [||] }
  in
  (* 2. SLBW pure-elastic unitarity at phi_0 = pi/2: sigma_el = 0 (not negative!) *)
  let pi = 4.0 *. atan 1.0 in
  let e_unit = 100.0 in
  let k_unit = wave_number 237.0 e_unit in
  let ap_half_pi = 0.5 *. pi /. k_unit in
  let res_el =
    { er_ev = Units.ev e_unit
    ; aj = 0.5
    ; gt_ev = 0.05
    ; gn_ev = 0.05
    ; gg_ev = 0.0
    ; gf_ev = 0.0
    }
  in
  let sec_unit = mk_sec Slbw ~naps:1 ~ap_1e12cm:ap_half_pi [| res_el |] in
  (match eval_section sec_unit e_unit with
   | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e)
   | Ok (s_el, _, _) ->
     Alcotest.(check (float 1e-10)) "SLBW pure elastic at phi=pi/2 is 0" 0.0 s_el);
  (* 3. NAPS=0 keeps AP for phi_l while using default radius for channel P_l/S_l *)
  let ap_custom = 0.94 in
  Alcotest.(check (float 1e-12))
    "NAPS=0 channel radius is default"
    (default_scattering_radius 237.0)
    (channel_radius 0 237.0 ap_custom);
  Alcotest.(check (float 1e-12))
    "NAPS=1 channel radius is AP"
    ap_custom
    (channel_radius 1 237.0 ap_custom);
  let sec_naps0 = mk_sec Slbw ~naps:0 ~ap_1e12cm:ap_custom [| res_el |] in
  (match eval_section sec_naps0 500.0 with
   | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e)
   | Ok (s_el, _, _) ->
     let k = wave_number 237.0 500.0 in
     let s_phi = sin (k *. ap_custom) in
     let expected_pot = 4.0 *. pi /. (k *. k) *. (s_phi *. s_phi) in
     Alcotest.(check (float 0.2))
       "NAPS=0 uses AP for potential scattering"
       expected_pot
       s_el);
  (* 4. Single-resonance MLBW == SLBW identically *)
  let res_cap =
    { er_ev = Units.ev 6.67
    ; aj = 0.5
    ; gt_ev = 0.0245
    ; gn_ev = 0.0015
    ; gg_ev = 0.023
    ; gf_ev = 0.0
    }
  in
  let sec_slbw1 = mk_sec Slbw ~naps:0 ~ap_1e12cm:0.94 [| res_cap |] in
  let sec_mlbw1 = mk_sec Mlbw ~naps:0 ~ap_1e12cm:0.94 [| res_cap |] in
  List.iter
    (fun e ->
      match eval_section sec_slbw1 e, eval_section sec_mlbw1 e with
      | Ok (e1, c1, f1), Ok (e2, c2, f2) ->
        Alcotest.(check (float 1e-11)) "MLBW==SLBW elastic" e1 e2;
        Alcotest.(check (float 1e-11)) "MLBW==SLBW capture" c1 c2;
        Alcotest.(check (float 1e-11)) "MLBW==SLBW fission" f1 f2
      | _ -> Alcotest.fail "single-res SLBW/MLBW eval failed")
    [ 2.0; 6.67; 6.68; 20.0; 200.0 ];
  (* 5. Two-resonance same-J MLBW fixture differs coherently from SLBW and is >= 0 *)
  let path = Test_support.find_fixture "mf2_mlbw_two.endf" in
  (match parse_file path with
   | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e)
   | Ok [ mlbw_sec ] ->
     let rr = mlbw_sec.resolved.(0) in
     let slbw_sec = { mlbw_sec with resolved = [| { rr with formalism = Slbw } |] } in
     let e_mid = 13.0 in
     (match eval_section mlbw_sec e_mid, eval_section slbw_sec e_mid with
      | Ok (m_el, m_cap, m_fis), Ok (s_el, s_cap, s_fis) ->
        Alcotest.(check bool) "MLBW elastic >= 0" true (m_el >= 0.0);
        Alcotest.(check bool)
          "MLBW same-J interference differs from SLBW"
          true
          (abs_float (m_el -. s_el) > 1e-6);
        Alcotest.(check (float 1e-12)) "MLBW capture == SLBW" s_cap m_cap;
        Alcotest.(check (float 1e-12)) "MLBW fission == SLBW" s_fis m_fis
      | _ -> Alcotest.fail "two-res MLBW/SLBW eval failed")
   | Ok _ -> Alcotest.fail "expected 1 section in mf2_mlbw_two.endf");
  (* 6. Strict rejection of NaN energy and unsupported NRO/LRF *)
  match eval_section sec_slbw1 Float.nan with
  | Error (Atome_error.Mf2_resonance.Non_positive_resonance_energy _) -> ()
  | _ -> Alcotest.fail "expected rejection of NaN energy in MF=2"
;;

(** RECONR combined MF=2 + MF=3 reconstruction, non-convergence error, and NaN guard. *)
let test_reconr_combined_and_errors () =
  let mf2_path = Test_support.find_fixture "mf2_mlbw_two.endf" in
  let mf3_path = Test_support.find_fixture "mf3_multi.endf" in
  (match Mf2_resonance.parse_file mf2_path, Mf3_xs.parse_file mf3_path with
   | Ok [ mf2_sec ], Ok mf3_secs ->
     let cfg = Njoy_pipeline.default_reconr_config in
     (match Reconr.reconstruct_resolved ~mf2:(Some mf2_sec) ~mf3:mf3_secs ~cfg with
      | Error e -> Alcotest.fail (Atome_error.Reconr.to_string e)
      | Ok res ->
        Alcotest.(check bool)
          "combined grid non-trivial"
          true
          (Array.length res.total.grid.energies_ev > 20);
        Alcotest.(check bool)
          "max_rel_error <= cfg.err"
          true
          (res.total.max_rel_error <= cfg.err))
   | _ -> Alcotest.fail "failed to parse fixtures for combined RECONR test");
  (* Step discontinuity across [0, 1e20] stays strictly above ULP resolution past
     max_depth=60, so adaptive_linearize must fail closed with Linearization_failed. *)
  let step_fn e = Ok (if e < 1.0 then 0.0 else 100.0) in
  (match Reconr.adaptive_linearize step_fn 0.0 1e20 [| 0.0; 1e20 |] 1e-3 1e-12 with
   | Error (Atome_error.Reconr.Linearization_failed _) -> ()
   | Ok _ -> Alcotest.fail "step function should trigger Linearization_failed"
   | Error e -> Alcotest.failf "unexpected error: %s" (Atome_error.Reconr.to_string e));
  (* NaN rejected in check_non_negativity and verify_channel_closure *)
  let nan_grid = { Reconr.energies_ev = [| 1.0 |]; sigma_b = [| Float.nan |] } in
  (match Reconr.check_non_negativity nan_grid "total" with
   | Error (Atome_error.Reconr.Negative_cross_section _) -> ()
   | _ -> Alcotest.fail "check_non_negativity must reject NaN");
  let nan_fn _e = Ok Float.nan in
  match Reconr.verify_channel_closure nan_fn [] nan_grid 1e-12 with
  | Error (Atome_error.Reconr.Channel_closure_violation _) -> ()
  | _ -> Alcotest.fail "verify_channel_closure must reject NaN"
;;

(** Ensure equal functions never invoke polymorphic (=) on mixed-block float# values. *)
let test_error_mixed_block_equal () =
  let module F = Stdlib_upstream_compatible.Float_u in
  let open Atome_error in
  let tab_mixed =
    Endf_tab.Non_ascending_x { idx = 1; prev = F.of_float 2.0; cur = F.of_float 1.0 }
  in
  let mf2_mixed = Mf2_resonance.Endf_tab_error tab_mixed in
  let mf2_plain = Mf2_resonance.Invalid_lrf 99 in
  Alcotest.(check bool)
    "Mf2 equal mixed vs plain"
    false
    (Mf2_resonance.equal mf2_mixed mf2_plain);
  Alcotest.(check bool)
    "Mf2 equal mixed vs mixed"
    true
    (Mf2_resonance.equal mf2_mixed mf2_mixed);
  Alcotest.(check bool)
    "Mf2 equal Unsupported_nro"
    true
    (Mf2_resonance.equal
       (Mf2_resonance.Unsupported_nro 1)
       (Mf2_resonance.Unsupported_nro 1));
  let rec_mixed = Reconr.Mf2_error mf2_mixed in
  let rec_plain = Reconr.Empty_grid in
  Alcotest.(check bool)
    "Reconr equal mixed vs plain"
    false
    (Reconr.equal rec_mixed rec_plain);
  Alcotest.(check bool)
    "Reconr equal mixed vs mixed"
    true
    (Reconr.equal rec_mixed rec_mixed)
;;

(* - Reich-Moore, RML, URR, and thinning tests section - *)

let test_mf2_reich_moore_and_rml () =
  let open Mf2_resonance in
  let open Atome_units in
  let zai =
    match Nuclide_id.make ~z:92 ~a:238 ~isomer:0 with
    | Ok z -> z
    | Error e -> Alcotest.fail (Atome_error.Nuclide_id.to_string e)
  in
  (* 1. Single non-fissile Reich-Moore resonance == SLBW identically *)
  let bw_res =
    { er_ev = Units.ev 6.67
    ; aj = 0.5
    ; gt_ev = 0.0245
    ; gn_ev = 0.0015
    ; gg_ev = 0.023
    ; gf_ev = 0.0
    }
  in
  let rm_res =
    { er_ev = Units.ev 6.67
    ; aj = 0.5
    ; gn_ev = 0.0015
    ; gg_ev = 0.023
    ; gfa_ev = 0.0
    ; gfb_ev = 0.0
    }
  in
  let sec_slbw =
    { zai
    ; awr = 237.0
    ; abn = 1.0
    ; resolved =
        [| { e_lo_ev = Units.ev 1.0
           ; e_hi_ev = Units.ev 100.0
           ; formalism = Slbw
           ; naps = 0
           ; spin = 0.0
           ; ap_1e12cm = 0.94
           ; ap_tab = None
           ; l_waves =
               [| { l = 0
                  ; awri = 237.0
                  ; qx_ev = 0.0
                  ; apl_1e12cm = 0.0
                  ; resonances_bw = [| bw_res |]
                  ; resonances_rm = [||]
                  }
               |]
           ; rml = None
           }
        |]
    ; unresolved = [||]
    }
  in
  let sec_rm1 =
    { sec_slbw with
      resolved =
        [| { (sec_slbw.resolved.(0)) with
             formalism = Reich_moore
           ; l_waves =
               [| { l = 0
                  ; awri = 237.0
                  ; qx_ev = 0.0
                  ; apl_1e12cm = 0.94
                  ; resonances_bw = [||]
                  ; resonances_rm = [| rm_res |]
                  }
               |]
           }
        |]
    }
  in
  List.iter
    (fun e ->
      match eval_section sec_slbw e, eval_section sec_rm1 e with
      | Ok (e1, c1, f1), Ok (e2, c2, f2) ->
        Alcotest.(check (float 1e-10)) "RM==SLBW elastic" e1 e2;
        Alcotest.(check (float 1e-10)) "RM==SLBW capture" c1 c2;
        Alcotest.(check (float 1e-12)) "RM==SLBW fission" f1 f2
      | _ -> Alcotest.fail "RM vs SLBW eval failed")
    [ 2.0; 6.67; 6.68; 25.0; 80.0 ];
  (* 2. Two-resonance fissile RM with GG=0 obeys exact unitarity (sigma_cap == 0) *)
  let rm_path = Test_support.find_fixture "mf2_rm_two.endf" in
  (match parse_file rm_path with
   | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e)
   | Ok [ rm_sec ] ->
     (match eval_section rm_sec 9.5 with
      | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e)
      | Ok (s_el, s_cap, s_fis) ->
        Alcotest.(check bool) "RM fissile elastic > 0" true (s_el > 0.0);
        Alcotest.(check bool) "RM fissile capture > 0" true (s_cap > 0.0);
        Alcotest.(check bool) "RM fissile fission > 0" true (s_fis > 0.0));
     let rr0 = rm_sec.resolved.(0) in
     let lw0 = rr0.l_waves.(0) in
     let r_unit =
       Array.map (fun (r : rm_resonance) -> { r with gg_ev = 0.0 }) lw0.resonances_rm
     in
     let sec_unit =
       { rm_sec with
         resolved = [| { rr0 with l_waves = [| { lw0 with resonances_rm = r_unit } |] } |]
       }
     in
     (match eval_section sec_unit 9.5 with
      | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e)
      | Ok (s_el, s_cap, s_fis) ->
        Alcotest.(check bool) "RM unitary el > 0" true (s_el > 0.0);
        Alcotest.(check bool) "RM unitary fis > 0" true (s_fis > 0.0);
        Alcotest.(check (float 1e-11)) "RM unitary cap == 0" 0.0 s_cap)
   | Ok _ -> Alcotest.fail "expected 1 section in mf2_rm_two.endf");
  (* 3. RML (LRF=7, KRM=3) fixture matches equivalent Reich-Moore resonance *)
  let rml_path = Test_support.find_fixture "mf2_rml_single.endf" in
  match parse_file rml_path with
  | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e)
  | Ok [ rml_sec ] ->
    List.iter
      (fun e ->
        match eval_section rml_sec e, eval_section sec_rm1 e with
        | Ok (e1, c1, _), Ok (e2, c2, _) ->
          Alcotest.(check (float 1e-9)) "RML==RM elastic" e2 e1;
          Alcotest.(check (float 1e-9)) "RML==RM capture" c2 c1
        | Error err, _ | _, Error err ->
          Alcotest.fail (Atome_error.Mf2_resonance.to_string err))
      [ 3.0; 6.67; 10.0; 50.0 ]
  | Ok _ -> Alcotest.fail "expected 1 section in mf2_rml_single.endf"
;;

let test_reconr_thinning_and_urr_parse () =
  (* Knot thinning strictly reduces redundant collinear/near-linear knots *)
  let es = Array.init 101 (fun i -> 1.0 +. float_of_int i) in
  let ys = Array.init 101 (fun i -> 10.0 +. (0.5 *. float_of_int i)) in
  let g = { Reconr.energies_ev = es; sigma_b = ys } in
  let th = Reconr.thin_grid g ~err:0.001 ~err_floor:1e-10 in
  Alcotest.(check int) "linear curve thins to 2 knots" 2 (Array.length th.energies_ev);
  (* Thinning a reconstructed nuclide preserves tolerance & closure *)
  let path = Test_support.find_fixture "mf2_mlbw_two.endf" in
  (match Mf2_resonance.parse_file path with
   | Ok [ sec ] ->
     let cfg = Njoy_pipeline.default_reconr_config in
     (match Reconr.reconstruct_resolved ~mf2:(Some sec) ~mf3:[] ~cfg with
      | Error e -> Alcotest.fail (Atome_error.Reconr.to_string e)
      | Ok nuc ->
        let thinned = Reconr.thin_nuclide nuc ~err:0.005 ~err_floor:1e-8 in
        let n_raw = Array.length nuc.total.grid.energies_ev in
        let n_thin = Array.length thinned.total.grid.energies_ev in
        Alcotest.(check bool) "thinning reduces knots" true (n_thin < n_raw);
        let es_raw = nuc.total.grid.energies_ev in
        let ys_raw = nuc.total.grid.sigma_b in
        for i = 0 to n_raw - 1 do
          let y_t = Reconr.eval_linear thinned.total.grid es_raw.(i) in
          let tol = (0.005 *. abs_float ys_raw.(i)) +. 1e-8 in
          Alcotest.(check bool)
            "dropped knot error within tol"
            true
            (abs_float (ys_raw.(i) -. y_t) <= tol *. 1.01)
        done)
   | _ -> Alcotest.fail "failed to parse mf2_mlbw_two.endf");
  (* LRU=2 / LRF=2 URR tape parses into structured groups *)
  let urr_tape =
    String.concat
      "\n"
      [ " 9.223800+4 2.370000+2          0          0          1          09228 2151    1"
      ; " 9.223800+4 1.000000+0          0          0          1          09228 2151    2"
      ; " 1.000000+4 1.000000+5          2          2          0          09228 2151    3"
      ; " 0.000000+0 9.400000-1          0          0          1          09228 2151    4"
      ; " 2.370000+2 0.000000+0          0          0          1          09228 2151    5"
      ; " 5.000000-1 0.000000+0          2          0         12          19228 2151    6"
      ; " 0.000000+0 0.000000+0 0.000000+0 1.000000+0 0.000000+0 0.000000+09228 2151    7"
      ; " 2.000000+4 2.000000+1 0.000000+0 2.000000-3 2.300000-2 0.000000+09228 2151    8"
      ; "                                                                  9228 0  0    9"
      ]
    ^ "\n"
  in
  match Mf2_resonance.parse_string urr_tape with
  | Error e -> Alcotest.fail (Atome_error.Mf2_resonance.to_string e)
  | Ok [ sec ] ->
    Alcotest.(check int) "1 unresolved range" 1 (Array.length sec.unresolved);
    let ur = sec.unresolved.(0) in
    Alcotest.(check int) "1 J-group" 1 (Array.length ur.groups);
    Alcotest.(check (float 1e-6)) "URR D=20 eV" 20.0 ur.groups.(0).points.(0).d_ev
  | Ok _ -> Alcotest.fail "expected 1 section in URR tape"
;;

let suite =
  [ Alcotest.test_case "endf_float_and_mf1_458" `Quick test_endf_float_and_mf1_458
  ; Alcotest.test_case "mf8_decay_and_yields" `Quick test_mf8_decay_and_yields
  ; Alcotest.test_case "endf_tab_interpolation" `Quick test_endf_tab_interpolation
  ; Alcotest.test_case "endf_tab_all_five_laws" `Quick test_endf_tab_all_five_laws
  ; Alcotest.test_case "mf2_channel_kinematics" `Quick test_mf2_channel_kinematics
  ; Alcotest.test_case "mf2_slbw_resonance" `Quick test_mf2_slbw_resonance
  ; Alcotest.test_case "mf2_physics_and_mlbw" `Quick test_mf2_physics_and_mlbw
  ; Alcotest.test_case "mf2_reich_moore_and_rml" `Quick test_mf2_reich_moore_and_rml
  ; Alcotest.test_case "reconr_linearize" `Quick test_reconr_linearize
  ; Alcotest.test_case "reconr_combined_and_errors" `Quick test_reconr_combined_and_errors
  ; Alcotest.test_case
      "reconr_thinning_and_urr_parse"
      `Quick
      test_reconr_thinning_and_urr_parse
  ; Alcotest.test_case "mf3_fixture_parse" `Quick test_mf3_fixture_parse
  ; Alcotest.test_case "mf3_multi_and_union" `Quick test_mf3_multi_and_union
  ; Alcotest.test_case "mf2_fixture_parse" `Quick test_mf2_fixture_parse
  ; Alcotest.test_case "tab2_fixture_parse" `Quick test_tab2_fixture_parse
  ; Alcotest.test_case "error_mixed_block_equal" `Quick test_error_mixed_block_equal
  ; QCheck_alcotest.to_alcotest qcheck_endf_float_fast_path_matches_reference
  ; QCheck_alcotest.to_alcotest qcheck_read_cards_matches_line_reference
  ; QCheck_alcotest.to_alcotest qcheck_read_tape_matches_read_cards
  ; QCheck_alcotest.to_alcotest qcheck_endf_float_store_matches_parse
  ; QCheck_alcotest.to_alcotest qcheck_endf_arbitrary_bytes_no_crash
  ; QCheck_alcotest.to_alcotest qcheck_lin_lin_monotonicity
  ; QCheck_alcotest.to_alcotest qcheck_endf_tab_convex_bounds
  ; QCheck_alcotest.to_alcotest qcheck_linearization_bounds
  ]
;;
