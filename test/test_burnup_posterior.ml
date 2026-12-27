(* SPDX-License-Identifier: MIT *)

(** Unit tests bounded to [Atome_bundle.Burnup_inventory] and
    [Atome_bundle.Posterior_cov]. *)

open Atome_units
open Atome_bundle

(* - helpers section - *)

let unwrap_cov = function
  | Ok x -> x
  | Error e -> Alcotest.fail (Atome_error.Covariance.to_string e)
;;

let unwrap_pipeline = function
  | Ok x -> x
  | Error e -> Alcotest.fail (Atome_error.Pipeline.to_string e)
;;

let make_nuclide_id ~z ~a ~isomer =
  match Nuclide_id.make ~z ~a ~isomer with
  | Ok id -> id
  | Error e -> Alcotest.fail (Atome_error.Nuclide_id.to_string e)
;;

let make_dummy_nuclide zai : Types.nuclide_data =
  { zai
  ; atomic_mass_amu = 235.0439
  ; decay_lambda_s_inv = Units.s_inv 0.0
  ; lambda_sf_s_inv = Units.s_inv 0.0
  ; kappa_prompt_ev = Units.ev 1.93e8
  ; kappa_decay_ev = Units.ev 1.0e7
  ; kappa_capture_ev = Units.ev 6.5e6
  ; sigma_inf = [||]
  ; f_factors = [||]
  ; scatter_l = [||]
  ; chi_prompt = [||]
  ; chi_matrix = None
  ; chi_delayed = [||]
  ; nu_prompt = [||]
  ; nu_delayed = [||]
  ; decay_branching = { mode_id = [||]; target_zais = [||]; branching_ratios = [||] }
  ; transmutation_branching = { rx_id = [||]; target_zais = [||]; isomeric_ratios = [||] }
  ; fission_yields =
      { incident_energies_ev = [||]
      ; product_zais = [||]
      ; indep_yields = [||]
      ; cum_yields = [||]
      ; sf_product_zais = [||]
      ; sf_yields = [||]
      }
  }
;;

let make_dummy_bundle ~zais ~n_groups ~covariances : Types.bundle =
  let bounds =
    Array.init (n_groups + 1) (fun g ->
      Units.ev (1.0e7 *. Float.pow 0.1 (float_of_int g)))
  in
  let meta : Types.bundle_metadata =
    { library_id = "JEFF-3.3"
    ; sha256_provenance = "test"
    ; njoy_version = "native-oxcaml"
    ; openmc_version = "0.15.0"
    ; hdf5_version = "1.14"
    ; energy_bounds_ev = bounds
    ; delayed_lambda_s_inv = [| Units.s_inv 0.0124 |]
    ; legendre_order_max = 0
    ; allow_upscatter = false
    ; temperature_grid_k = [| Units.kelvin 293.6 |]
    ; sigma0_grid_b = [| Units.barn 1.0e10 |]
    ; region_ids = [| "fuel" |]
    ; rx_names = [| "total"; "capture"; "fission" |]
    ; rx_ss_names = [| "capture" |]
    }
  in
  { meta
  ; inv_velocity_s_per_cm = Array.make n_groups 1.0e-7
  ; escape_xs =
      { bell_factor = 1.16
      ; mean_chord_cm = [| 0.8 |]
      ; dancoff = Array.make n_groups 0.0
      ; sigma_e_cm_inv = Array.make n_groups 1.0
      }
  ; decay_heat = { alpha_h = [| 1.0 |]; lambda_h_s_inv = [| 0.01 |] }
  ; sph_factors = [||]
  ; pin_form_factors = [||]
  ; nuclides = Array.of_list (List.map make_dummy_nuclide zais)
  ; region_nuclides = [||]
  ; covariances
  ; thermal_scattering = [||]
  }
;;

(* - tests section - *)

let test_catalog_counts_and_ordering () =
  let cat = Burnup_inventory.catalog in
  let total = List.length cat in
  Alcotest.(check int) "canonical catalog has 180 nuclides" 180 total;
  Alcotest.(check bool) "catalog size in [150, 300]" true (total >= 150 && total <= 300);
  Alcotest.(check bool)
    "catalog ZAIs are strictly ascending and unique"
    true
    (Burnup_inventory.is_strictly_ascending_unique cat);
  let n_act = Burnup_inventory.count_by_category Actinide in
  let n_fp = Burnup_inventory.count_by_category Fission_product in
  let n_other =
    Burnup_inventory.count_by_category Structural
    + Burnup_inventory.count_by_category Coolant
    + Burnup_inventory.count_by_category Absorber
    + Burnup_inventory.count_by_category Moderator
  in
  Alcotest.(check int) "30 actinides" 30 n_act;
  Alcotest.(check int) "110 fission products" 110 n_fp;
  Alcotest.(check int) "40 structural/coolant/absorber/moderator" 40 n_other;
  let acts = Burnup_inventory.catalog_by_category Actinide in
  Alcotest.(check string) "first actinide Th-230" "Th-230" (List.hd acts).symbol;
  Alcotest.(check string) "last actinide Cm-248" "Cm-248" (List.hd (List.rev acts)).symbol;
  let fps = Burnup_inventory.catalog_by_category Fission_product in
  Alcotest.(check string) "first FP Ge-72" "Ge-72" (List.hd fps).symbol;
  Alcotest.(check string) "last FP Gd-160" "Gd-160" (List.hd (List.rev fps)).symbol;
  let required_fps =
    [ "Xe-135"
    ; "Sm-149"
    ; "Nd-148"
    ; "Cs-137"
    ; "Ru-106"
    ; "Rh-103"
    ; "Tc-99"
    ; "Pm-147"
    ; "Eu-153"
    ; "Eu-154"
    ; "Eu-155"
    ]
  in
  List.iter
    (fun sym ->
      let found =
        List.exists (fun (e : Burnup_inventory.nuclide_entry) -> e.symbol = sym) fps
      in
      Alcotest.(check bool) ("required FP present: " ^ sym) true found)
    required_fps
;;

let test_all_libraries_mats_and_filenames () =
  let cat = Burnup_inventory.catalog in
  List.iter
    (fun lib ->
      let resolved = Burnup_inventory.resolve_library_files lib cat in
      let slug = Burnup_inventory.library_slug lib in
      Alcotest.(check int) (slug ^ ": 180 resolved files") 180 (List.length resolved);
      let mat_tbl = Hashtbl.create 256 in
      let name_tbl = Hashtbl.create 256 in
      List.iter
        (fun (r : Burnup_inventory.library_file_entry) ->
          Alcotest.(check bool)
            (slug ^ ": MAT in [1,9999] for " ^ r.entry.symbol)
            true
            (r.mat >= 1 && r.mat <= 9999);
          Alcotest.(check bool)
            (slug ^ ": unique MAT " ^ string_of_int r.mat)
            false
            (Hashtbl.mem mat_tbl r.mat);
          Hashtbl.replace mat_tbl r.mat ();
          Alcotest.(check bool)
            (slug ^ ": non-empty filename")
            true
            (String.length r.filename > 0);
          Alcotest.(check bool)
            (slug ^ ": unique filename " ^ r.filename)
            false
            (Hashtbl.mem name_tbl r.filename);
          Hashtbl.replace name_tbl r.filename ())
        resolved;
      let check_mat zai expected =
        match Burnup_inventory.find_by_zai zai with
        | None -> Alcotest.fail ("missing ZAI " ^ string_of_int zai)
        | Some e ->
          Alcotest.(check int)
            (slug ^ ": MAT for " ^ e.symbol)
            expected
            (Burnup_inventory.mat_for_library lib e)
      in
      check_mat 50100 525;
      check_mat 110230 1125;
      check_mat 260560 2631;
      check_mat 922350 9228;
      check_mat 922380 9237;
      check_mat 942390 9437;
      check_mat 952421 9547)
    Burnup_inventory.all_libraries
;;

(** Minimal strict RFC 8259 JSON structural check (zero external dep in [test/]). *)
let is_valid_json_syntax s =
  let n = String.length s in
  let pos = [| 0 |] in
  let skip_ws () =
    while
      pos.(0) < n
      &&
      match s.[pos.(0)] with
      | ' ' | '\t' | '\n' | '\r' -> true
      | _ -> false
    do
      pos.(0) <- pos.(0) + 1
    done
  in
  let match_lit lit =
    let len = String.length lit in
    pos.(0) + len <= n
    && String.sub s pos.(0) len = lit
    &&
    (pos.(0) <- pos.(0) + len;
     true)
  in
  let rec parse_string () =
    if pos.(0) >= n || s.[pos.(0)] <> '"'
    then false
    else (
      pos.(0) <- pos.(0) + 1;
      let mutable closed = false in
      let mutable ok = true in
      while pos.(0) < n && ok && not closed do
        let c = s.[pos.(0)] in
        if c = '"'
        then (
          closed <- true;
          pos.(0) <- pos.(0) + 1)
        else if c = '\\'
        then (
          pos.(0) <- pos.(0) + 1;
          if pos.(0) >= n then ok <- false else pos.(0) <- pos.(0) + 1)
        else if Char.code c < 0x20
        then ok <- false
        else pos.(0) <- pos.(0) + 1
      done;
      ok && closed)
  and parse_number () =
    let start = pos.(0) in
    if pos.(0) < n && s.[pos.(0)] = '-' then pos.(0) <- pos.(0) + 1;
    let digits_start = pos.(0) in
    while pos.(0) < n && s.[pos.(0)] >= '0' && s.[pos.(0)] <= '9' do
      pos.(0) <- pos.(0) + 1
    done;
    if pos.(0) = digits_start
    then false
    else (
      if pos.(0) < n && s.[pos.(0)] = '.'
      then (
        pos.(0) <- pos.(0) + 1;
        let frac_start = pos.(0) in
        while pos.(0) < n && s.[pos.(0)] >= '0' && s.[pos.(0)] <= '9' do
          pos.(0) <- pos.(0) + 1
        done;
        if pos.(0) = frac_start then pos.(0) <- start);
      if pos.(0) > start && pos.(0) < n && (s.[pos.(0)] = 'e' || s.[pos.(0)] = 'E')
      then (
        pos.(0) <- pos.(0) + 1;
        if pos.(0) < n && (s.[pos.(0)] = '+' || s.[pos.(0)] = '-')
        then pos.(0) <- pos.(0) + 1;
        let exp_start = pos.(0) in
        while pos.(0) < n && s.[pos.(0)] >= '0' && s.[pos.(0)] <= '9' do
          pos.(0) <- pos.(0) + 1
        done;
        if pos.(0) = exp_start then pos.(0) <- start);
      pos.(0) > start)
  and parse_value depth =
    if depth > 64
    then false
    else (
      skip_ws ();
      if pos.(0) >= n
      then false
      else (
        match s.[pos.(0)] with
        | '"' -> parse_string ()
        | '{' -> parse_object (depth + 1)
        | '[' -> parse_array (depth + 1)
        | 't' -> match_lit "true"
        | 'f' -> match_lit "false"
        | 'n' -> match_lit "null"
        | '-' | '0' .. '9' -> parse_number ()
        | _ -> false))
  and parse_array depth =
    pos.(0) <- pos.(0) + 1;
    skip_ws ();
    if pos.(0) < n && s.[pos.(0)] = ']'
    then (
      pos.(0) <- pos.(0) + 1;
      true)
    else (
      let mutable ok = true in
      let mutable more = true in
      while ok && more do
        if not (parse_value depth)
        then ok <- false
        else (
          skip_ws ();
          if pos.(0) < n && s.[pos.(0)] = ','
          then pos.(0) <- pos.(0) + 1
          else if pos.(0) < n && s.[pos.(0)] = ']'
          then (
            pos.(0) <- pos.(0) + 1;
            more <- false)
          else ok <- false)
      done;
      ok)
  and parse_object depth =
    pos.(0) <- pos.(0) + 1;
    skip_ws ();
    if pos.(0) < n && s.[pos.(0)] = '}'
    then (
      pos.(0) <- pos.(0) + 1;
      true)
    else (
      let mutable ok = true in
      let mutable more = true in
      while ok && more do
        skip_ws ();
        if not (parse_string ())
        then ok <- false
        else (
          skip_ws ();
          if pos.(0) >= n || s.[pos.(0)] <> ':'
          then ok <- false
          else (
            pos.(0) <- pos.(0) + 1;
            if not (parse_value depth)
            then ok <- false
            else (
              skip_ws ();
              if pos.(0) < n && s.[pos.(0)] = ','
              then pos.(0) <- pos.(0) + 1
              else if pos.(0) < n && s.[pos.(0)] = '}'
              then (
                pos.(0) <- pos.(0) + 1;
                more <- false)
              else ok <- false)))
      done;
      ok)
  in
  let ok = parse_value 0 in
  skip_ws ();
  ok && pos.(0) = n
;;

let test_multi_library_json_config () =
  let cases =
    [ Burnup_inventory.Jeff33, Burnup_inventory.Ecco33, Burnup_inventory.V2_0_0, false
    ; Burnup_inventory.Jeff40, Burnup_inventory.Ecco1968, Burnup_inventory.V3_0_0, false
    ; Burnup_inventory.Endfb81, Burnup_inventory.Xmas172, Burnup_inventory.V3_0_0, true
    ; Burnup_inventory.Jendl5, Burnup_inventory.Shem361, Burnup_inventory.V3_0_0_ce, true
    ]
  in
  List.iter
    (fun (lib, grid, schema, mf7_on) ->
      let thermal_mf7 = Burnup_inventory.default_thermal_mf7_config ~enabled:mf7_on in
      let spec =
        Burnup_inventory.default_config_spec ~schema ~energy_grid:grid ~thermal_mf7 lib
      in
      let json_str = unwrap_pipeline (Burnup_inventory.emit_config_json spec) in
      Alcotest.(check bool)
        "emitted config is syntactically valid JSON"
        true
        (is_valid_json_syntax json_str);
      let expect_sub needle =
        Alcotest.(check bool)
          ("JSON contains " ^ needle)
          true
          (Test_support.contains_substring ~needle json_str)
      in
      expect_sub
        (Printf.sprintf "\"library_id\": \"%s\"" (Burnup_inventory.library_id lib));
      expect_sub
        (Printf.sprintf
           "\"schema_version\": \"%s\""
           (Burnup_inventory.schema_version_string schema));
      expect_sub
        (Printf.sprintf
           "\"energy_grid\": \"%s\""
           (Burnup_inventory.energy_grid_name grid));
      expect_sub
        (Printf.sprintf
           "\"energy_group_count\": %d"
           (Burnup_inventory.energy_grid_groups grid));
      expect_sub (Printf.sprintf "\"enabled\": %b" mf7_on);
      expect_sub "\"nuclide_count\": 180")
    cases;
  (* Negative config checks fail closed. *)
  let bad_empty = { (Burnup_inventory.default_config_spec Jeff33) with nuclides = [] } in
  (match Burnup_inventory.emit_config_json bad_empty with
   | Error _ -> ()
   | Ok _ -> Alcotest.fail "empty nuclides must fail");
  let unsorted_two =
    [ List.nth Burnup_inventory.catalog 1; List.nth Burnup_inventory.catalog 0 ]
  in
  let bad_order =
    { (Burnup_inventory.default_config_spec Jeff33) with nuclides = unsorted_two }
  in
  (match Burnup_inventory.emit_config_json bad_order with
   | Error _ -> ()
   | Ok _ -> Alcotest.fail "unsorted nuclides must fail");
  let bad_mf7 =
    { (Burnup_inventory.default_config_spec Jeff33) with
      thermal_mf7 = { enabled = true; moderators = [ "H2O" ]; max_upscatter_ev = -1.0 }
    }
  in
  match Burnup_inventory.emit_config_json bad_mf7 with
  | Error _ -> ()
  | Ok _ -> Alcotest.fail "negative max_upscatter_ev must fail"
;;

let test_scalar_bayesian_update () =
  let v_prior = 0.04 in
  let s = 1.75 in
  let v_exp = 0.015 in
  let y = 0.012 in
  let expected_var_post = 1.0 /. ((1.0 /. v_prior) +. (s *. s /. v_exp)) in
  let expected_dx = s *. v_prior /. ((s *. s *. v_prior) +. v_exp) *. y in
  let res =
    unwrap_cov
      (Posterior_cov.assimilate_matrix
         ~c_prior:[| v_prior |]
         ~sensitivity:[| s |]
         ~c_exp:[| v_exp |]
         ~residual:[| y |]
         ~n_params:1
         ~n_exp:1
         ())
  in
  Alcotest.(check bool)
    (Printf.sprintf
       "scalar var_post %.15e matches exact %.15e"
       res.c_post.(0)
       expected_var_post)
    true
    (Float.abs (res.c_post.(0) -. expected_var_post) < 1e-14);
  Alcotest.(check bool)
    "scalar posterior strictly smaller than prior"
    true
    (res.c_post.(0) < v_prior);
  Alcotest.(check bool)
    (Printf.sprintf
       "scalar delta_x %.15e matches exact %.15e"
       res.delta_x.(0)
       expected_dx)
    true
    (Float.abs (res.delta_x.(0) -. expected_dx) < 1e-14);
  Alcotest.(check bool)
    "scalar L L^T exact"
    true
    (Covariance.max_abs_llt_error res.factor res.c_post 1 < 1e-14)
;;

let test_multigroup_posterior_update_and_psd () =
  let n = 6 in
  let m = 3 in
  (* Construct strictly PD correlated prior C_prior = 0.01 * (I + 0.35 * cos). *)
  let c_prior = Array.make (n * n) 0.0 in
  for i = 0 to n - 1 do
    for j = 0 to n - 1 do
      let base =
        if i = j
        then 0.025 +. (0.004 *. float_of_int i)
        else 0.004 *. Float.cos (float_of_int (i - j))
      in
      c_prior.((i * n) + j) <- base
    done
  done;
  (* 3 integral experiments with distinct sensitivities across the 6 parameters. *)
  let sensitivity =
    [| 0.8
     ; 0.3
     ; -0.1
     ; 0.4
     ; 0.0
     ; 0.2
     ; 0.1
     ; 0.9
     ; 0.5
     ; 0.0
     ; -0.3
     ; 0.1
     ; -0.2
     ; 0.2
     ; 0.7
     ; 0.6
     ; 0.5
     ; -0.4
    |]
  in
  let c_exp = [| 0.004; 0.0005; 0.0; 0.0005; 0.003; -0.0003; 0.0; -0.0003; 0.005 |] in
  let residual = [| 0.005; -0.003; 0.002 |] in
  let res =
    unwrap_cov
      (Posterior_cov.assimilate_matrix
         ~c_prior
         ~sensitivity
         ~c_exp
         ~residual
         ~n_params:n
         ~n_exp:m
         ())
  in
  let mutable tr_prior = 0.0 in
  let mutable tr_post = 0.0 in
  for i = 0 to n - 1 do
    let dp = c_prior.((i * n) + i) in
    let dq = res.c_post.((i * n) + i) in
    tr_prior <- tr_prior +. dp;
    tr_post <- tr_post +. dq;
    Alcotest.(check bool)
      (Printf.sprintf "diag(C_post)[%d]=%.6e <= diag(C_prior)=%.6e" i dq dp)
      true
      (dq <= dp +. 1e-15);
    Alcotest.(check bool) (Printf.sprintf "diag(C_post)[%d] >= 0" i) true (dq >= 0.0)
  done;
  Alcotest.(check bool) "trace strictly reduced" true (tr_post < tr_prior);
  for i = 0 to n - 1 do
    for j = i + 1 to n - 1 do
      Alcotest.(check bool)
        "posterior symmetric"
        true
        (Float.abs (res.c_post.((i * n) + j) -. res.c_post.((j * n) + i)) < 1e-14);
      Alcotest.(check (float 0.0))
        "factor strictly lower triangular"
        0.0
        res.factor.((i * n) + j)
    done
  done;
  let w, _v = unwrap_cov (Covariance.sym_eigen res.c_post n) in
  let min_eig = Array.fold_left Float.min Float.infinity w in
  Alcotest.(check bool)
    (Printf.sprintf "posterior PSD min_eig=%.3e >= -1e-13" min_eig)
    true
    (min_eig >= -1e-13);
  let llt_err = Covariance.max_abs_llt_error res.factor res.c_post n in
  Alcotest.(check bool)
    (Printf.sprintf "L L^T error=%.3e < 1e-12" llt_err)
    true
    (llt_err < 1e-12);
  Alcotest.(check int) "delta_x length matches n_params" n (Array.length res.delta_x);
  Alcotest.(check bool)
    "non-zero residual produces non-zero delta_x"
    true
    (Array.exists (fun x -> Float.abs x > 1e-9) res.delta_x)
;;

let test_singular_and_invalid_fail_closed () =
  (* Duplicate rows in S with zero C_exp produce singular innovation matrix. *)
  (match
     Posterior_cov.assimilate_matrix
       ~c_prior:[| 1.0; 0.0; 0.0; 1.0 |]
       ~sensitivity:[| 1.0; 0.0; 1.0; 0.0 |]
       ~c_exp:[| 0.0; 0.0; 0.0; 0.0 |]
       ~n_params:2
       ~n_exp:2
       ()
   with
   | Error _ -> ()
   | Ok _ -> Alcotest.fail "singular innovation matrix must fail closed");
  (* Indefinite C_exp dominating tiny prior produces non-PSD innovation matrix. *)
  (match
     Posterior_cov.assimilate_matrix
       ~c_prior:[| 1e-6; 0.0; 0.0; 1e-6 |]
       ~sensitivity:[| 1.0; 0.0; 0.0; 1.0 |]
       ~c_exp:[| 0.01; 0.05; 0.05; 0.01 |]
       ~n_params:2
       ~n_exp:2
       ()
   with
   | Error _ -> ()
   | Ok _ -> Alcotest.fail "indefinite innovation matrix must fail closed");
  (* Zero innovation matrix must fail closed. *)
  (match
     Posterior_cov.assimilate_matrix
       ~c_prior:[| 0.0 |]
       ~sensitivity:[| 1.0 |]
       ~c_exp:[| 0.0 |]
       ~n_params:1
       ~n_exp:1
       ()
   with
   | Error _ -> ()
   | Ok _ -> Alcotest.fail "zero innovation matrix must fail closed");
  (* Non-finite input must fail closed. *)
  (match
     Posterior_cov.assimilate_matrix
       ~c_prior:[| Float.nan |]
       ~sensitivity:[| 1.0 |]
       ~c_exp:[| 0.1 |]
       ~n_params:1
       ~n_exp:1
       ()
   with
   | Error _ -> ()
   | Ok _ -> Alcotest.fail "NaN c_prior must fail closed");
  (* Dimension mismatch must fail closed. *)
  match
    Posterior_cov.assimilate_matrix
      ~c_prior:[| 1.0; 0.0; 0.0; 1.0 |]
      ~sensitivity:[| 1.0 |]
      ~c_exp:[| 0.1 |]
      ~n_params:2
      ~n_exp:1
      ()
  with
  | Error _ -> ()
  | Ok _ -> Alcotest.fail "sensitivity shape mismatch must fail closed"
;;

let test_apply_posterior_to_bundle () =
  let u235 = make_nuclide_id ~z:92 ~a:235 ~isomer:0 in
  let u238 = make_nuclide_id ~z:92 ~a:238 ~isomer:0 in
  let pu239 = make_nuclide_id ~z:94 ~a:239 ~isomer:0 in
  let make_cov zai diag : Types.nuclide_covariance =
    let cl = unwrap_cov (Covariance.psd_clip [| diag; 0.0; 0.0; diag |] 2) in
    let f = Covariance.factor_of_clip cl 2 in
    { zai
    ; reactions = [| 102 |]
    ; n_groups = 2
    ; rel_cov = cl.clipped
    ; factor = f.l
    ; clip_frobenius_rel = cl.frobenius_rel
    }
  in
  let cov_u238 = make_cov u238 0.04 in
  let cov_u235 = make_cov u235 0.02 in
  let bundle =
    make_dummy_bundle ~zais:[ u235; u238 ] ~n_groups:2 ~covariances:[| cov_u238 |]
  in
  let upd_u235 =
    unwrap_cov
      (Posterior_cov.assimilate_nuclide
         ~prior:cov_u235
         ~sensitivity:[| 1.0; 0.0 |]
         ~c_exp:[| 0.02 |]
         ~residual:[| 0.01 |]
         ~n_exp:1
         ())
  in
  Alcotest.(check bool)
    "u235 posterior variance halved"
    true
    (Float.abs (upd_u235.cov.rel_cov.(0) -. 0.01) < 1e-14);
  let b1 =
    unwrap_cov (Posterior_cov.apply_posterior_to_bundle ~bundle ~posterior:upd_u235.cov)
  in
  Alcotest.(check int)
    "inserted covariance yields 2 entries"
    2
    (Array.length b1.covariances);
  Alcotest.(check int)
    "ascending ZAI first = U-235"
    922350
    (Nuclide_id.to_int b1.covariances.(0).zai);
  Alcotest.(check int)
    "ascending ZAI second = U-238"
    922380
    (Nuclide_id.to_int b1.covariances.(1).zai);
  let cov_u238_new = make_cov u238 0.01 in
  let b2 =
    unwrap_cov
      (Posterior_cov.apply_posterior_to_bundle ~bundle:b1 ~posterior:cov_u238_new)
  in
  Alcotest.(check int)
    "replacing existing ZAI keeps 2 entries"
    2
    (Array.length b2.covariances);
  Alcotest.(check bool)
    "replaced U-238 variance updated"
    true
    (Float.abs (b2.covariances.(1).rel_cov.(0) -. 0.01) < 1e-14);
  let cov_pu239 = make_cov pu239 0.03 in
  (match Posterior_cov.apply_posterior_to_bundle ~bundle:b2 ~posterior:cov_pu239 with
   | Error (Atome_error.Covariance.Attach_unknown_zai 942390) -> ()
   | _ -> Alcotest.fail "unknown ZAI must return Attach_unknown_zai 942390");
  let wrong_g : Types.nuclide_covariance =
    { zai = u235
    ; reactions = [| 102 |]
    ; n_groups = 1
    ; rel_cov = [| 0.01 |]
    ; factor = [| 0.1 |]
    ; clip_frobenius_rel = 0.0
    }
  in
  match Posterior_cov.apply_posterior_to_bundle ~bundle:b2 ~posterior:wrong_g with
  | Error (Atome_error.Covariance.Attach_cov_group_mismatch _) -> ()
  | _ -> Alcotest.fail "mismatched n_groups must return Attach_cov_group_mismatch"
;;

(* - suite section - *)

let suite : unit Alcotest.test_case list =
  [ "catalog_counts_and_ordering", `Quick, test_catalog_counts_and_ordering
  ; "all_libraries_mats_and_filenames", `Quick, test_all_libraries_mats_and_filenames
  ; "multi_library_json_config", `Quick, test_multi_library_json_config
  ; "scalar_bayesian_update", `Quick, test_scalar_bayesian_update
  ; ( "multigroup_posterior_update_and_psd"
    , `Quick
    , test_multigroup_posterior_update_and_psd )
  ; "singular_and_invalid_fail_closed", `Quick, test_singular_and_invalid_fail_closed
  ; "apply_posterior_to_bundle", `Quick, test_apply_posterior_to_bundle
  ]
;;
