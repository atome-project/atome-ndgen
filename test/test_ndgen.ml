(* SPDX-License-Identifier: MIT *)

(** Top-level Alcotest runner assembling the module-bounded atome-ndgen test suites. Each
    suite validates one clear library boundary (units, ENDF records, GENDF, ERRORR +
    covariances, SPH, collapse, bundle I/O + validation, and domain parallelism). *)

(* -------------------------------------------------------------------------- *)
(* - main section - *)
(* -------------------------------------------------------------------------- *)

let () =
  Alcotest.run
    "atome-ndgen"
    [ "atome_units", Test_atome_units.suite
    ; "endf_records_and_mf", Test_endf.suite
    ; "broadr_and_purr", Test_broadr_purr.suite
    ; "mf456_and_ce", Test_mf456_ce.suite
    ; "groupr_errorr_native", Test_groupr_errorr.suite
    ; "thermr_heatr_gaminr", Test_thermr_heatr.suite
    ; "burnup_posterior_cov", Test_burnup_posterior.suite
    ; "gendf", Test_gendf.suite
    ; "errorr_and_covariance", Test_covariance.suite
    ; "sph_and_openmc", Test_sph.suite
    ; "collapse", Test_collapse.suite
    ; "subgroup", Test_subgroup.suite
    ; "bundle_io_and_validate", Test_bundle_io.suite
    ; "oxcaml_parallel", Test_par.suite
    ; "atg_compress", Test_atg_compress.suite
    ; "logging", Test_log.suite
    ]
;;
