# Bridge Map — theorem-to-artifact bijection (`atome-ndgen`)

Machine-checked by `scripts/check_bridge_map.sh`: exact **`21/21`** `L1 Rocq` theorem bijection across this map, `scripts/check_rocq_assumptions.sh` (fail-closed `Print Assumptions`), and `rocq/theories/*.v`, plus verification that every backticked artifact path (`*.v` / `*.ml` / `*.mli` / `*.c` / `*.sh`) exists on disk and every row id (`| ND-...`) is unique.

**Status:** All **`21` `L1` Rocq theorems (`ND-5`)**, all **`8` `L2` OxCaml rows**, and all **`6` `L3`/gate rows** (including `Schema 3.0.0-ce` HDF5 I/O, `build-ce`, `build-native-mg`, `M30` `MF=7`/`THERMR`/`HEATR`/`GAMINR`, `M35` 180-nuclide burnup inventory & GLLS posterior covariance, `lib/atome_bundle/hdf5_stubs.c`, and parity scripts) are **active** offline. The `M11` package/CLI rename (`atome_service_a` → `atome-ndgen`) is complete. External `JEFF-3.3`/`NJOY2016`/`OpenMC-ACE` parity runs remain pending. Detailed functional and schema specifications are documented in [`NJOY-MVP-SPEC.md`](NJOY-MVP-SPEC.md).

| Id | Theorem / Contract | Layer | Artifact(s) | Status |
| :--- | :--- | :--- | :--- | :--- |
| ND-INT-1 | `interp_linlin_bounds` | L1 Rocq | `rocq/theories/L1_ND_Interp.v` | active |
| ND-INT-2 | `interp_linlin_error_flt` | L1 Rocq | `rocq/theories/L1_ND_Interp.v` | active |
| ND-INT-3 | `adaptive_thinning_error_bound` | L1 Rocq | `rocq/theories/L1_ND_Interp.v` | active |
| ND-INT-4 | `Endf_record` fuzz, `Endf_tab` `INT=1..5` & `Reconr` contract | L2 OxCaml | `lib/atome_endf/endf_record.ml`, `lib/atome_endf/endf_tab.ml`, `lib/atome_endf/endf_tab.mli`, `lib/atome_endf/reconr.ml`, `lib/atome_endf/reconr.mli`, `test/test_endf.ml` | active |
| ND-RES-1 | `slbw_mlbw_nonneg` | L1 Rocq | `rocq/theories/L1_ND_Resonance.v` | active |
| ND-RES-2 | `reich_moore_unitarity` | L1 Rocq | `rocq/theories/L1_ND_Resonance.v` | active |
| ND-RES-3 | `resonance_channel_closure` | L1 Rocq | `rocq/theories/L1_ND_Resonance.v` | active |
| ND-RES-4 | `ENDF-6` `MF=1/MT=458`, `MF=2` (`SLBW`/`MLBW`/`RM`/`LRF=7`/`LRU=2`), `MF=3` & `MF=8` typing | L2 OxCaml | `lib/atome_endf/mf1_mt458.ml`, `lib/atome_endf/mf2_resonance.ml`, `lib/atome_endf/mf2_resonance.mli`, `lib/atome_endf/mf3_xs.ml`, `lib/atome_endf/mf3_xs.mli`, `lib/atome_endf/mf8_mt457.ml`, `lib/atome_endf/mf8_mt454_459.ml` | active |
| ND-DOP-1 | `sigma1_positivity` | L1 Rocq | `rocq/theories/L1_ND_Doppler.v` | active |
| ND-DOP-2 | `sigma1_inv_v_conservation` | L1 Rocq | `rocq/theories/L1_ND_Doppler.v` | active |
| ND-DOP-3 | `sigma1_semigroup_composition` | L1 Rocq | `rocq/theories/L1_ND_Doppler.v` | active |
| ND-DOP-4 | Phantom units, `Njoy_pipeline` & native `BROADR` (`SIGMA1`) contract | L2 OxCaml | `lib/atome_units/atome_units.ml`, `lib/atome_endf/njoy_pipeline.mli`, `lib/atome_endf/broadr.ml`, `lib/atome_endf/broadr.mli`, `test/test_atome_units.ml`, `test/test_broadr_purr.ml` | active |
| ND-PT-1 | `prob_table_normalized` | L1 Rocq | `rocq/theories/L1_ND_ProbTable.v` | active |
| ND-PT-2 | `prob_table_monotone_bands` | L1 Rocq | `rocq/theories/L1_ND_ProbTable.v` | active |
| ND-PT-3 | `bondarenko_moment_bounds` | L1 Rocq | `rocq/theories/L1_ND_ProbTable.v` | active |
| ND-PT-4 | Native `PURR` (`SplitMix64`) & Bondarenko `PCHIP`/`PAV` compression checks | L2 OxCaml | `lib/atome_endf/purr.ml`, `lib/atome_endf/purr.mli`, `lib/atome_bundle/atg_compress.ml`, `lib/atome_bundle/subgroup.ml`, `test/test_broadr_purr.ml`, `test/test_atg_compress.ml` | active |
| ND-GRP-1 | `group_collapse_rate_conserved` | L1 Rocq | `rocq/theories/L1_ND_GroupCollapse.v` | active |
| ND-GRP-2 | `scatter_p0_sum_closure` | L1 Rocq | `rocq/theories/L1_ND_GroupCollapse.v` | active |
| ND-GRP-3 | `bondarenko_pav_monotone` | L1 Rocq | `rocq/theories/L1_ND_GroupCollapse.v` | active |
| ND-GRP-4 | Native `GROUPR`, directed `Group_idx.{src,dst}` & multiregion collapse | L2 OxCaml | `lib/atome_endf/groupr.ml`, `lib/atome_endf/groupr.mli`, `lib/atome_bundle/collapse.ml`, `lib/atome_bundle/collapse.mli`, `test/test_collapse.ml`, `test/test_groupr_errorr.ml` | active |
| ND-GRP-5 | `GENDF` closure & bundle validation gate | L2 OxCaml | `lib/atome_bundle/validate.ml`, `lib/atome_bundle/validate.mli`, `lib/atome_endf/gendf.ml` | active |
| ND-COV-1 | `cov_symmetry_preserved` | L1 Rocq | `rocq/theories/L1_ND_Covariance.v` | active |
| ND-COV-2 | `psd_clip_frobenius_optimal` | L1 Rocq | `rocq/theories/L1_ND_Covariance.v` | active |
| ND-COV-3 | `cholesky_reconstruction_bound` | L1 Rocq | `rocq/theories/L1_ND_Covariance.v` | active |
| ND-COV-4 | `MF=31/33/35` parser, `ERRORR_native` & PSD/Cholesky error guards | L2 OxCaml | `lib/atome_endf/mf3x_cov.ml`, `lib/atome_endf/mf3x_cov.mli`, `lib/atome_endf/errorr_native.ml`, `lib/atome_endf/errorr_native.mli`, `lib/atome_endf/errorr.ml`, `lib/atome_bundle/covariance.ml`, `test/test_covariance.ml`, `test/test_groupr_errorr.ml` | active |
| ND-COV-5 | JSON `region_mixtures` & typed config validation | L2 OxCaml | `lib/atome_bundle/pipeline_config.ml`, `lib/atome_bundle/pipeline_config.mli`, `test/test_ndgen.ml` | active |
| ND-CE-1 | `zai_encode_decode_bijective` | L1 Rocq | `rocq/theories/L1_ND_SchemaCe.v` | active |
| ND-CE-2 | `union_grid_monotone_superset` | L1 Rocq | `rocq/theories/L1_ND_SchemaCe.v` | active |
| ND-CE-3 | `ce_reaction_sum_sound` | L1 Rocq | `rocq/theories/L1_ND_SchemaCe.v` | active |
| ND-CE-4 | `MF=1` nubar, `MF=4/5/6`, `Schema 3.0.0-ce` HDF5 I/O & native pipelines (`build-ce`, `build-native-mg`) | L3 / Gate | `lib/atome_endf/mf1_nubar.ml`, `lib/atome_endf/mf1_nubar.mli`, `lib/atome_endf/mf4_angle.ml`, `lib/atome_endf/mf4_angle.mli`, `lib/atome_endf/mf5_energy.ml`, `lib/atome_endf/mf5_energy.mli`, `lib/atome_endf/mf6_correlated.ml`, `lib/atome_endf/mf6_correlated.mli`, `lib/atome_bundle/ce_types.ml`, `lib/atome_bundle/ce_types.mli`, `lib/atome_bundle/ce_validate.ml`, `lib/atome_bundle/ce_validate.mli`, `lib/atome_bundle/ce_writer.ml`, `lib/atome_bundle/ce_writer.mli`, `lib/atome_bundle/ce_reader.ml`, `lib/atome_bundle/ce_reader.mli`, `lib/atome_bundle/native_pipeline.ml`, `lib/atome_bundle/native_pipeline.mli`, `test/test_mf456_ce.ml` | active |
| ND-THM-1 | `M30`: `MF=7` `S(alpha,beta)`, `THERMR` thermal upscatter (`XMAS-172`/`SHEM-361`, `Schema 3.0.0`) & `HEATR`/`GAMINR` KERMA/DPA/photon production | L3 / Gate | `lib/atome_endf/mf7_thermal.ml`, `lib/atome_endf/mf7_thermal.mli`, `lib/atome_endf/thermr.ml`, `lib/atome_endf/thermr.mli`, `lib/atome_endf/heatr_gaminr.ml`, `lib/atome_endf/heatr_gaminr.mli`, `test/test_thermr_heatr.ml` | active |
| ND-INV-1 | `M35`: `180`-nuclide burnup inventory (`JEFF-3.3`/`JEFF-4.0`/`ENDF/B-VIII.1`/`JENDL-5`), multi-library config CLI & GLLS posterior covariance assimilation | L3 / Gate | `lib/atome_bundle/burnup_inventory.ml`, `lib/atome_bundle/burnup_inventory.mli`, `lib/atome_bundle/posterior_cov.ml`, `lib/atome_bundle/posterior_cov.mli`, `test/test_burnup_posterior.ml` | active |
| ND-FFI-1 | `lib/atome_bundle/hdf5_stubs.c` ABI asserts, GC & untimed SHA-256 | L3 C-FFI | `lib/atome_bundle/hdf5_stubs.c`, `lib/atome_bundle/hdf5.ml`, `test/test_bundle_io.ml` | active |
| ND-FFI-2 | `NJOY2016` module parity benchmark harness | L3 Oracle | `scripts/bench_njoy_parity.sh` | active |
| ND-FFI-3 | `JEFF-3.3` + `SPH` end-to-end pipeline & deck emitter | L3 Oracle | `scripts/colab_jeff33_pipeline.sh`, `lib/atome_bundle/external_decks.ml` | active |

**Count:** 35 rows (`21` Rocq L1 + `8` OxCaml/QCheck L2 + `6` L3/gate).
Locked by `scripts/check_bridge_map.sh`; update this map whenever new modules or theorems land.
