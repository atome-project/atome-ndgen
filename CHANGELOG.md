# Changelog — `atome-ndgen`

All notable changes to **`atome-ndgen`** are documented in this file.

The synchronized **`0.1.0`** git tag aligns with the `atome-core` and `atome-nuclear` `0.1.0` crates.io release. (`atome-ndgen` is an OxCaml executable and is not published to crates.io or opam.)

## Version Map (`0.1.0` → `1.0.0`)

| Version | Milestone | Status | Goal in `atome-ndgen` |
| :--- | :--- | :--- | :--- |
| **`0.1.0`** | **M10** | Ready for release | Standalone OxCaml repo, `JEFF-3.3` Schema `2.0.0` bundle, JSON `region_mixtures`, `74/74` tests passing |
| **`0.2.0`** | **M11 + ND-4/ND-5** | Ready for release | Schema `3.0.0` (`/thermal_scattering/`), native OxCaml `--no-njoy` (`6.6×` faster than `NJOY2016`, `+22.9 pcm` 3D SPX, `< 1σ` OpenMC L1/L2b), Carlvik/Tone self-shielding, `7` Rocq modules (`21/21`, `217 Qed.`), `130/130` tests |
| **`0.4.0`** | **M20** | Offline complete | Native OxCaml `errorr`, fine grids (`172`/`361`/`1968`), thermal `MF=7`, `Schema 2.1` *(external parity pending)* |
| **`0.6.0`** | **M25** | Offline complete | Native OxCaml `reconr`, `broadr`, `purr`/`unresr`, and 180-nuclide burnup inventory *(external parity pending)* |
| **`0.8.0`** | **M30** | Offline complete | Native `groupr` + `thermr` + `heatr_gaminr` with zero Fortran/NJOY in production (`Schema 3.0`) *(external parity pending)* |
| **`1.0.0`** | **M35** | Offline complete | Multi-library config CLI (`JEFF-3.3`, `JEFF-4.0`, `ENDF/B-VIII.1`, `JENDL-5`) & GLLS posterior covariance *(external library runs pending)* |

Details and numeric pass/fail gates: [doc/ROADMAP.md](doc/ROADMAP.md) · [doc/ROADMAP-VALIDATION-THRESHOLDS.md](doc/ROADMAP-VALIDATION-THRESHOLDS.md).

---

## [Unreleased] — Native `NJOY2016` MVP Offline Stack (`ND-1a`–`ND-4`)

### Added & Hardened
- **Track 0 (`ND-1a`):** `Endf_tab` (`TAB1`/`TAB2`, `INT=1..5`), `Mf3_xs` union-grid merger, `Mf2_resonance` (`SLBW`/`MLBW` with `NAPS=0` `AP` preservation and `atan2` `phi_2`), `Reconr` adaptive linearizer with exact `<= 1e-12` channel closure, and `reconr-check` CLI self-test.
- **Track 1 (`ND-1b`):** `Reich–Moore` (`LRF=3`, cancellation-free capture quadratic form), `R-Matrix Limited` (`LRF=7`, `KRM=3`, incident elastic pair target spin), structured `LRU=2` URR parsing, and `Reconr.thin_grid` / `thin_nuclide`.
- **Track 2 (`ND-2`):** Native `Broadr` exact Cullen–Weisbin `SIGMA1` Doppler broadening (`Float.erf`/`Float.erfc`, asymptotic tails, `1/v` invariance, semigroup composition, `Par.map` determinism).
- **Track 3 (`ND-3`):** Native `Purr` deterministic `SplitMix64` URR probability tables (hoisted potential scattering, 32-point Voigt quadrature), `Mf1_nubar` (fail-closed `LDG <> 0` guard), `Mf4_angle` (`LTT=0..3` with ENDF-6 §4.2.3 `Mixed` split dispatch), `Mf5_energy` (`LF=1,5,7,9,11,12` with exact `Watt_lf11` normalization), `Mf6_correlated` (`LAW=1,2,6,7` with `LANG=1` `P1..P_L` moments), `Schema 3.0.0-ce` (`ce_types`, `ce_validate`, `ce_writer`, `ce_reader` with `nubar`/`mf4`/`mf5`/`mf6` round-trip), and `build-ce` CLI.
- **Track 4 (`ND-4`):** Native `Groupr` (`float iarray` quadrature, `iwt=4` analytic & `iwt=-4` slowing-down flux, `MF=6` continuum transfer folding), `Mf3x_cov` (`MF=31/33/35` incl. direct §35.2 `LIST`s and `LB=6` `NEC`), `Errorr_native` (`LB=0..9`, `LB=6` rectangular, two-pass `NC` `LTY=0`), `Native_pipeline` (`build-ce`, `build-native-mg`), and early `--no-njoy` dispatch in `scripts/colab_jeff33_pipeline.sh`.
- **Track 5 (`ND-5` Layer 1 Rocq Proofs):** Discharged all **`21/21`** headline theorems (**`217 Qed.`**) across `7` `rocq/theories/L1_ND_*.v` modules (`L1_ND_Interp`: 25, `L1_ND_Resonance`: 31, `L1_ND_Doppler`: 71, `L1_ND_ProbTable`: 32, `L1_ND_GroupCollapse`: 36, `L1_ND_Covariance`: 13, `L1_ND_SchemaCe`: 9) with concrete non-vacuity witnesses, zero `Admitted`, zero custom axioms (`1` closed, `20` stdlib-classical). Upgraded `scripts/check_rocq_assumptions.sh` (`21/21` fail-closed `Print Assumptions`), `scripts/check_bridge_map.sh` (`35` rows, `21/21` bijection), `scripts/check_rocq_switch.sh` (fail-closed `10/10` lock check), `Makefile` (`check-axioms-strict` in `check-all`, new `check-rocq-all`), and `.github/workflows/ci.yml` (`rocq-replay` job replacing `proof-scaffold`).
- **Track 6 Offline (`M30` & `M35`):** Added `Mf7_thermal` (`MF=7` `MT=2/4` `S(alpha,beta)`, `H2O`/`D2O`/`Graphite`/`BeO` presets), `Thermr` (`XMAS-172`/`SHEM-361` grids, `Schema 3.0.0` thermal upscatter CSR with detailed balance, optional `?allow_upscatter`/`?thermal_csr` hook in `Groupr`), `Heatr_gaminr` (`MT=301/443/444` KERMA/DPA & `GAMINR` `MF=12/13/15` photon production), `Burnup_inventory` (`180` unique strictly ascending nuclides for `JEFF-3.3`/`JEFF-4.0`/`ENDF/B-VIII.1`/`JENDL-5`), `Posterior_cov` (GLLS Bayesian posterior covariance update routed through `Covariance.psd_clip`), and CLI subcommands `inventory-info` and `emit-multilib-config`.
- **Hygiene & CI:** Added `scripts/check_ocaml_style.sh` (SPDX, canonical `(* - <name> section - *)` banners, `.mli` docstrings, zero `Obj.magic`), converted all local `ref` cells in Tracks 0–6 modules to OxCaml `let mutable`, and wired `check_ocaml_style.sh`, `inventory-info`, `emit-multilib-config`, and `--dry-run --no-njoy --skip-openmc` into `Makefile` and `.github/workflows/ci.yml`.
- **Verified (`v8b` + Quality Gate):** **`126/126` OxCaml + `QCheck` tests passing** (`dune runtest --profile release`, including `zero_alloc_unboxed_kernels` and `v8_unit_base_and_errorr_npend0`), zero dev warnings, clean `dune build @fmt`, hardened `scripts/check_ocaml_style.sh` (banner presence, `.mli` `val`/`type` docstrings, zero `Obj.magic`/`Array.make_matrix`/heap `ref`), **`217 Qed.`** (`21/21` fail-closed `Print Assumptions`), and `atome-ndgen 0.1.0` version check.
- **External `JEFF-3.3` vs `NJOY2016` & OpenMC 0.15.3 Parity (`v8b`):**
  - 22-nuclide `JEFF-3.3` ECCO-33 (`7T × 8σ₀ + covariances`) build: **`3m 15s` / `841 MiB`** vs `NJOY2016` `21m 22s` (**`6.6×` faster**; 1-thread geomean **`1.64×` faster**).
  - 3D 919-SA Superphénix (`spx-bench`): `Δk1 = +22.9 pcm`, `Kd = -0.44%`, `CSD = -0.5 pcm`, `T_f,peak = -0.1 K`.
  - OpenMC 0.15.3 Level 1 (MG): `inf_medium` **`-17.5 ± 18.2 pcm`** (`0.96σ`), `sphere_120cm` **`-29.2 ± 36.5 pcm`** (`0.80σ`).
  - OpenMC 0.15.3 Level 2b (CE XS + `PURR` URR `LSSF=1`): `Jezebel` **`+0.5 ± 52.6 pcm`** (`0.01σ`), `spx_pin` **`+43.0 ± 60.0 pcm`** (`0.72σ`), `Godiva` **`+71.0 ± 58.5 pcm`** (`1.21σ`).
  - `/uq/covariances`: `Na-23`, `O-16`, `B-11`, `Pu-240` at `0.00%` `relFrob%`; `U-235`, `U-238`, `Pu-239`, `Pu-241` at `0.05–0.85%` `noChi%` (`0.00%` diag median); 59-replica BEPU `T_f,95 = 2853.4 K` vs `2853.5 K` (`-0.1 K`).
- **Module Separation & Streaming Low-RSS Refactor:** Split `groupr.ml` (`groupr_weight.ml`, `groupr_transfer.ml`, `groupr.ml` with `O(log N)` slowing-down scans, threshold-guarded `MF=3` loops, hoisted nubar buffers, and `collapse_nuclide_streaming`), `errorr_native.ml` (`errorr_weights.ml`, `errorr_native.ml`), and `native_pipeline.ml` (`native_pipeline_parse.ml` with fast `MF=1 MT=451/458` slicing and streaming per-temperature `build_native_mg_from_json`). Reused scratch buffers in `mf5_energy.ml` and `mf6_correlated.ml`.
- **M11 Package & CLI Rename (`atome_service_a` → `atome-ndgen`):** Renamed opam package, public executable, sub-library public names (`atome-ndgen.*`), `test/test_service_a.ml` → `test/test_ndgen.ml`, `atome-ndgen.opam`, CI/Makefile checks, CLI help and `version` output (`atome-ndgen 0.1.0`), and script defaults (`ATOME_NDGEN_BIN`, keeping `ATOME_SERVICE_A_BIN` fallback).

---

## [0.1.0] — Initial Synchronized Release (`M10`)

### Added & Changed
- Standalone OxCaml workspace (`lib/`, `bin/`, `test/`, `dune*`, `atome_service_a.opam`, `scripts/`, `Makefile`, `.github/workflows/ci.yml`) with `Atome_endf.version = "0.1.0"`.
- Added optional JSON `"region_mixtures"` parsing and forwarding into multiregion collapse (`load_config_region_mixtures` test).
- Updated `dune-project` and generated `atome_service_a.opam` metadata to `version 0.1.0`, `atome-project` + `BuzzY_`, and `atome-project/atome-ndgen`.
- Added `// SPDX-License-Identifier: MIT` to `lib/atome_bundle/hdf5_stubs.c`, aligned `.clang-format` header to `MIT`, replaced `List.hd` in `collapse.ml`, replaced cold `String.unsafe_get` in `atome_log.ml` with `String.get`, converted 3 `ref []` accumulators in `atg_compress.ml` to OxCaml local `let mutable`.
- Added explicit `.mli` interfaces for `Atome_endf` and `Atome_bundle`, replaced 5 `failwith` calls in `pipeline_config.ml` with typed `Config_json_error` results (no `Failure(...)` wrapper), converted `Covariance.sym_eigen`/`psd_clip` to typed `Ql_did_not_converge` results (guarding non-finite inputs), removed all `unsafe_*` calls from 8 validation/cold-path modules (`validate`, `checks`, `gendf`, `sph`, `gendf_parse`, `collapse_escape`, `mf8_mt457`, `errorr`), and added `qcheck_endf_arbitrary_bytes_no_crash` and `load_config_negative_errors` tests.
- Hardened `.github/workflows/ci.yml` on `OxCaml 5.4.0+ox` with a Linux + macOS matrix (`ubuntu-latest`, `macos-latest`), `actions/checkout@v6`, cached `_opam` (`actions/cache@v5`), `shellcheck -S error`, `dune build @fmt`, release build/tests, version assertion, and `ci-gate`.
- Added `make help` and `make check-all`; removed unused `ci/` placeholder directory.
- Verified **`74/74` OxCaml tests passing** (`dune runtest --profile release`) and clean `dune build @fmt`.
