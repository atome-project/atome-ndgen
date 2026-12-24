# Changelog — `atome-ndgen`

All notable changes to **`atome-ndgen`** are documented in this file.

The synchronized **`0.1.0`** git tag aligns with the `atome-core` and `atome-nuclear` `0.1.0` crates.io release. (`atome-ndgen` is an OxCaml executable and is not published to crates.io or opam.)

## Version Map (`0.1.0` → `1.0.0`)

| Version | Milestone | Status | Goal in `atome-ndgen` |
| :--- | :--- | :--- | :--- |
| **`0.1.0`** | **M10** | Ready for release | Standalone OxCaml repo, `JEFF-3.3` Schema `2.0.0` bundle, JSON `region_mixtures`, `74/74` tests passing |
| **`0.2.0`** | **M11** | Planned | Coordinated package rename `atome_service_a` → `atome-ndgen` (in sync with `atome-results`) |
| **`0.4.0`** | **M20** | Planned | Native OxCaml `errorr`, fine grids (`172`/`361`/`1968`), thermal `MF=7`, `Schema 2.1` |
| **`0.6.0`** | **M25** | Planned | Native OxCaml `reconr`, `broadr`, `unresr`, and 150–300 burnup nuclides |
| **`0.8.0`** | **M30** | Planned | Native `groupr` + `thermr` with zero Fortran/NJOY in production (`Schema 3.0`) |
| **`1.0.0`** | **M35** | Planned | Automated multi-library CI builds (`JEFF-3.3`, `JEFF-4.0`, `ENDF/B-VIII.1`, `JENDL-5`) |

Details and numeric pass/fail gates: [doc/ROADMAP.md](doc/ROADMAP.md) · [doc/ROADMAP-VALIDATION-THRESHOLDS.md](doc/ROADMAP-VALIDATION-THRESHOLDS.md).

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
