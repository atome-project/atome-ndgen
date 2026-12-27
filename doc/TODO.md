# Implementation TODO — `atome-ndgen`

Actionable, milestone-ordered checklist for turning **`atome-ndgen`** into a standalone, Fortran-free **`NJOY2016` replacement** emitting both **`Schema 2.0/2.1` multigroup** (`atome-nuclear`) and **`Schema 3.x-CE` continuous-energy** (`atome-mc`) HDF5 bundles.

For the full functional & schema specification, see [`NJOY-MVP-SPEC.md`](NJOY-MVP-SPEC.md); for verification obligations, see [`PROOF-LAYERS.md`](PROOF-LAYERS.md) and [`BRIDGE-MAP.md`](BRIDGE-MAP.md); for numeric pass/fail gates, see [`ROADMAP-VALIDATION-THRESHOLDS.md`](ROADMAP-VALIDATION-THRESHOLDS.md).

---

## Current Offline Baseline & Local Dev Loop

All offline implementation tracks (Tracks 0–6) and Layer 1 Rocq proofs (`21/21` headline theorems, `217 Qed.`) are complete; only external `JEFF-3.3` / `NJOY2016` / `OpenMC-ACE` parity runs remain pending.

- Zero external dependencies required to run the full offline verification suite.
- Preserves the live **`116/116`** OxCaml + `QCheck` test baseline (including `zero_alloc_unboxed_kernels`) and `atome-ndgen 0.1.0` CLI output.

```bash
# Inner dev loop (OxCaml 5.4.0+ox switch):
export OPAM_SWITCH=/Users/ugo/Info_projet_perso/projects/atome/service_a
make test
make fmt-check
make check-all
make check-rocq-all
```

---

## Track 0 — `ND-1a`: Lightweight Offline `ENDF-6` Foundation & `RECONR` Prototype *(Complete)*

### 0.1 `TAB1`/`TAB2` & `INT=1..5` Interpolation (`lib/atome_endf/endf_tab.ml{,i}`)
- [x] Add `Atome_error.Endf_tab` closed variant (`: immutable_data`) for malformed `NBT`/`INT`, non-ascending `x`, out-of-range queries, and invalid interpolation codes.
- [x] Implement `parse_tab1_tape`, `parse_tab2_tape`, verified binary-search bracket lookup, and exact `INT=1..5` evaluation (`histogram`, `lin-lin`, `lin-log`, `log-lin`, `log-log`).
- [x] Add `QCheck` property tests: monotonicity preservation, exact knot recovery, out-of-range rejection, and convex bounds for `INT=1..5`.

### 0.2 `MF=3` Pointwise Section Parser (`lib/atome_endf/mf3_xs.ml{,i}`)
- [x] Parse `MF=3` headers (`QM`, `QI`, `LR`) and `TAB1` pointwise cross-section tables from `Endf_record.tape`.
- [x] Implement deterministic sorted union-grid merging across reactions with explicit tolerance clamping and endpoint snapping (`MT=1` excluded from summed total when partials exist).
- [x] Add compact synthetic `MF=3` test fixtures under `test/fixtures/` and unit tests covering elastic, capture, fission, and threshold reactions.

### 0.3 `MF=2/MT=151` `SLBW` & `MLBW` Parser/Evaluator (`lib/atome_endf/mf2_resonance.ml{,i}`)
- [x] Parse `MF=2/MT=151` resolved-resonance parameters (`LRU=1`, `LRF=1` `SLBW` and `LRF=2` `MLBW`) and scattering radius `AP` (preserving `NAPS=0` vs `NAPS=1`, `AWR`, and `ABN`).
- [x] Implement hard-sphere phase shifts `phi_l` (continuous `atan2` for `l=2`), penetrabilities `P_l`, and shift factors `S_l` for `l = 0, 1, 2`.
- [x] Add analytic single s-wave (`l=0`) resonance tests verifying peak value, half-width `Gamma/2`, pure-elastic unitarity, `MLBW == SLBW` single-resonance identity, two-resonance coherent `MLBW` interference, and asymptotic potential-scattering limit `4*pi*a^2`.

### 0.4 Adaptive Linearizer & `RECONR` Prototype (`lib/atome_endf/reconr.ml{,i}`)
- [x] Implement recursive halving linearization to `err = 0.001` (`INT=2`) combining `SLBW`/`MLBW` resonances with `MF=3` background tables (`Reconr.reconstruct_resolved`).
- [x] Verify exact channel closure `sigma_t(E) = sum partials` on reconstruction knots and non-negativity/finiteness checks (fail-closed at `max_depth`).
- [x] Add `QCheck` tests: midpoint error `<= err`, strict energy monotonicity, and non-negativity on admissible inputs.

### 0.5 Lightweight CLI Smoke Check (`lib/atome_bundle/cli.ml`)
- [x] Add `reconr-check` subcommand verifying combined synthetic `MF=2` (`SLBW` + `MLBW`) + `MF=3` reconstruction offline without altering `atome-ndgen version` (`atome-ndgen 0.1.0`).
- [x] Confirm `make check-all` passes cleanly (`116/116` tests, dev build warnings-as-errors, `dune build @fmt`, `check-ocaml-style`, `check-rocq-style`, `check-axioms-strict`, `check-bridge-map`).

---

## Track 1 — `ND-1b`: Full `RECONR` (`Reich–Moore`, `LRF=7`, `NJOY2016` Parity)

- [x] Implement `LRF=3` (`Reich-Moore`) complex channel-matrix evaluator (needed for `U-235`, `U-238`, `Pu-239`, `Pu-240`).
- [x] Implement `LRF=7` (`R-Matrix Limited`) evaluator for modern `JEFF-3.3` / `ENDF/B-VIII.1` structural/light nuclides (including incident elastic pair target spin extraction).
- [x] Add structured `LRU=2` URR parsing (`LRF=1 LFW=0/1`, `LRF=2`) and optional knot thinning (`Reconr.thin_grid`, `Reconr.thin_nuclide`) preserving `<= err` relative error.
- [ ] Cross-check all `22` `JEFF-3.3` Superphénix nuclides against `NJOY2016 RECONR` (`< 0.05%` pointwise, `< 0.01%` resonance integral). *(JEFF-3.3 v8b Colab run reached +22.9 pcm vs NJOY2016 on 3D 919-SA Superphénix and +0.5/+43.0/+71.0 pcm CE+URR parity in OpenMC 0.15.3; remaining: < 10 pcm closure, MF=32 resonance-parameter covariances, 8-nuclide ACE cross-validation, and Level 3 export-openmc-h5)*

---

## Track 2 — `ND-2`: Native `BROADR` Exact `SIGMA1` Doppler Broadening

- [x] Implement `lib/atome_endf/broadr.ml{,i}` with exact piecewise-linear Cullen-Weisbin kernel (`erf`/`erfc` + cancellation-free asymptotic tail expansion).
- [x] Match `NJOY2016` `broadr` parameters (`err = 0.001`, `emax = 2.0e6 eV`, arbitrary ascending `temp_grid_k` in `293.6–2500 K`).
- [x] Verify exact `1/v` cross-section invariance, semigroup composition (`T0 -> T1 -> T2` vs `T0 -> T2`), and `Par` domain parallelism across `(nuclide, T)` (`test/test_broadr_purr.ml`).
- [ ] Pass `< 0.05%` pointwise parity vs `NJOY2016 BROADR` across all `22` `JEFF-3.3` nuclides. *(JEFF-3.3 v8b Colab run reached +22.9 pcm vs NJOY2016 on 3D 919-SA Superphénix and +0.5/+43.0/+71.0 pcm CE+URR parity in OpenMC 0.15.3; remaining: < 10 pcm closure, MF=32 resonance-parameter covariances, 8-nuclide ACE cross-validation, and Level 3 export-openmc-h5)*

---

## Track 3 — `ND-3`: Native `PURR`, `MF=4/5/6` & **Schema `3.x-CE`** (Unblocks `atome-mc` `MC-2`)

- [x] Implement `lib/atome_endf/purr.ml{,i}` with deterministic counter-based `SplitMix64` (matching `atome-core` `C19` / `atome-mc` `L1_MC_Prng.v`), `20` probability bands, `64` resonance ladders, and Porter-Thomas/Wigner sampling.
- [x] Implement `mf1_nubar.ml{,i}`, `mf4_angle.ml{,i}`, `mf5_energy.ml{,i}` (incl. `MT=455` delayed fission spectra), and `mf6_correlated.ml{,i}` (`LAW=1,2,6,7`).
- [x] Implement `lib/atome_bundle/ce_{types,validate,writer,reader}.ml{,i}` emitting deterministic SHA-256-sealed `Schema 3.0.0-ce` bundles (including `nubar`, `mf4`, `mf5`, `mf6` round-trip) via `build-ce`.
- [ ] Pass `<= 0.1%` URR self-shielding parity vs `NJOY2016 PURR` across `[1, 1e10]` barn dilutions. *(JEFF-3.3 v8b Colab run reached +22.9 pcm vs NJOY2016 on 3D 919-SA Superphénix and +0.5/+43.0/+71.0 pcm CE+URR parity in OpenMC 0.15.3; remaining: < 10 pcm closure, MF=32 resonance-parameter covariances, 8-nuclide ACE cross-validation, and Level 3 export-openmc-h5)*
- [ ] Pass **`8`-nuclide cross-validation** against `atome-mc-data`'s independent `ACE` ingestion path (`U-238`, `Pu-239`, `U-235`, `Na-23`, `Fe-56`, `B-10`, `Li-6`, `Li-7`). *(JEFF-3.3 v8b Colab run reached +22.9 pcm vs NJOY2016 on 3D 919-SA Superphénix and +0.5/+43.0/+71.0 pcm CE+URR parity in OpenMC 0.15.3; remaining: < 10 pcm closure, MF=32 resonance-parameter covariances, 8-nuclide ACE cross-validation, and Level 3 export-openmc-h5)*

---

## Track 4 — `ND-4`: Native `GROUPR` + `ERRORR` (Fast-Spectrum `NJOY2016` MVP Complete)

- [x] Implement `lib/atome_endf/groupr.ml{,i}` (`iwt=4` analytic + `iwt=-4` 1D slowing-down flux calculator; `P0..P3` Gauss-Legendre elastic + `MF=6` continuum transfer matrices; `MT=259/452/455/456` + `MF=5/MT=455`) feeding existing `Collapse` + `Validate` + `Writer`.
- [x] Implement `lib/atome_endf/mf3x_cov.ml{,i}` and `errorr_native.ml{,i}` (`MF=31/33/35` incl. direct `MF=35` §35.2 `LIST`s, `LB=5` symmetric, `LB=6` rectangular, and `NC` `LTY=0` linear combinations) feeding existing `Covariance.psd_clip` + Cholesky packing.
- [x] Add `build-native-mg` CLI subcommand and `--no-njoy` flag to `scripts/colab_jeff33_pipeline.sh` (verified `--dry-run --no-njoy --skip-openmc`).
- [ ] Verify `<= 0.05%` multigroup XS parity, `<= 1e-4` covariance rel norm, `< 10 pcm` Superphénix reactivity parity, byte-identical macOS/Linux SHA-256, and `>= 10x` multicore speedup via `scripts/bench_njoy_parity.sh`. *(JEFF-3.3 v8b Colab run reached +22.9 pcm vs NJOY2016 on 3D 919-SA Superphénix and +0.5/+43.0/+71.0 pcm CE+URR parity in OpenMC 0.15.3; remaining: < 10 pcm closure, MF=32 resonance-parameter covariances, 8-nuclide ACE cross-validation, and Level 3 export-openmc-h5)*

---

## Track 5 — `ND-5`: Layer 1 Rocq Proofs (`AtomeNdgen`) & CI `rocq-replay` *(Complete)*

- [x] Discharge all `7` `rocq/theories/L1_ND_*.v` modules (`21` headline theorems, `217 Qed.`, `0 Admitted`, `0` custom axioms, concrete non-vacuity witnesses).
- [x] Replace scaffold guard in `scripts/check_rocq_assumptions.sh` with fail-closed `21/21` `Print Assumptions` audit (`1` closed, `20` stdlib-classical, `0` disallowed).
- [x] Upgrade `scripts/check_bridge_map.sh` to enforce exact `21/21` theorem bijection across `doc/BRIDGE-MAP.md`, `scripts/check_rocq_assumptions.sh`, and `rocq/theories/*.v`.
- [x] Upgrade CI `proof-scaffold` job to full `rocq-replay` on the locked `atome-rocq` package set (`dune build --root rocq`, `check_rocq_style.sh`, `check_rocq_axioms.sh --strict`, `check_rocq_assumptions.sh`, `check_rocq_switch.sh`, `check_bridge_map.sh`).

---

## Track 6 — `ND-6`: Post-MVP Full `NJOY2016` Replacement (`M11` / `M30` / `M35`)

- [x] **`M11` (`0.2.0`):** Coordinated package/CLI rename `atome_service_a` → `atome-ndgen` (opam package, public sub-libraries, `test_ndgen`, CLI help/version, scripts with `ATOME_SERVICE_A_BIN` fallback).
- [x] **`M30` (`0.8.0`, offline):** Native `Mf7_thermal` (`MF=7` `MT=2/4` `S(alpha,beta)` for `H2O`, `D2O`, graphite, `BeO`), `Thermr` (`XMAS-172`/`SHEM-361` grids, `Schema 3.0.0` thermal upscatter CSR with detailed balance), and `Heatr_gaminr` (KERMA `MT=301/443`, NRT Lindhard `MT=444`/DPA, `GAMINR` `MF=12/13/15`). *(external `JEFF-3.3`/`NJOY2016` parity run pending)*
- [x] **`M35` (`1.0.0`, offline):** `Burnup_inventory` (`180` unique strictly ascending nuclides across `JEFF-3.3`, `JEFF-4.0`, `ENDF/B-VIII.1`, `JENDL-5`), `inventory-info` & `emit-multilib-config` CLI subcommands, and `Posterior_cov` GLLS Bayesian posterior covariance assimilation. *(automated external multi-library data runs pending)*

---

## Parallel-Work Synchronization Matrix

| Parallel Repo | Does It Block `ND-1a`? | First Hand-Off Point |
| :--- | :---: | :--- |
| `atome-mc` | **No** | `MC-2` offline HDF5 (`Schema 3.0.0-ce`) + independent `AsciiAceReader` / `PathCrossValidator`, `MC-3` physics/Woodcock, and `MC-4` ICSBEP decks are offline-ready; external `8`-nuclide `JEFF-3.3` ACE vs `build-ce` cross-validation pending |
| `atome-core` | **No** | None at compile time (shares `SplitMix64` algorithm spec `C19` for `Purr` determinism) |
| `atome-nuclear` | **No** | `ND-4`: drop-in `Schema 2.0/2.1` MG bundles produced without Fortran `NJOY2016` (offline complete; external `JEFF-3.3` parity pending) |
| `atome-results` | **No** | `M11` rename (`atome-ndgen 0.1.0`) synced & verified (`6/6` `cross_language` + `make check-njoy-free-parity` dry-run + `9/9` PDFs green); live `< 10 pcm` `JEFF-3.3` parity pending |
