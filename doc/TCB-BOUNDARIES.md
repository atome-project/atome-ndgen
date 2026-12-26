# Threat Model & Trusted Computing Base (TCB) — `atome-ndgen`

Assurance boundaries, residual trust assumptions, explicit non-goals, hypothesis-preservation contracts, and **mandatory caveats** for everything verified inside `atome-ndgen`. Mirrors the discipline of `atome-core`, `atome-nuclear`, and `atome-mc`.

**Status:** All three layers are **active** offline — Layer 1 (`AtomeNdgen` Rocq: `7` modules, `21/21` headline theorems, `217 Qed.`), Layer 2 (OxCaml type/mode checks, `Validate`, **`116/116`** Alcotest/`QCheck` tests incl. `zero_alloc_unboxed_kernels`, `M30`, and `M35`), and baseline Layer 3 (`hdf5_stubs.c`, `Schema 3.0.0-ce`, `build-ce`/`build-native-mg`, `NJOY2016` parity scripts). External `JEFF-3.3`/`NJOY2016`/`OpenMC-ACE` parity runs remain pending.

---

## 1. Trusted Computing Base Matrix

| Component | Verification Mechanism | Assured Property | Residual TCB (Unproved) |
| :--- | :--- | :--- | :--- |
| Layer 1 (`rocq/theories/`, `AtomeNdgen`) | Rocq `9.3.1` + Flocq `4.2.2` + Interval `4.11.5`, isolated `atome-rocq` switch (`10/10` packages) *(active `ND-5`, `217 Qed.`)* | Interpolation/thinning bounds; resonance positivity/unitarity; `SIGMA1` conservation; prob-table normalization; collapse closure; PSD/Cholesky bounds; `ZAI`/union-grid invariants | Rocq kernel; stdlib classical-reals axioms (`1` closed, `20` stdlib-classical); specification fidelity between `.v` models and OxCaml code |
| Layer 2 (`lib/`, `test/`) | `OxCaml 5.4.0+ox` type/mode/zero-alloc checker + `Validate` + **`116/116`** Alcotest/`QCheck` tests *(active)* | Physical unit & `src`/`dst` separation; `@@ portable` domain isolation; closed `Atome_error.*`; structural/finiteness/normalization checks; arbitrary-byte fuzz resistance | OxCaml compiler & runtime; `Endf_record` hot-path `unsafe_*` relies on reviewed bounds & fuzzing (not deductive proof) |
| Layer 3 C-FFI (`hdf5_stubs.c`) | `static_assert` ABI checks, `-Wall -Wextra -Wpedantic`, stack/heap staging (`ATOME_H5_STACK_ELEMS`) & GC lock discipline, `test_bundle_io.ml` *(active)* | Safe OCaml↔HDF5 marshaling; deterministic byte-identical `bundle.h5` via `untimed_create_plist` | C compiler; external `libhdf5` library; OS filesystem |
| Layer 3 Differential Oracle | `scripts/bench_njoy_parity.sh` + `atome-mc` `8`-nuclide `ACE` cross-validation *(expanding `ND-1b..ND-4`)* | Numeric agreement with `NJOY2016` (`2016.80`) and independent `ACE` ingestion | Shared modeling assumptions if both codes share an evaluation defect |
| Provenance | `digestif` SHA-256 `manifest.json` seals *(active)* | Byte integrity of inputs and emitted bundles | SHA-256 collision resistance; integrity of downloaded raw ENDF-6 archives |
| Style & Scaffold Audits | `dune build @fmt`, `check_ocaml_style.sh`, `shellcheck -S error -x`, `check_rocq_style.sh`, `check_bridge_map.sh` *(active)* | Formatting, SPDX/banners/`.mli` docstrings, zero `Obj.magic`, strict shell hygiene, canonical 80-col Rocq banners, bridge-map integrity | — |

---

## 2. Explicit Non-Goals

1. **No proof of physical ENDF-6 evaluation accuracy.** Matching `NJOY2016` or proving mathematical properties of resonance/Doppler equations does not prove `JEFF-3.3` or `ENDF/B-VIII.1` matches nature.
2. **No deductive proof of OxCaml runtime code.** Unlike Creusot-verified Rust kernels, OxCaml modules rely on the type/mode checker, `Validate`, and `QCheck` property/fuzz tests.
3. **No verification of `libhdf5`, `NJOY2016`, or `OpenMC`.** External C/Fortran/C++ tools remain outside proof scope.
4. **No proof of statistical optimality of finite `PURR` ladder counts.** `L1_ND_ProbTable.v` verifies normalization/ordering for any finite table, not variance convergence of `64` ladders.
5. **No regulatory certification claim.** Verification strengthens assurance but does not replace nuclear safety-licensing qualification (e.g., ASME NQA-1 / ISO 19443).

---

## 3. Mandatory Mathematical & Nuclear-Data Caveats

Any report, paper, or downstream doc citing `atome-ndgen` results must preserve these qualifiers:

1. **Oracle parity != physical truth.** Agreement with `NJOY2016` proves algorithmic equivalence to the reference processor, not physical fidelity of the underlying evaluation.
2. **Linearization & `SIGMA1` bounds assume IEEE-754 RN.** Flocq rounding theorems assume standard round-to-nearest-even `binary64` without non-standard fused contraction drift.
3. **`PURR` ladder sampling is stochastic (deterministic seed).** Fixed `SplitMix64` seeds guarantee bit-identical reproducibility across machines, not zero finite-ladder variance.
4. **`Endf_record` hot-path `unsafe_*` is fuzz- and invariant-checked, not deductively proved.** Every `unsafe_*` site carries a `SAFETY:` justification and is exercised by `QCheck` arbitrary-byte fuzzing.
5. **Thermal scattering parity pending.** Offline `MF=7`/`THERMR` (`H2O`, `D2O`, graphite, `BeO`, `XMAS-172`/`SHEM-361`, `Schema 3.0.0` upscatter) and `HEATR`/`GAMINR` modules are implemented (`M30`), but external `JEFF-3.3`/`NJOY2016` parity runs remain pending before production thermal LWR qualification.
6. **Downstream `atome-mc` independence.** Schema `3.x-CE` is qualified against an independent `ACE` ingestion path on `8` nuclides (`MC-2`) before replacing `ACE` in production runs.

---

## 4. Per-Module Hypothesis-Preservation Matrix

| Layer 1 Module | Key Formal Preconditions | Where Discharged at Runtime | Residual Unverified Gap |
| :--- | :--- | :--- | :--- |
| `L1_ND_Interp.v` | Strictly ascending `x`, query inside `[x_0, x_{n-1}]` | `Endf_tab` constructor & bracket checks (`ND-1a`) | Evaluation fidelity of input `TAB1` tables |
| `L1_ND_Resonance.v` | Physical widths `Gamma_n, Gamma_g, Gamma_f >= 0`, `a > 0` | `Mf2_resonance` parser & `Reconr` non-negativity guard | High-order `LRF=7` edge cases outside tests |
| `L1_ND_Doppler.v` | `Delta T > 0`, `A > 0`, `INT=2` piecewise-linear grid | `Broadr` precondition check (`ND-2`) | Truncation above `emax = 2.0e6 eV` |
| `L1_ND_ProbTable.v` | Finite non-negative ladder weights, `sum p_b > 0` | `Purr` band normalization & `ce_validate` (`ND-3`) | Finite-ladder sampling variance (`64` ladders) |
| `L1_ND_GroupCollapse.v` | Strictly positive flux weights, aligned target bounds | `Collapse` + `Validate` (`ND-4`/active) | Spectrum choice vs real core flux |
| `L1_ND_Covariance.v` | Square finite symmetric input, converged `QL` | `Covariance.psd_clip` + `Validate` (`LL^T` check) | Rank-loss impact of PSD eigenvalue clipping |
| `L1_ND_SchemaCe.v` | Valid `(Z, A, M)` bounds, sorted union energy grid | `Nuclide_id.make` + `Validate` / `ce_validate` | External filesystem tampering after seal |

---

## 5. Semantic Seam Contracts

| Seam Boundary | What Crosses the Seam | Mechanized Enforcement | What Remains Outside |
| :--- | :--- | :--- | :--- |
| **Rocq `R`/`Z` ↔ OxCaml `float`/`int`** | Mathematical invariants & bounds | `doc/BRIDGE-MAP.md` + `scripts/check_bridge_map.sh` (`35` rows, `21/21` bijection) | Automated extraction / refinement proof |
| **OxCaml ↔ C (`hdf5_stubs.c`)** | Flat `float`/`int` arrays, strings, HDF5 handles | `static_assert` ABI checks, GC release/acquire, `test_bundle_io.ml` | External `libhdf5` internals |
| **`atome-ndgen` ↔ `atome-nuclear` / `atome-mc`** | `bundle.h5` + `manifest.json` (`SHA-256`) | `Validate` + reader shape/checksum verification + `8`-nuclide `ACE` check | Shared evaluation data errors |
| **Switch Isolation** | Build/proof environments | `(dirs :standard \ rocq)` + separate `OPAM_SWITCH` vs `ROCQ_SWITCH` | Host `opam` installation integrity |

---

## 6. Threat Model: Concrete Failure Modes & Mitigations

| Failure Mode | Impact | Detecting Gate / Control | Residual Risk |
| :--- | :--- | :--- | :--- |
| **Malformed untrusted `ENDF-6` tape** | Buffer overread / crash in parser | `Endf_record` bounds checks + `QCheck` arbitrary-byte fuzz | Unexercised corner in hot `unsafe_*` |
| **Silent `PURR`/`UNRESR` Doppler bias** | Wrong fast-reactor Doppler constant | `PURR` parity vs `NJOY2016` (`<= 0.1%`) + `atome-results` `C - E` | Finite-ladder bias at extreme `T` |
| **Corrupted covariance / non-PSD matrix** | Crash or NaN in downstream `UQ` | `Covariance.psd_clip`, `Ql_did_not_converge`, `Validate` `LL^T` check | Clipping distortion if `clip_frobenius_rel` large |
| **Non-deterministic HDF5 timestamps** | Spurious SHA-256 drift across OS | `untimed_create_plist` in `hdf5_stubs.c` | Future `libhdf5` header changes |
| **Opam switch contamination** | Broken OxCaml or Rocq builds | Separate `OPAM_SWITCH` vs `ROCQ_SWITCH` + `check_rocq_switch.sh` | Manual user misconfiguration |
| **Correlated data bug (both solvers)** | Hidden bias in `atome-nuclear` & `atome-mc` | `8`-nuclide independent `ACE` cross-validation (`MC-2`/`ND-3`) | Unknown upstream evaluation error |