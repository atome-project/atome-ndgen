# Threat Model & Trusted Computing Base (TCB) — `atome-ndgen`

Assurance boundaries, residual trust assumptions, explicit non-goals, precondition-enforcement contracts, and **mandatory caveats** for everything verified inside `atome-ndgen`.

**Status:** `atome-ndgen` relies on **`OxCaml 5.4.0+ox`** compile-time type/mode/`[@zero_alloc]` checks, fail-closed runtime validators (`Validate`, `Ce_validate`), **`130/130`** Alcotest/`QCheck` tests (incl. `zero_alloc_unboxed_kernels`, `M30`, and `M35`), C23 `hdf5_stubs.c` ABI/GC discipline, and differential parity against `NJOY2016` and `OpenMC 0.15.3`. `atome-ndgen` intentionally carries **no Rocq / Creusot / Kani formal proofs**; deductive proofs belong to the scientific computation solvers (`atome-core`, `atome-nuclear`, `atome-mc`, `atome-astro`).

---

## 1. Trusted Computing Base Matrix

| Component | Verification Mechanism | Assured Property | Residual TCB (Unproved) |
| :--- | :--- | :--- | :--- |
| OxCaml Libraries (`lib/`, `test/`) | `OxCaml 5.4.0+ox` type/mode/zero-alloc checker + `Validate` / `Ce_validate` + **`130/130`** Alcotest/`QCheck` tests | Physical unit & `src`/`dst` separation; `@@ portable` domain isolation; closed `Atome_error.*`; structural/finiteness/normalization checks; arbitrary-byte fuzz resistance | Experimental `OxCaml 5.4.0+ox` compiler & runtime; no deductive proof of code; `Endf_record` hot-path `unsafe_*` relies on reviewed bounds & fuzzing |
| C-FFI (`hdf5_stubs.c`) | `static_assert` ABI checks, `-Wall -Wextra -Wpedantic`, stack/heap staging (`ATOME_H5_STACK_ELEMS`) & GC lock discipline, `test_bundle_io.ml` | Safe OCaml↔HDF5 marshaling; deterministic byte-identical `bundle.h5` via `untimed_create_plist` | C compiler; external `libhdf5` library; OS filesystem |
| Differential Oracle | `scripts/bench_njoy_parity.sh` + `OpenMC 0.15.3` + `atome-mc` `8`-nuclide `ACE` cross-validation | Numeric agreement with `NJOY2016` (`2016.80`), `OpenMC`, and independent `ACE` ingestion | Shared modeling assumptions if both codes share an evaluation defect |
| Provenance | `digestif` SHA-256 `manifest.json` seals | Byte integrity of inputs and emitted bundles | SHA-256 collision resistance; integrity of downloaded raw ENDF-6 archives |
| Style & Hygiene Audits | `dune build @fmt`, `check_ocaml_style.sh`, `shellcheck -S error -x`, `check_status_claims.sh` | Formatting, SPDX/banners/`.mli` docstrings, zero `Obj.magic`/heap `ref`, strict shell hygiene, version lock | — |

---

## 2. Explicit Non-Goals

1. **No formal deductive proofs (Rocq / Creusot / Kani).** `atome-ndgen` migrates legacy Fortran (`NJOY2016`) to experimental `OxCaml 5.4.0+ox` for static type/unit/mode safety and equal or better speed. Deductive verification is reserved for the scientific computation solvers (`atome-core`, `atome-nuclear`, `atome-mc`, `atome-astro`), not this data compiler.
2. **No proof of physical ENDF-6 evaluation accuracy.** Matching `NJOY2016` or `OpenMC` does not prove `JEFF-3.3` or `ENDF/B-VIII.1` matches nature.
3. **No verification of `libhdf5`, `NJOY2016`, or `OpenMC`.** External C/Fortran/C++ tools remain outside assurance scope.
4. **No proof of statistical optimality of finite `PURR` ladder counts.** Probability-table normalization and ordering are checked at runtime for any finite table; statistical adequacy of `64` ladders is checked empirically against `NJOY2016 PURR` and `OpenMC`.
5. **No regulatory certification claim.** Type safety, testing, and differential parity strengthen assurance but do not replace nuclear safety-licensing qualification (e.g., ASME NQA-1 / ISO 19443).

---

## 3. Mandatory Mathematical & Nuclear-Data Caveats

Any report, paper, or downstream doc citing `atome-ndgen` results must preserve these qualifiers:

1. **Oracle parity != physical truth.** Agreement with `NJOY2016` proves algorithmic equivalence to the reference processor, not physical fidelity of the underlying evaluation.
2. **IEEE-754 `binary64` arithmetic assumptions.** Linearization, `SIGMA1`, and covariance checks assume standard round-to-nearest-even `binary64` floating-point arithmetic without non-standard fused contraction drift.
3. **`PURR` ladder sampling is stochastic (deterministic seed).** Fixed `SplitMix64` seeds guarantee bit-identical reproducibility across machines, not zero finite-ladder variance.
4. **`Endf_record` hot-path `unsafe_*` is fuzz- and invariant-checked, not deductively proved.** Every `unsafe_*` site carries a `SAFETY:` justification and is exercised by `QCheck` arbitrary-byte fuzzing.
5. **Thermal scattering parity pending.** Offline `MF=7`/`THERMR` (`H2O`, `D2O`, graphite, `BeO`, `XMAS-172`/`SHEM-361`, `Schema 3.0.0` upscatter) and `HEATR`/`GAMINR` modules are implemented (`M30`), but external `JEFF-3.3`/`NJOY2016` parity runs remain pending before production thermal LWR qualification.
6. **Downstream `atome-mc` independence.** Schema `3.x-CE` is qualified against an independent `ACE` ingestion path on `8` nuclides (`MC-2`) before replacing `ACE` in production runs.

---

## 4. Per-Module Precondition & Enforcement Matrix

| OxCaml Module | Key Preconditions | Where Enforced at Runtime / Test | Residual Unverified Gap |
| :--- | :--- | :--- | :--- |
| `Endf_tab` / `Reconr` | Strictly ascending `x`, query inside `[x_0, x_{n-1}]` | `Endf_tab` constructor & bracket checks + `test_endf.ml` | Evaluation fidelity of input `TAB1` tables |
| `Mf2_resonance` | Physical widths `Gamma_n, Gamma_g, Gamma_f >= 0`, `a > 0` | `Mf2_resonance` parser & `Reconr` non-negativity guard | High-order `LRF=7` edge cases outside tests |
| `Broadr` | `Delta T > 0`, `A > 0`, `INT=2` piecewise-linear grid | `Broadr` precondition check + `test_broadr_purr.ml` | Truncation above `emax = 2.0e6 eV` |
| `Purr` | Finite non-negative ladder weights, `sum p_b > 0` | `Purr` band normalization & `Ce_validate` | Finite-ladder sampling variance (`64` ladders) |
| `Collapse` / `Atg_compress` | Strictly positive flux weights, aligned target bounds | `Collapse` + `Validate` + `test_collapse.ml` / `test_atg_compress.ml` | Spectrum choice vs real core flux |
| `Covariance` | Square finite symmetric input, converged `QL` | `Covariance.psd_clip` + `Validate` (`LL^T` check) | Rank-loss impact of PSD eigenvalue clipping |
| `Nuclide_id` / `Validate` / `Ce_validate` | Valid `(Z, A, M)` bounds, sorted union energy grid | `Nuclide_id.make` + `Validate` / `Ce_validate` | External filesystem tampering after seal |

---

## 5. Semantic Seam Contracts

| Seam Boundary | What Crosses the Seam | Enforced By | What Remains Outside |
| :--- | :--- | :--- | :--- |
| **OxCaml ↔ C (`hdf5_stubs.c`)** | Flat `float`/`int` arrays, strings, HDF5 handles | `static_assert` ABI checks, GC release/acquire, `test_bundle_io.ml` | External `libhdf5` internals |
| **`atome-ndgen` ↔ `atome-nuclear` / `atome-mc`** | `bundle.h5` + `manifest.json` (`SHA-256`) | `Validate` / `Ce_validate` + reader shape/checksum verification + `8`-nuclide `ACE` check | Shared evaluation data errors |

---

## 6. Threat Model: Concrete Failure Modes & Mitigations

| Failure Mode | Impact | Detecting Gate / Control | Residual Risk |
| :--- | :--- | :--- | :--- |
| **Malformed untrusted `ENDF-6` tape** | Buffer overread / crash in parser | `Endf_record` bounds checks + `QCheck` arbitrary-byte fuzz | Unexercised corner in hot `unsafe_*` |
| **Silent `PURR`/`UNRESR` Doppler bias** | Wrong fast-reactor Doppler constant | `PURR` parity vs `NJOY2016` (`<= 0.1%`) + `atome-results` `C - E` | Finite-ladder bias at extreme `T` |
| **Corrupted covariance / non-PSD matrix** | Crash or NaN in downstream `UQ` | `Covariance.psd_clip`, `Ql_did_not_converge`, `Validate` `LL^T` check | Clipping distortion if `clip_frobenius_rel` large |
| **Non-deterministic HDF5 timestamps** | Spurious SHA-256 drift across OS | `untimed_create_plist` in `hdf5_stubs.c` | Future `libhdf5` header changes |
| **Correlated data bug (both solvers)** | Hidden bias in `atome-nuclear` & `atome-mc` | `8`-nuclide independent `ACE` cross-validation (`MC-2`/`ND-3`) | Unknown upstream evaluation error |
