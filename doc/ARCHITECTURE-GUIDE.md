# Architecture Guide — `atome-ndgen`

Visual walkthrough of the assurance architecture, the dual-output `NJOY2016`-replacement compiler pipeline, CI gate, and OxCaml `5.4.0+ox` memory and C-FFI design. For scope and caveats, see [`TCB-BOUNDARIES.md`](TCB-BOUNDARIES.md), [`NJOY-MVP-SPEC.md`](NJOY-MVP-SPEC.md), and [`TESTING-AND-PROMOTION.md`](TESTING-AND-PROMOTION.md).

---

## 1. Assurance Architecture

`atome-ndgen` uses `OxCaml 5.4.0+ox` for compile-time safety and performance replacing legacy Fortran (`NJOY2016`), backed by runtime validators, property/fuzz tests, C23 ABI/GC discipline, and differential parity against `NJOY2016` and `OpenMC 0.15.3`. Formal deductive proofs (Rocq/Creusot/Kani) are intentionally scoped to the scientific computation solvers (`atome-core`, `atome-nuclear`, `atome-mc`, `atome-astro`), not `atome-ndgen`.

<div align="center">

```mermaid
flowchart TD
    OX["OxCaml 5.4.0+ox Compile-Time Safety (lib/, bin/)"]
    OXM["Phantom units, src/dst group indices, @@ portable, zero_alloc, closed errors"]
    RT["Runtime Validation & Testing (test/)"]
    RTM["Validate / Ce_validate, 130/130 Alcotest + QCheck fuzz/zero-alloc tests"]
    FFI["C23 hdf5_stubs.c + Differential Oracles"]
    FFIM["ABI asserts, GC discipline, untimed SHA-256, NJOY2016 parity, OpenMC / ACE checks"]
    TCB["Residual TCB: OxCaml/C compilers, libhdf5, raw ENDF-6 evaluations"]

    OX --> OXM
    OXM --> RT
    RT --> RTM
    RTM --> FFI
    FFI --> FFIM
    FFIM --> TCB
```

</div>

---

## 2. `NJOY2016`-Replacement Dual-Output Compiler Pipeline

<div align="center">

```mermaid
flowchart TD
    ENDF["Raw ENDF-6 Tapes (JEFF-3.3 / ENDF/B-VIII.1)"]
    REC["Native Reconr (ND-1a/1b: MF=2 SLBW/MLBW/Reich-Moore/LRF=7 + MF=3)"]
    BRD["Native Broadr (ND-2: exact SIGMA1 Doppler 293.6-2500 K, Par)"]
    PUR["Native Purr (ND-3: SplitMix64, 20 bins x 64 ladders + MF=4/5/6)"]
    CE["HDF5 Schema 3.x-CE (SHA-256 sealed pointwise + URR)"]
    ACE["Independent ACE check (8 nuclides, MC-2)"]
    MC["atome-mc (continuous-energy Monte Carlo)"]
    GRP["Native Groupr (ND-4: iwt=4/-4, P0..P3, ECCO-33/1968)"]
    ERR["Native Errorr (ND-4: MF=31/33/35 relative cov)"]
    COL["Existing Collapse + Covariance PSD/Cholesky + Validate"]
    MG["HDF5 Schema 2.0/2.1 (SHA-256 sealed multigroup + SPH)"]
    NUC["atome-nuclear (deterministic solvers + GPU)"]

    ENDF --> REC
    REC --> BRD
    BRD --> PUR
    PUR --> CE
    CE --> ACE
    ACE --> MC
    PUR --> GRP
    GRP --> ERR
    GRP --> COL
    ERR --> COL
    COL --> MG
    MG --> NUC
```

</div>

---

## 3. CI Jobs & Required Gate

<div align="center">

```mermaid
flowchart TD
    PUSH["PR / Push"]
    J1["oxcaml (ubuntu + macos): style, shellcheck, opam diff, fmt, build, 130 tests, multilib CLI, version"]
    GATE["ci-gate (single required status check)"]

    PUSH --> J1
    J1 --> GATE
```

</div>

---

## 4. OxCaml `5.4.0+ox` Memory Architecture & C-FFI Discipline

`atome-ndgen` uses OxCaml `5.4.0+ox` layout, mode, and allocation-checking extensions so numerical hot paths run without minor-heap churn while retaining static memory and concurrency safety:

| Construct | Purpose & Invariant | Representative Modules |
| :--- | :--- | :--- |
| **`float#` / `int64_u` & `#(...)`** | Unboxed IEEE-754 doubles, 64-bit integers, and multi-return tuples kept in registers across inner-loop calls instead of allocating 16-byte heap boxes | `Purr`, `Broadr`, `Reconr`, `Endf_tab`, `Mf4_angle`, `Mf7_thermal`, `Subgroup`, `Core_spectrum`, `Endf_record`, `Atome_error` |
| **`[@zero_alloc]` / `[@zero_alloc strict]`** | Compiler-enforced zero heap allocation on hot kernels (`strict` also forbids allocation on exception/cold exits); empirically cross-checked by `zero_alloc_unboxed_kernels` | `Atome_units`, `Checks`, `Validate`, `Escape_xs`, `Endf_record`, `Purr`, `Broadr`, `Subgroup`, `Covariance_numeric`, `Core_spectrum`, `Atome_log` |
| **`let mutable` & `or_null`** | Stack/register local accumulators (replacing heap `ref` cells) and unboxed optional returns (`This`/`Null` replacing `option` heap blocks) | `Atome_units`, `Checks`, `Collapse_shielding`, all Tracks 0–6 kernels |
| **`Units.*_array` (`%identity`)** | Zero-copy phantom-unit coercions between `float array` and `'u Units.qty array` preserving flat `Double_array_tag` contiguous memory | `Atome_units`, `Types`, `Ce_types`, `Collapse`, `Gendf` |
| **`@@ portable`, `iarray`, `Capsule`** | Mode-checked thread safety for deterministic OCaml 5 domain parallelism (`Par.map`), shared immutable lookup tables (`pow10_exact`, quadrature weights), and mutex-free/capsule-guarded logging (`Atome_log`) | `Atome_units`, `Atome_endf`, `Par`, `Atome_log` |
| **Flat row-major buffers & caller scratch** | Contiguous `float array` slabs for cyclic Jacobi/Gram (`Atg_compress`), Householder `tred2`/`tql2`/LQ (`Covariance_numeric`), `4x4` normal equations (`Subgroup`), and reusable `Endf_record.read_list_tape_reuse` / `Mf2_resonance.eval_scratch` workspaces | `Atg_compress`, `Covariance_numeric`, `Subgroup`, `Endf_record`, `Mf2_resonance` |
| **Audited `unsafe_*` (`SAFETY:`)** | Bounds-checked once before hot loops (`check_square`, `tape_length`, `check_f_factor_lengths`), bracketed by explicit `SAFETY:` invariant comments and fuzzed via `QCheck` | `Endf_record`, `Covariance_numeric`, `Collapse_shielding`, `Core_spectrum`, `Subgroup` |
| **C23 HDF5 FFI (`hdf5_stubs.c`)** | Stages writes `<= ATOME_H5_STACK_ELEMS` (`64`) on the C stack (spilling larger arrays to C heap) *before* calling `caml_release_runtime_system()` and locking `atome_h5_mutex`, eliminating GC lock-order deadlocks; disables timestamps via `untimed_create_plist` for deterministic SHA-256 seals | `lib/atome_bundle/hdf5_stubs.c`, `lib/atome_bundle/hdf5.ml{,i}` |

### Local Switch Setup

```bash
# OxCaml 5.4.0+ox switch (lib/, bin/, test/)
opam switch create . ocaml-variants.5.4.0+ox \
  --repositories="ox=git+https://github.com/oxcaml/opam-repository.git,default=https://opam.ocaml.org"
opam install --yes . --deps-only --with-test --with-dev-setup
```
