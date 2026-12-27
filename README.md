# atome-ndgen

**`atome-ndgen`** is the nuclear data compiler of the **[Atome Project](https://github.com/atome-project)**.

Written in **OxCaml**, it compiles raw public nuclear data evaluations (`JEFF-3.3`, `ENDF/B-VIII.1`, `JENDL-5`) into SHA-256-checked HDF5 `NuclearDataBundle` archives (`Schema 2.0.0`) for [`atome-nuclear`](https://github.com/atome-project/atome-nuclear) (built atop [`atome-core`](https://github.com/atome-project/atome-core)). Builds are parameterized by JSON `region_mixtures` so no reactor layout is hard-coded inside the compiler.

Release **`0.2.0` (`M11` + `ND-4`/`ND-5`)** delivers the standalone OxCaml native nuclear-data stack (`JEFF-3.3` Schema `2.0.0`/`3.0.0`, JSON `region_mixtures`, Carlvik/Tone self-shielding, thermal `MF=7`, `130/130` OxCaml + `QCheck` tests, `7` Rocq modules / `217 Qed.`, clean `dune build @fmt`, and CI on `OxCaml 5.4.0+ox`).

## Compiler Requirement (`OxCaml 5.4.0+ox`)

Standard OCaml cannot compile this repository. It requires **OxCaml `5.4.0+ox`** (Jane Street's OCaml fork with mode/layout/capsule extensions: `@@ portable`, `[@@zero_alloc]`, `: immutable_data`, `let mutable`, and `Capsule`), versioned in sync with the `0.1.0` release as a standalone git tag (not published to crates.io or opam).

Create a local switch inside the repository (`_opam/` is git-ignored):

```bash
opam switch create . ocaml-variants.5.4.0+ox \
  --repositories="ox=git+https://github.com/oxcaml/opam-repository.git,default=https://opam.ocaml.org"
opam install --yes . --deps-only --with-test --with-dev-setup
```

---

## Verified Baseline (`0.2.0` / `M11` + Offline Native Stack)

- **Tests:** **`130/130` passing** (`make test`, covering offline native `RECONR`/`BROADR`/`PURR`/`MF=1,4,5,6`/`GROUPR`/`ERRORR_native` incl. ENDF-6 unit-base interpolation, panel-split continuum quadrature, flat-in-group GENDF `ERRORR` overlap weights, `zero_alloc_unboxed_kernels`, thermal `MF=7`/`THERMR`/`HEATR`/`GAMINR`, `180`-nuclide burnup inventory & GLLS posterior covariance, `Schema 3.0.0-ce` HDF5 round-trip, `build-ce`/`build-native-mg`, `Endf_record` fuzzing, Bondarenko PCHIP/PAV, `ERRORR` PSD clipping, and `Schema 2.0.0` round-trips).
- **External `JEFF-3.3` vs `NJOY2016` & OpenMC 0.15.3 Parity (`v8b`):**
  - **22-nuclide ECCO-33 build (`7T × 8σ₀ + covariances`):** `3m 15s` / `841 MiB` vs `NJOY2016` `21m 22s` (**`6.6×` faster**; single-thread geomean **`1.64×` faster**).
  - **3D 919-SA Superphénix (`spx-bench`):** `Δk1 = +22.9 pcm`, `Kd = -0.44%`, `CSD = -0.5 pcm`, `T_f,peak = -0.1 K`.
  - **OpenMC 0.15.3 Level 1 (MG):** `inf_medium` **`-17.5 ± 18.2 pcm`** (`0.96σ`), `sphere_120cm` **`-29.2 ± 36.5 pcm`** (`0.80σ`).
  - **OpenMC 0.15.3 Level 2b (CE XS + `PURR` URR `LSSF=1`):** `Jezebel` **`+0.5 ± 52.6 pcm`** (`0.01σ`), `spx_pin` **`+43.0 ± 60.0 pcm`** (`0.72σ`), `Godiva` **`+71.0 ± 58.5 pcm`** (`1.21σ`).
  - **`/uq/covariances` & 59-replica BEPU:** `Na-23`, `O-16`, `B-11`, `Pu-240` at **`0.00%`** `relFrob%`; `U-235`, `U-238`, `Pu-239`, `Pu-241` at **`0.05–0.85%`** `noChi%` (`0.00%` diag median); BEPU **`T_f,95 = 2853.4 K` vs `2853.5 K`** (`-0.1 K`), `k_std = 919 pcm` vs `825 pcm`.
- **Layer 1 Proofs (`ND-5`):** **`21/21` headline theorems (`217 Qed.`)** across `7` Rocq theory files (`1` closed, `20` stdlib-classical, `0` disallowed axioms; isolated `atome-rocq` switch).
- **Formatting:** clean under `dune build @fmt` (`make fmt-check`) and `clang-format` (`lib/atome_bundle/hdf5_stubs.c`).
- **Safety:** phantom-typed physical units, directed energy-group indexing, `@@ portable` domain isolation, and `[@zero_alloc]` / `[@zero_alloc strict]` hot-path contracts checked at compile time.

---

## OxCaml `5.4.0+ox` Memory & Concurrency Architecture

For engineers familiar with OCaml or Rust/C++ systems programming, `atome-ndgen` relies on a focused set of OxCaml `5.4.0+ox` features to achieve C-like hot loops without abandoning memory safety:

- **Unboxed primitives & tuples (`float#`, `int64_u`, `#(...)`):** Inner numeric kernels (`Purr` `SplitMix64`/Voigt quadrature, `Broadr` `SIGMA1` Gaussian moments `H_0..H_4`, `Reconr` linear lookup, `Mf4_angle` Legendre recurrence, `Mf7_thermal` `S(alpha,beta)`, `Subgroup` PCHIP brackets, `Core_spectrum` 3D face currents, `Endf_record` Clinger float parser) keep intermediate scalars and multi-return values in CPU registers rather than 16-byte heap boxes.
- **Compiler-checked allocation barriers (`[@zero_alloc]`, `[@zero_alloc strict]`):** Hot predicates, binary searches, in-place linear solvers, and unboxed kernels carry compiler-verified zero-allocation attributes (with `strict` forbidding allocation even on cold/exception paths, e.g. `Nuclide_id.make_or_null`, `Escape_xs.mean_chord_annular_u`, `Atome_log.would_log`).
- **Stack/register loop accumulators (`let mutable`, `or_null`):** Local `let mutable` variables replace heap-allocated `ref` cells in inner loops, and unboxed `or_null` (`This`/`Null`) avoids `option` heap blocks on hot lookup paths (`Checks.find_index_null`, `Nuclide_id.make_or_null`).
- **Zero-cost phantom-unit coercions (`Atome_units.Units.*_array`):** `Units.qty` is a private `float`, so `%identity` scalar/array coercions attach compile-time physical units (`barn`, `cm_inv`, `ev`, `kelvin`, `s_inv`, `atom_per_b_cm`) with zero allocation or copying while preserving flat `Double_array_tag` storage.
- **Data-race-free domain parallelism (`@@ portable`, `iarray`, `Capsule`):** Libraries compile with `@@ portable` and immutable `iarray` lookup tables so `Par.map` / `Par.map_with_main` fan out across OCaml 5 domains deterministically with no shared mutable state; `Atome_log` synchronizes sinks via OxCaml `Capsule` and rejects global loggers at compile time.
- **C-FFI staging & deterministic HDF5 (`lib/atome_bundle/hdf5_stubs.c`):** Small writes (`<= ATOME_H5_STACK_ELEMS = 64`) stage on the C stack to avoid `malloc`/`free` churn, blocking `H5*` calls run under a single mutex strictly *outside* the OCaml runtime lock (`caml_release_runtime_system`) to prevent GC lock-order deadlocks, and `untimed_create_plist` disables HDF5 timestamps for byte-identical SHA-256 seals across macOS and Linux.

See [`doc/ARCHITECTURE-GUIDE.md`](doc/ARCHITECTURE-GUIDE.md) for diagrams of the proof stack, compiler pipeline, dual-switch isolation (`OPAM_SWITCH` vs `ROCQ_SWITCH=atome-rocq`), and CI gate.

---

## Quick Start

```bash
make check-all   # Run fmt-check, bash syntax checks, build, test, and version check
make build       # Release build (dune build --profile release)
make test        # Run all 130 OxCaml + QCheck tests
make fmt-check   # Check ocamlformat compliance
make check-rocq-all  # Build Rocq proofs and run style/strict-axiom/assumptions/switch/bridge audits
# Pass OPAM_SWITCH=/path/to/switch if using an external 5.4.0+ox switch
```

---

## Repository Layout

| Path | Contents |
| :--- | :--- |
| `lib/` | OxCaml libraries (`atome_units`, `atome_endf`, `atome_bundle`, `atome_log`, `atome_error`) |
| `bin/` | Standalone compiler CLI (`main.exe`) |
| `test/` | `126` unit, property (`QCheck`), zero-alloc, and HDF5 validation tests |
| `rocq/` | Out-of-tree Dune Rocq Layer 1 proofs (`AtomeNdgen`, `7` files, `217 Qed.`, isolated `atome-rocq` switch) |
| `scripts/` | `JEFF-3.3` pipeline, `NJOY2016` parity, Rocq & bridge-map audit helpers |
| `.github/workflows/` | GitHub Actions CI (`ci.yml`: `OxCaml 5.4.0+ox` + `rocq-replay` → `ci-gate`) |
| `Makefile` | Root `build`, `test`, `fmt`, `rocq`, audit, and `check-all` targets |
| `CHANGELOG.md` | Version history and release map (`0.1.0` = `M10` to `1.0.0` = `M35`) |

---

## Documentation

- [**`NJOY2016` Replacement MVP Spec (`doc/NJOY-MVP-SPEC.md`)**](doc/NJOY-MVP-SPEC.md) — Functional spec, `Schema 3.x-CE` contract, and module map.
- [**Implementation TODO (`doc/TODO.md`)**](doc/TODO.md) — Checkboxed plan starting with offline `ND-1a`.
- [**Overview (`doc/OVERVIEW.md`)**](doc/OVERVIEW.md) — Directory structure and bundle contract with `atome-nuclear` / `atome-mc`.
- [**Proof Layers (`doc/PROOF-LAYERS.md`)**](doc/PROOF-LAYERS.md) — Layer 1 Rocq, Layer 2 OxCaml/`QCheck`, and Layer 3 C-FFI/oracle obligations.
- [**Bridge Map (`doc/BRIDGE-MAP.md`)**](doc/BRIDGE-MAP.md) — Machine-checked `35`-row (`21/21` Rocq) theorem/contract-to-artifact map.
- [**TCB Boundaries (`doc/TCB-BOUNDARIES.md`)**](doc/TCB-BOUNDARIES.md) — Trust matrix, non-goals, mandatory caveats, and threat model.
- [**Testing & Promotion (`doc/TESTING-AND-PROMOTION.md`)**](doc/TESTING-AND-PROMOTION.md) — Six verification gates and live status.
- [**Architecture Guide (`doc/ARCHITECTURE-GUIDE.md`)**](doc/ARCHITECTURE-GUIDE.md) — Vertical diagrams of proof stack, pipeline, switch isolation, and CI.
- [**Done Milestones (`doc/DONE-MILESTONES.md`)**](doc/DONE-MILESTONES.md) — Completed work through `M10` (`v0.1.0`).
- [**Roadmap (`doc/ROADMAP.md`)**](doc/ROADMAP.md) — Staged plan from `M11` to `M35` to retire `NJOY2016` from production.
- [**Validation Thresholds (`doc/ROADMAP-VALIDATION-THRESHOLDS.md`)**](doc/ROADMAP-VALIDATION-THRESHOLDS.md) — Exact accuracy and reproducibility targets.
- [**Security Policy (`SECURITY.md`)**](SECURITY.md) — Private disclosure and safety posture.
- [**Changelog (`CHANGELOG.md`)**](CHANGELOG.md) — Release history and version map.

---

## Companion Repositories

- [`.github`](https://github.com/atome-project/.github) · [`atome-core`](https://github.com/atome-project/atome-core) · [`atome-nuclear`](https://github.com/atome-project/atome-nuclear) · [`atome-results`](https://github.com/atome-project/atome-results) · [`atome-articles`](https://github.com/atome-project/atome-articles) · [`atome-proof-layering`](https://github.com/atome-project/atome-proof-layering) · [`atome-mc`](https://github.com/atome-project/atome-mc)

## Licenses

- **Source code:** MIT License ([`LICENSE`](LICENSE)).
- **Documentation and non-code assets:** CC-BY 4.0 ([`doc/LICENSE`](doc/LICENSE)).
