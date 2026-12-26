# Formal Proof Layers — `atome-ndgen`

Exact verification obligations, proof techniques, and toolchains for each layer, adapting the `atome-project` three-layer verification methodology to an **OxCaml** nuclear data compiler. The theorem-to-artifact bijection is tracked in [`BRIDGE-MAP.md`](BRIDGE-MAP.md); trust boundaries and mandatory caveats in [`TCB-BOUNDARIES.md`](TCB-BOUNDARIES.md).

**Status:** All three layers are **active** offline — Layer 1 (`AtomeNdgen` Rocq proofs: `7` modules, **`21/21`** headline theorems, **`217 Qed.`**, `0` custom axioms on the isolated `atome-rocq` switch), Layer 2 (OxCaml type/mode contracts + **`116/116`** Alcotest/`QCheck` tests incl. `zero_alloc_unboxed_kernels`, `M30`, and `M35`), and baseline Layer 3 (`hdf5_stubs.c`, `Schema 3.0.0-ce` I/O, `build-ce`/`build-native-mg` + `NJOY2016` parity harness). External `JEFF-3.3`/`NJOY2016`/`OpenMC-ACE` parity runs remain pending.

---

## Layer 1 — Rocq / Flocq / Interval (`rocq/theories/`, `AtomeNdgen`)

Toolchain: Rocq `9.3.1`, `rocq-stdlib 9.2.0`, `coq-flocq 4.2.2`, `coq-interval 4.11.5`, shared locked opam switch **`atome-rocq`** (`10/10` tracked packages; override via `ROCQ_SWITCH=<name>`). **Strictly isolated** from `atome-ndgen`'s `OxCaml 5.4.0+ox` switch.

| Module | Milestone | Core Obligations (`21` active theorems, `217 Qed.`) | Technique |
| :--- | :--- | :--- | :--- |
| `L1_ND_Interp.v` | `ND-5` | `INT=2` interval bounds; unconditional `error_N_FLT` rounding bound; adaptive thinning tolerance bound (`25 Qed.`) | Ordered-list arithmetic + Flocq `error_N_FLT`; concrete 3-point segment witness |
| `L1_ND_Resonance.v` | `ND-5` | `SLBW`/`MLBW` non-negativity; `Reich-Moore` collision-matrix unitarity; exact channel closure (`31 Qed.`) | Real/complex algebraic identities; single s-wave resonance witness |
| `L1_ND_Doppler.v` | `ND-5` | `SIGMA1` positivity; exact `1/v` conservation; temperature semigroup composition (`71 Qed.`) | Kernel positivity & integral identities; U-238 `293.6->900->1500 K` witness |
| `L1_ND_ProbTable.v` | `ND-5` | Probability normalization; ordered total-xs bands; Bondarenko moment bounds (`32 Qed.`) | Finite discrete PMF sums & Jensen bounds; 4-band `s0=100 b` witness |
| `L1_ND_GroupCollapse.v` | `ND-5` | Reaction-rate conservation; `P0` scattering sum closure; `PAV` isotonic monotonicity (`36 Qed.`) | Flux-weighted finite sums & isotonic regression; 4→2 group & 4-point PAV witnesses |
| `L1_ND_Covariance.v` | `ND-5` | Symmetry preservation; Frobenius-optimal PSD clip; `LL^T` Cholesky error bound (`13 Qed.`) | Spectral clipping + Flocq residual bound; `2x2` indefinite matrix witness |
| `L1_ND_SchemaCe.v` | `ND-5` | `ZAI` encode/decode bijection; ascending union-grid superset; reaction-sum soundness (`9 Qed.`) | Constructive `Z` (`lia`, `Closed`) + sorted-list proofs; `U-238` + 3-point grid witness |

Discipline (non-negotiable, inherited):
- Zero `Admitted` at code position; `scripts/check_rocq_axioms.sh --strict` is fail-closed and passing (`7` files, `217 Qed.`).
- Fail-closed `Print Assumptions` audit (`scripts/check_rocq_assumptions.sh`) verifies **`21/21`** headline theorems (`1` closed, `20` stdlib-classical, `0` disallowed, zero `AtomeNdgen.*` axioms).
- Concrete non-vacuity witnesses required for every probabilistic or conditional theorem.
- 80-column style, exact canonical banners, SPDX headers, ASCII `<=`/`>=`, out-of-tree Dune build (`rocq/_build/`), and locked opam switch (`scripts/check_rocq_switch.sh`).

---

## Layer 2 — OxCaml Type/Mode Contracts, `Validate` & `QCheck` (`lib/`, `test/`)

Unlike the Rust crates (which use Creusot + Kani), `atome-ndgen` discharges Layer 2 using **OxCaml's compile-time type/mode/allocation checker**, fail-closed runtime validators, and property/fuzz testing:

| Target | Verified Property | Mechanism |
| :--- | :--- | :--- |
| `Atome_units` (`Units`, `Group_idx`, `Nuclide_id`) | Zero-cost physical unit & direction separation (`barn`, `cm_inv`, `src`/`dst`), canonical `ZAI` bounds | Phantom types, `private` types, `[@zero_alloc strict]`, compile-fail tests |
| `Endf_record` | Crash-free fixed-column card/CONT/LIST parsing on untrusted bytes | `@@ portable`, closed `Atome_error.Endf_record`, `QCheck` arbitrary-byte fuzz |
| `Validate` | Descending group bounds, CSR invariants, `GENDF` closure, `chi`/branching normalization, ascending covariance `ZAI`, `LL^T` bound | Fail-closed runtime validator returning closed `Atome_error.Validate.t` |
| `Atg_compress` & `Subgroup` | Bondarenko `PCHIP`/`PAV` monotonicity, zero heap `ref` cells (`let mutable` locals) | `QCheck` + unit suites (`test_atg_compress.ml`, `test_subgroup.ml`) |
| `Covariance` | `QL` convergence guard, PSD eigenvalue clipping, Cholesky factorization residual | Closed `Ql_did_not_converge`, `test_covariance.ml` |
| `M30` / `M35` modules (`Mf7_thermal`, `Thermr`, `Heatr_gaminr`, `Burnup_inventory`, `Posterior_cov`) | Detailed balance, upscatter `dst < src`, `XMAS-172`/`SHEM-361`, KERMA/DPA/photon conservation, `180` unique ascending nuclides, GLLS PSD posterior | Explicit `.mli`, `@@ portable` (`atome_endf`), closed `Atome_error.*`, `test_thermr_heatr.ml`, `test_burnup_posterior.ml` |
| Unboxed hot kernels (`Purr`, `Broadr`, `Reconr`, `Mf4_angle`, `Mf7_thermal`) | Zero minor-heap allocation in inner PRNG, linear lookup, Legendre, and `S(alpha,beta)` loops | Unboxed `float#`/`int64_u`, `[@zero_alloc]`, `let mutable`, `zero_alloc_unboxed_kernels` (`test_broadr_purr.ml`) |

---

## Layer 3 — C-FFI (`hdf5_stubs.c`) & Differential Oracle (`NJOY2016` / `ACE`)

- **`lib/atome_bundle/hdf5_stubs.c`:** `static_assert` ABI checks, explicit `caml_release_runtime_system` / `caml_acquire_runtime_system` around blocking HDF5 calls, mutex ordering safe with stop-the-world GC, and `untimed_create_plist` for deterministic byte-identical SHA-256 digests.
- **Differential oracle (`scripts/bench_njoy_parity.sh`, `scripts/colab_jeff33_pipeline.sh`):** Measures runtime and numeric parity against pinned `NJOY2016` (`2016.80`) on every replaced module (`RECONR`, `BROADR`, `PURR`, `GROUPR`, `ERRORR`).
- **Cross-validation (`ND-3`):** Compares `Schema 3.x-CE` output against `atome-mc-data`'s independent `ACE` ingestion path on `8` nuclides (`U-238`, `Pu-239`, `U-235`, `Na-23`, `Fe-56`, `B-10`, `Li-6`, `Li-7`).

---

## Gates

See [`TESTING-AND-PROMOTION.md`](TESTING-AND-PROMOTION.md) for the six verification gates and their live status.