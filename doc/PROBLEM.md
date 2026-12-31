# Software Assurance & Verification Scope (`atome-ndgen`)

Defines the exact type-level, runtime, and differential verification scope for **`atome-ndgen`** — the standalone OxCaml nuclear data compiler replacing **`NJOY2016`** for fast-spectrum multigroup (`Schema 2.0/2.1` → `atome-nuclear`) and continuous-energy (`Schema 3.x-CE` → `atome-mc`) pipelines.

---

## 1. In Scope (Type-Safe, Tested & Oracle-Checked Compiler)

1. **`ENDF-6` interpolation & linearization (`Endf_tab`, `Reconr`):** Bounds preservation, monotonicity, out-of-range rejection, and adaptive thinning error bounds checked via `Alcotest`/`QCheck` (`test_endf.ml`).
2. **Resolved-resonance reconstruction (`Mf2_resonance`, `Reconr`):** Non-negativity of `SLBW`/`MLBW` partial cross sections, `Reich-Moore` (`LRF=3`) and `LRF=7` evaluations, and `sigma_t = sum partials` channel closure tested analytically and via `reconr-check`.
3. **Exact `SIGMA1` Doppler broadening (`Broadr`):** Positivity preservation, `1/v` conservation, semigroup temperature composition (`T0 -> T1 -> T2`), and `Par.map` determinism (`test_broadr_purr.ml`).
4. **Unresolved-resonance probability tables (`Purr`):** Probability normalization (`sum p_b = 1`), monotone total-xs band ordering, and deterministic `SplitMix64` ladders checked by unit tests and `Ce_validate`.
5. **Multigroup & Bondarenko collapse (`Groupr`, `Collapse`, `Atg_compress`):** Reaction-rate conservation under flux-weighted collapse, `P0` scattering-row sum closure, and `PCHIP`/`PAV` monotonicity (`test_collapse.ml`, `test_groupr_errorr.ml`, `test_atg_compress.ml`, `test_subgroup.ml`).
6. **Covariance conditioning (`Mf3x_cov`, `Errorr_native`, `Covariance`, `Posterior_cov`):** Symmetry preservation, PSD eigenvalue clipping, `QL` convergence guards, and `LL^T` Cholesky reconstruction residual checks (`test_covariance.ml`, `test_burnup_posterior.ml`).
7. **Canonical `ZAI` & `Schema 3.x-CE` invariants (`Atome_units.Nuclide_id`, `Validate`, `Ce_validate`):** `ZAI` encode/decode bounds, strictly ascending union energy-grid checks, and pointwise reaction-sum validation (`test_atome_units.ml`, `test_mf456_ce.ml`).
8. **OxCaml compile-time safety & C-FFI discipline (`lib/`, `hdf5_stubs.c`):** Phantom physical units, directed `Group_idx.{src,dst}`, `@@ portable` domain safety, `[@zero_alloc strict]` hot predicates, `static_assert` ABI checks, GC lock discipline, and deterministic HDF5 SHA-256 seals (`test_bundle_io.ml`).
9. **Differential oracle parity (`scripts/bench_njoy_parity.sh`):** Numeric agreement against pinned `NJOY2016` (`2016.80`), `OpenMC 0.15.3`, and `8`-nuclide `ACE` cross-validation with `atome-mc`.

---

## 2. Out of Scope (Empirical or External TCB)

- **No formal deductive proofs (Rocq / Creusot / Kani):** `atome-ndgen` migrates legacy Fortran (`NJOY2016`) to experimental `OxCaml 5.4.0+ox` for compile-time memory/type/mode safety and equal or better runtime speed. Formal deductive proofs are intentionally reserved for the scientific computation solvers (`atome-core`, `atome-nuclear`, `atome-mc`, `atome-astro`).
- **Physical accuracy of raw nuclear evaluations:** Measurement or evaluation errors inside `JEFF-3.3`, `ENDF/B-VIII.1`, `JEFF-4.0`, or `JENDL-5` are outside verification scope.
- **Finite-ladder variance of `PURR`:** Statistical adequacy of `64` ladders is verified empirically against `NJOY2016 PURR`, `OpenMC`, and integral benchmarks.
- **Compiler, runtime & external libraries:** `OxCaml 5.4.0+ox` compiler/runtime, C compiler, `libhdf5`, OS filesystem, and hardware remain in the TCB.
- **Regulatory certification:** Type safety, runtime validation, and differential parity checks strengthen assurance but do not constitute nuclear safety-licensing qualification (e.g., ASME NQA-1 / ISO 19443).
