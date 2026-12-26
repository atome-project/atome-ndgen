# Bounded Verification Problem (`atome-ndgen`)

Defines the exact mathematical, type-level, and software verification scope for **`atome-ndgen`** — the standalone OxCaml nuclear data compiler replacing **`NJOY2016`** for fast-spectrum multigroup (`Schema 2.0/2.1` → `atome-nuclear`) and continuous-energy (`Schema 3.x-CE` → `atome-mc`) pipelines.

---

## 1. In Scope (Verified Deterministic Substrate)

1. **`ENDF-6` interpolation & linearization (`L1_ND_Interp.v`, `Endf_tab`, `Reconr`):** Bounds preservation, monotonicity, unconditional Flocq `error_N_FLT` rounding bounds on linear interpolation, and adaptive thinning error bounds.
2. **Resolved-resonance reconstruction (`L1_ND_Resonance.v`, `Mf2_resonance`):** Non-negativity of `SLBW`/`MLBW` partial cross sections, `Reich-Moore` collision-matrix unitarity, and exact `sigma_t = sum partials` channel closure.
3. **Exact `SIGMA1` Doppler broadening (`L1_ND_Doppler.v`, `Broadr`):** Positivity preservation, exact `1/v` conservation, and semigroup temperature composition (`T0 -> T1 -> T2`).
4. **Unresolved-resonance probability tables (`L1_ND_ProbTable.v`, `Purr`):** Probability normalization (`sum p_b = 1`), monotone total-xs band ordering, and Bondarenko effective-xs moment bounds over deterministic `SplitMix64` ladders.
5. **Multigroup & Bondarenko collapse (`L1_ND_GroupCollapse.v`, `Collapse`, `Atg_compress`):** Reaction-rate conservation under flux-weighted collapse, `P0` scattering-row sum closure, and `PAV` isotonic monotonicity.
6. **Covariance conditioning (`L1_ND_Covariance.v`, `Covariance`):** Symmetry preservation, Frobenius-optimal PSD spectral clipping, and `LL^T` Cholesky reconstruction error bounds.
7. **Canonical `ZAI` & `Schema 3.x-CE` invariants (`L1_ND_SchemaCe.v`, `Atome_units.Nuclide_id`, `Validate`):** `ZAI` encode/decode bijectivity, strictly ascending union energy-grid superset invariants, and pointwise reaction-sum soundness.
8. **OxCaml compile-time safety & C-FFI discipline (`lib/`, `hdf5_stubs.c`):** Phantom physical units, directed `Group_idx.{src,dst}`, `@@ portable` domain safety, `[@zero_alloc strict]` hot predicates, `static_assert` ABI checks, GC lock discipline, and deterministic HDF5 SHA-256 seals.
9. **Differential oracle parity (`scripts/bench_njoy_parity.sh`):** Numeric agreement against pinned `NJOY2016` (`2016.80`) and `8`-nuclide `ACE` cross-validation with `atome-mc`.

---

## 2. Out of Scope (Empirical or External TCB)

- **Physical accuracy of raw nuclear evaluations:** Measurement or evaluation errors inside `JEFF-3.3`, `ENDF/B-VIII.1`, `JEFF-4.0`, or `JENDL-5` are outside proof scope.
- **Finite-ladder variance of `PURR`:** Probability-table algebraic theorems hold per finite sample; statistical adequacy of `64` ladders is verified empirically against `NJOY2016 PURR` and integral benchmarks.
- **Compiler, runtime & external libraries:** `OxCaml 5.4.0+ox` compiler/runtime, C compiler, `libhdf5`, OS filesystem, and hardware remain in the TCB.
- **Regulatory certification:** Formal proofs and differential parity checks strengthen assurance but do not constitute nuclear safety-licensing qualification (e.g., ASME NQA-1 / ISO 19443).