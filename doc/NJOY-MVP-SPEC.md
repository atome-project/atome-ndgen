# `NJOY2016` Replacement MVP Specification — `atome-ndgen`

Concrete functional, mathematical, and data-schema specification for replacing **`NJOY2016` (`2016.80`)** with native multicore **OxCaml** inside **`atome-ndgen`** across all fast-spectrum SFR multigroup (`Schema 2.0.0`/`2.1.0` → `atome-nuclear`) and continuous-energy (`Schema 3.x-CE` → `atome-mc`) pipelines.

For the actionable step-by-step checklist, see [`TODO.md`](TODO.md). For numeric pass/fail thresholds, see [`ROADMAP-VALIDATION-THRESHOLDS.md`](ROADMAP-VALIDATION-THRESHOLDS.md). For assurance scope and TCB boundaries, see [`TCB-BOUNDARIES.md`](TCB-BOUNDARIES.md).

---

## 1. Current `NJOY2016` Footprint Audit

Audit of every external `NJOY2016` card emitted today by [`lib/atome_bundle/external_decks.ml`](../lib/atome_bundle/external_decks.ml) and executed by [`scripts/colab_jeff33_pipeline.sh`](../scripts/colab_jeff33_pipeline.sh):

| Legacy Module | Exact Emitted Parameters Today | Role in Pipeline | Replacement Strategy |
| :--- | :--- | :--- | :--- |
| **`moder`** | `20 -> -21` | ASCII-to-binary tape conversion | Eliminated automatically by native ASCII `ENDF-6` parsing |
| **`reconr`** | `err = 0.001`, `tempr = 0.0` | Reconstruct `MF=2/MT=151` resonances + linearize `MF=3` (`INT=2`) | Native `Reconr` (`ND-1a`/`ND-1b`) |
| **`broadr`** | `err = 0.001`, `emax = 2.0e6 eV`, `temp_grid_k` (`293.6–2500 K`) | Exact `SIGMA1` Cullen-Weisbin Doppler broadening | Native `Broadr` (`ND-2`) |
| **`purr`** | `20` probability bins, `64` ladders, fixed seed, `temp_grid_k`, `sigma0_grid_b` | Unresolved-resonance probability tables + `MF=2/MT=152` Bondarenko factors (replaced `unresr`, which overstated U-238 Doppler by 2.8 points) | Native `Purr` using deterministic `SplitMix64` (`ND-3`) |
| **`groupr`** | `ign=1` custom (`ECCO-33`) or `ign=20` (`ECCO-1968`); `iwt=4` `(0.10, 0.0253, 8.2085e5, 1.40e6)` or `iwt=-4` 1D slowing-down (`U-235/238`, `Pu-239/240`, `nflmax=200000`, `ninwt=0`, `jsigz=1`); `lord=3` (`P0..P3`); `MF=3`, `MF=6`, `MT=259`, actinide `MT=452/455/456` + `MF=5/MT=455` | Flux-weighted multigroup cross sections & scattering/fission transfer matrices | Native `Groupr` feeding existing `Collapse` + `Writer` (`ND-4`) |
| **`errorr`** | `mfcov = 33, 31, 35`, `irelco = 1`, `ign = 1` matching `GENDF` group bounds | Multigroup relative covariance tapes (`tape31`/`32`/`33`) | Native `Errorr_native` feeding existing `Covariance.psd_clip` (`ND-4`) |

---

## 2. MVP Scope vs. Post-MVP Boundary

### In MVP (`ND-1` → `ND-4`) — Retire `NJOY2016` on Fast-Spectrum MG + CE

- **Input:** Raw `ENDF-6` ASCII tapes (`JEFF-3.3`, `ENDF/B-VIII.1`) covering `MF=1/MT=451,458`, `MF=2/MT=151`, `MF=3`, `MF=4`, `MF=5`, `MF=6`, `MF=8/MT=454,457,459`, and `MF=31/33/35`.
- **Dual Output:**
  1. **Multigroup `HDF5 Schema 2.0.0` / `2.1.0`** (`atome-nuclear` — Superphénix 22/23-nuclide + elastic/inelastic + covariances + `SPH`).
  2. **Continuous-Energy `HDF5 Schema 3.x-CE`** (`atome-mc` `MC-2` — pointwise unionized grid + URR probability tables + secondary `MF=4/5/6`, emitted *before* multigroup collapse).
- **Production Independence:** Zero calls to Fortran `NJOY2016` in fast-spectrum generation scripts (`--no-njoy`). `NJOY2016` remains strictly as a differential verification oracle in CI/benchmarks.

### Deferred Post-MVP (`ND-6` / `M30`–`M35`)

- **`THERMR` (`MF=7` `S(alpha,beta)`):** Bound-kernel thermal scattering for `H2O`, `D2O`, graphite, `BeO` (matches `atome-mc` Decision `D4`, keeping OpenMC as oracle for thermal LWR domains until `M30`).
- **`HEATR` / `GAMINR` / `GASPR`:** KERMA heating, photon production, and explicit gas production (Tier 3 fusion / shielding extensions).
- **Full burnup & multi-library automation:** `150–300` real-ENDF burnup nuclides and automated CI builds across `JEFF-3.3`, `JEFF-4.0`, `ENDF/B-VIII.1`, and `JENDL-5`.

---

## 3. Module-by-Module Functional & Mathematical Spec

### 3.1 `ENDF-6` Record & Section Parsers

1. **`Endf_tab` (`TAB1` / `TAB2` + interpolation, [`endf_tab.mli`](../lib/atome_endf/endf_tab.mli)):**
   - **`TAB1` card layout:** header `CONT(C1, C2, L1, L2, NR, NP)` followed by `NR` integer pairs `(NBT_r, INT_r)` (`6` ints/card) and `NP` float pairs `(x_i, y_i)` (`6` floats/card).
   - **`TAB2` card layout:** header `CONT(C1, C2, L1, L2, NR, NZ)` followed by `NR` `(NBT_r, INT_r)` pairs and `NZ` child `TAB1` (or `LIST`) sub-records.
   - **Exact `INT=1..5` formulas on bracket `[x_i, x_{i+1}]`:**
     - `INT=1` (histogram): `y(x) = y_i`
     - `INT=2` (lin-lin): `y(x) = y_i + (y_{i+1} - y_i) * (x - x_i) / (x_{i+1} - x_i)`
     - `INT=3` (lin-log): `y(x) = y_i + (y_{i+1} - y_i) * ln(x / x_i) / ln(x_{i+1} / x_i)` (`x, x_i, x_{i+1} > 0`)
     - `INT=4` (log-lin): `y(x) = y_i * exp(ln(y_{i+1} / y_i) * (x - x_i) / (x_{i+1} - x_i))` (`y_i, y_{i+1} > 0`)
     - `INT=5` (log-log): `y(x) = y_i * (x / x_i) ^ (ln(y_{i+1} / y_i) / ln(x_{i+1} / x_i))` (`x, y > 0`)
   - Fail-closed `Atome_error.Endf_tab` on malformed `NBT`/`INT`, non-ascending `x`, out-of-range queries, or non-positive arguments to `INT=3..5`.
2. **`Mf2_resonance` (`MF=2/MT=151`, [`mf2_resonance.mli`](../lib/atome_endf/mf2_resonance.mli)):**
   - **Card layout:** `HEAD(ZA, AWR, 0, 0, NIS, 0)` → per isotope `CONT(ZAI, ABN, 0, LFW, NER, 0)` → per energy range `CONT(EL, EH, LRU, LRF, NRO, NAPS)` → `CONT(SPI, AP, 0, 0, NLS, 0)` → per orbital `l` `LIST(AWRI, QX, L, LRX, 6*NRS, NRS, ...)`.
   - **Channel kinematics (`l = 0, 1, 2`):** wave number `k = 2.196771e-3 * (AWRI / (AWRI + 1)) * sqrt(E)` `[fm^-1]`, `rho = k * a` (`a = AP` or `0.123 * AWRI^{1/3} + 0.08` `[fm]` when `NAPS = 0`):
     - Penetrabilities: `P_0 = rho`, `P_1 = rho^3 / (1 + rho^2)`, `P_2 = rho^5 / (9 + 3*rho^2 + rho^4)`.
     - Shift factors: `S_0 = 0`, `S_1 = -1 / (1 + rho^2)`, `S_2 = -(18 + 3*rho^2) / (9 + 3*rho^2 + rho^4)`.
     - Hard-sphere phase shifts: `phi_0 = rho`, `phi_1 = rho - atan(rho)`, `phi_2 = rho - atan(3*rho / (3 - rho^2))`.
   - **Resolved Resonance Range (`LRU=1`):**
     - `ND-1a`: `LRF=1` (`SLBW`) and `LRF=2` (`MLBW`) with statistical spin factor `g_J = (2J + 1) / (2 * (2I + 1))`, shifted peak `E_r' = E_r + ((S_l(E_r) - S_l(E)) / (2 * P_l(E_r))) * Gamma_n(E_r)`, energy-dependent neutron width `Gamma_n(E) = (P_l(E) / P_l(E_r)) * Gamma_n(E_r)`, and exact elastic/capture/fission Breit-Wigner sums (`sigma_t = sigma_el + sigma_fis + sigma_cap`).
     - `ND-1b`: `LRF=3` (`Reich-Moore`) reduced R-matrix with capture channel folded into `-i * Gamma_g / 2`, forming `K_{cc'} = sum_lambda (gamma_{lambda c} * gamma_{lambda c'}) / (E_lambda - E - i * Gamma_{lambda g} / 2)` and inverting `(I - i K)` per `(l, J)` spin group (`U = e^{-i phi} (I + i K)(I - i K)^{-1} e^{-i phi}`); plus `LRF=7` (`R-Matrix Limited`) for modern `JEFF-3.3`/`ENDF/B-VIII.1` structural/light nuclides.
   - **Unresolved Resonance Range (`LRU=2`):** `LRF=1` (energy-independent widths) and `LRF=2` (energy-dependent widths, `INT` interpolation) feeding `Purr`.
3. **`Mf3_xs` (`MF=3`, [`mf3_xs.mli`](../lib/atome_endf/mf3_xs.mli)):**
   - **Card layout:** `HEAD(ZA, AWR, 0, 0, 0, 0)` → `TAB1(QM, QI, 0, LR, NR, NP, ...)`.
   - Deterministic sorted union-grid merging across reactions with explicit tolerance clamping (`rel_tol <= 1e-12`).
4. **`Mf4_angle`, `Mf5_energy`, `Mf6_correlated` (`MF=4/5/6`):**
   - `MF=4`: `HEAD(ZA, AWR, 0, LTT, 0, 0)` → `CONT(0, AWR, LI, LCT, 0, 0)`; isotropic (`LTT=0`), Legendre moments (`LTT=1`), tabulated angular CDF (`LTT=2`), mixed (`LTT=3`).
   - `MF=5`: `NK` subsections with `LF=1` (arbitrary tabulated), `LF=5` (general evaporation), `LF=7` (Maxwellian fission), `LF=9` (evaporation), `LF=11` (Watt), `LF=12` (Madland-Nix) — incl. delayed fission spectra `MT=455`.
   - `MF=6`: `LAW=1` (continuum energy-angle), `LAW=2` (two-body discrete), `LAW=6` (n-body phase space), `LAW=7` (LAB energy-angle table), Kalbach-Mann systematics where required.
5. **`Mf3x_cov` (`MF=31/33/35`):**
   - Parse `NC`-type (derived redundant linear combination) and `NI`-type (`LB=0,1,2,3,4,5,6,8,9`) covariance sub-subsections with `MAT1`/`MT1` cross-reaction references.

### 3.2 Native `Reconr` (`ND-1a` / `ND-1b`, config [`njoy_pipeline.mli`](../lib/atome_endf/njoy_pipeline.mli))

- Reconstruct resolved-resonance cross sections on unionized critical grid (resonance peaks `E_r`, half-widths `E_r +/- k * Gamma/2`, range boundaries, and `MF=3` breakpoints).
- Add smooth `MF=3` background cross sections; enforce non-negativity (clamping negative `SLBW` wings only where `ENDF-6` dictates, logging flagged points).
- **Adaptive halving linearization (`INT=2`):** recursively bisect `[E_i, E_{i+1}]` until `|sigma_exact(E_mid) - sigma_lin(E_mid)| <= err * |sigma_exact(E_mid)| + err_floor_b` with defaults `err = 0.001`, `err_floor_b = 1e-10` (`default_reconr_config`), then optional thinning to drop redundant collinear knots.
- **Exact channel closure:** verify `sigma_t(E) = sum_{c in partials} sigma_c(E)` on the final grid within `<= 1e-12` relative tolerance at reconstruction knots.

### 3.3 Native `Broadr` — Exact `SIGMA1` / Cullen-Weisbin (`ND-2`)

- Define `alpha = A / (k_B * Delta T)` with `Delta T = T_target - T_ref > 0` (`k_B = 8.617333262e-5 eV/K`), reduced velocities `y = sqrt(alpha * E)`, `x = sqrt(alpha * E')`.
- Over each piecewise-linear `INT=2` segment `sigma(E') = A_k + B_k * E'` on `[E_k, E_{k+1}]` (i.e., `[x_k, x_{k+1}]`), evaluate the exact Doppler integral using analytical Gaussian moments:
  - `y^2 * sigma_T(y) = (1 / sqrt(pi)) * sum_k [ I(x_{k+1}, y) - I(x_k, y) ]` combining `F_n(z) = int_0^z u^n exp(-u^2) du` (`n = 0, 1, 2`) via `erf`/`erfc` and cancellation-free asymptotic tail expansion when `x > 4` or `|y - x| > 6`.
  - Truncate upper integral at `emax_ev = 2.0e6 eV` (`default_broadr_config`, matching `NJOY2016`), preserve exact `1/v` invariance (`sigma(E) = c / sqrt(E)` unchanged for all `Delta T > 0`), and keep linearization error `<= 0.001`.
- Parallelize over `(nuclide, T)` using the existing `Par` domain pool (`@@ portable` immutable inputs).

### 3.4 Native `Purr` — Deterministic URR Probability Tables (`ND-3`)

- **Deterministic PRNG:** Reuse counter-based **`SplitMix64`** (identical algorithm to `atome-core` `C19` and `atome-mc` `L1_MC_Prng.v`) keyed by `(zai, T_idx, e_idx, ladder_idx)` for bit-identical ladders across macOS and Linux.
- Sample `n_ladders = 64` resonance ladders per URR energy knot:
  - Wigner nearest-neighbor level spacing: `s = sqrt((-4 / pi) * ln(1 - u)) * D_bar`.
  - Porter-Thomas partial widths: `Gamma_c = Gamma_c_bar * chi^2_nu / nu` (`nu = 1` for neutron/capture channels or ENDF DOF).
- Bin total, elastic, fission, and capture cross sections into **`n_bins = 20`** probability bands (`default_purr_config`, matching `external_decks.ml`'s `20 64 0 0 /`), enforcing `prob_b >= 0`, `|sum_b prob_b - 1| <= 1e-14`, ascending `tot_b`, and `tot_b = ela_b + fis_b + cap_b`.
- Dual consumer: exports `T_{K}/urr/` directly into `Schema 3.0.0-ce` AND supplies Bondarenko self-shielded `MF=2/MT=152` factors to native `Groupr`.

### 3.5 Native `Groupr` (`ND-4`)

- Support arbitrary descending target group bounds (`ECCO-33`, `ECCO-1968`, future `172`/`361`).
- Weighting spectra (`flux_weight_mode` in [`njoy_pipeline.mli`](../lib/atome_endf/njoy_pipeline.mli)):
  - `Iwt4_analytic`: Maxwellian (`tb_ev = 0.0253`) + `1/E` + Watt/Cranberg fission (`tc_ev = 1.40e6`) split at `eb_ev = 0.10`, `ec_ev = 8.2085e5 eV`.
  - `Iwt_neg4_slowing_down`: single-nuclide 1D narrow-resonance slowing-down integral for `U-235` (`fehi=2000, sigpot=11.5`), `U-238` (`4000, 11.2`), `Pu-239` (`2000, 10.3`), `Pu-240` (`2000, 10.6`), `nflmax = 200000`, evaluated simultaneously across all `sigma0` knots.
- Compute Legendre `P_0..P_3` scattering transfer matrices from `MF=4/5/6` using adaptive Gauss-Legendre quadrature with exact CM→LAB cosine transformation (`row = dst`, `col = src` via `Atome_units.Group_idx`).
- Emit `MT=259` (`1/v`), actinide `MT=452/455/456` (`nubar`), and `MF=5/MT=455` (`chi_delayed`) directly into the existing `Gendf` IR consumed by `Collapse` and `Writer`.

### 3.6 Native `Errorr_native` (`ND-4`)

- Collapse `MF=31/33/35` covariance sub-subsections (`LB=0..9`) directly onto the target multigroup structure using native `Groupr` flux and group cross sections (`irelco = 1`, `relative = true`):
  - `LB=0,1,2,3,4`: piecewise-constant absolute/relative variance and cross-reaction blocks.
  - `LB=5,6`: symmetric/asymmetric relative covariance matrices over `(E_g, E_{g'})`.
  - `LB=8,9`: short-range variance contributions normalized by group width.
- Preserve exact symmetry (`C = C^T`) and pass directly into existing `Covariance.psd_clip` + lower-triangular Cholesky packing (`L L^T = C_clip`).

### 3.7 CLI & JSON Config Contract

| Subcommand / Flag | Milestone | Contract |
| :--- | :--- | :--- |
| `atome-ndgen reconr-check` | `ND-1a` | Offline synthetic `MF=2` (`SLBW`/`MLBW`) + `MF=3` reconstruction & closure self-test (keeps `version` = `atome-ndgen 0.1.0`) |
| `atome-ndgen build-ce <config.json> <out_dir>` | `ND-3` | Emits SHA-256-sealed `Schema 3.0.0-ce` (`bundle.h5` + `manifest.json`) for `atome-mc` `MC-2` |
| `atome-ndgen build-native-mg <config.json> <out_dir>` | `ND-4` | Emits `Schema 2.0.0`/`2.1.0` MG bundle natively (zero Fortran `NJOY2016` calls) |
| `scripts/colab_jeff33_pipeline.sh --no-njoy` | `ND-4` | Runs full pipeline via `build-native-mg` using existing JSON `"region_mixtures"` config |

---

## 4. HDF5 `Schema 3.x-CE` Contract (Bridge to `atome-mc` `MC-2`)

Emitted by `atome-ndgen` right after `ND-3` (`Reconr` + `Broadr` + `Purr` + `MF=4/5/6`), **before** any multigroup collapse:

```text
bundle_ce/
├── manifest.json                         # schema_version = "3.0.0-ce", SHA-256 of bundle.h5 & inputs
└── bundle.h5
    ├── /meta/
    │   ├── schema_version                # "3.0.0-ce"
    │   ├── library_id                    # e.g. "JEFF-3.3"
    │   ├── compiler_version              # "atome-ndgen ..."
    │   ├── sha256_provenance             # hex digest of sorted input ENDF-6 tapes
    │   ├── temperature_grid_k            # float64 [N_T], strictly ascending
    │   ├── nuclide_zais                  # int32 [N_nuc], strictly ascending (canonical ZAI)
    │   └── union_energy_grid_ev          # float64 [N_E], strictly ascending
    └── /nuclides/{Z}_{A}_{M}/
        ├── attrs: za, awr, liso, q_fission_ev
        ├── energy_grid_ev                # float64 [N_e_nuc], strictly ascending
        ├── union_grid_idx                # int32 [N_E], O(1) map union -> local bracket
        ├── T_{K}/
        │   ├── xs/{mt}                   # float64 [N_e_nuc], non-negative, MT=1 == sum partials
        │   └── urr/                      # present when MF=2 LRU=2 exists
        │       ├── e_grid_ev             # float64 [N_u], ascending
        │       ├── prob                  # float64 [N_u * 20], row sum == 1.0
        │       └── tot, ela, fis, cap    # float64 [N_u * 20], non-negative
        ├── nubar/{total,prompt,delayed}  # TAB1 arrays (actinides only)
        ├── mf4/{mt}                      # Legendre moments or tabulated angular CDF
        ├── mf5/{mt}                      # Secondary energy CDF (incl. MT=455 delayed chi)
        └── mf6/{mt}                      # Correlated energy-angle distributions
```

**Deterministic Seal:** Written using `hdf5_stubs.c`'s `untimed_create_plist` so identical inputs produce byte-identical `bundle.h5` and identical SHA-256 on macOS and Linux.

**Qualification Gate (`atome-mc` `MC-2`):** Cross-validate Schema `3.x-CE` against `atome-mc-data`'s independent ACE ingestion path on **`8` nuclides**: `U-238`, `Pu-239`, `U-235`, `Na-23`, `Fe-56`, `B-10`, `Li-6`, `Li-7`.

---

## 5. Native OxCaml Module Layout & Existing-Code Reuse

All native modules live inside the existing libraries, obeying `@@ portable`, `Atome_units`, `[@zero_alloc]` on hot predicates/kernels, closed `Atome_error.*` variants, and explicit `.mli` files:

| Native Module (Implemented Offline) | Library | Reuses Existing |
| :--- | :--- | :--- |
| `endf_tab.ml{,i}` | `atome_endf` | `Endf_record.tape`, `Atome_error` |
| `mf1_nubar.ml{,i}`, `mf2_resonance.ml{,i}`, `mf3_xs.ml{,i}` | `atome_endf` | `Endf_tab`, `Endf_record`, `Atome_units` |
| `reconr.ml{,i}`, `broadr.ml{,i}`, `purr.ml{,i}` | `atome_endf` | `Mf2_resonance`, `Mf3_xs`, `Atome_units` |
| `mf4_angle.ml{,i}`, `mf5_energy.ml{,i}`, `mf6_correlated.ml{,i}` | `atome_endf` | `Endf_tab`, `Endf_record` |
| `groupr.ml{,i}` | `atome_endf` | `Gendf` IR, `Group_idx.{src,dst}`, `Purr` |
| `mf3x_cov.ml{,i}`, `errorr_native.ml{,i}` | `atome_endf` | `Errorr` IR, `Groupr` flux/XS |
| `mf7_thermal.ml{,i}`, `thermr.ml{,i}`, `heatr_gaminr.ml{,i}` | `atome_endf` | `Endf_tab`, `Gendf.csr_scatter`, `Atome_units` |
| `ce_types.ml{,i}`, `ce_validate.ml{,i}`, `ce_writer.ml{,i}`, `ce_reader.ml{,i}`, `native_pipeline.ml{,i}` | `atome_bundle` | `Hdf5`, `hdf5_stubs.c`, `sha256_hex`, `Nuclide_id`, `Par` |

---

## 6. Numeric Acceptance Thresholds (Summary)

| Stage | Comparison Target | Pass Threshold |
| :--- | :--- | :--- |
| `Reconr` + `Broadr` (`ND-1b`/`ND-2`) | Pointwise vs `NJOY2016` (`JEFF-3.3` 22 nuclides) | `< 0.05%` pointwise, `< 0.01%` resonance integral |
| `Purr` (`ND-3`) | Self-shielded URR vs `NJOY2016 PURR` | `<= 0.1%` across `[1, 1e10]` barn dilutions |
| `Schema 3.x-CE` (`ND-3`) | vs independent `ACE` path (`atome-mc` `MC-2`) | `8`-nuclide pointwise & integral parity green |
| `Groupr` (`ND-4`) | Group XS vs `NJOY2016 GENDF` (`ECCO-33`) | `<= 0.05%` on all major reaction channels |
| `Errorr_native` (`ND-4`) | Relative cov norm vs `NJOY2016 ERRORR` | `<= 1e-4` across 23+ nuclides (`MF=31/33/35`) |
| Full-core Superphénix (`ND-4`) | `atome-nuclear` bundle parity | `< 10 pcm` reactivity difference |
| Reproducibility & Speed (`ND-4`) | macOS vs Linux SHA-256 / serial `NJOY2016` | Identical SHA-256; `>= 10x` multicore speedup |