# Roadmap — `atome-ndgen`

This roadmap tracks how `atome-ndgen` evolves from its standalone **`0.1.0` (`M10`)** baseline — an OxCaml HDF5 compiler paired with `NJOY2016` — into a **100% autonomous, Fortran-free nuclear data compiler** (`M11` to `M35`).

For completed work (`M0`–`M10`), see [Done Milestones](DONE-MILESTONES.md). For release versions (`0.1.0` = `M10` through `1.0.0` = `M35`), see [Changelog](../CHANGELOG.md). For exact numeric pass/fail targets, see [Validation Thresholds](ROADMAP-VALIDATION-THRESHOLDS.md).

---

## `NJOY2016` Module Retirement Matrix

| Legacy Fortran Module | Replaced In | OxCaml Status |
| :--- | :--- | :--- |
| **`ERRORR`** (`MF=31/33/35` covariances) | **`M20`** (`v0.4.0`) | Planned (first external NJOY call retired) |
| **`RECONR`** (`MF=2` resonance reconstruction) | **`M25`** (`v0.6.0`) | Planned |
| **`BROADR`** (`SIGMA1` Doppler broadening) | **`M25`** (`v0.6.0`) | Planned |
| **`UNRESR`** (unresolved resonance self-shielding) | **`M25`** (`v0.6.0`) | Planned |
| **`GROUPR`** (multigroup transfer matrices, `P0`–`P3`) | **`M30`** (`v0.8.0`) | Planned |
| **`THERMR`** (`MF=7` thermal bound-kernel scattering) | **`M30`** (`v0.8.0`) | Planned (**zero Fortran/NJOY in production**) |
| Multi-library automated builds (`NJOY` oracle CI only) | **`M35`** (`v1.0.0`) | Planned |

---

## Milestones

Each major compiler milestone (`M20`–`M35`) begins with a focused literature and specification sprint to lock `ENDF-6` format rules and `NJOY2016` algorithm references before writing code.

### M10 (`v0.1.0`) — Standalone `JEFF-3.3` + `SPH` Compiler *(Status: Complete)*
- Delivered standalone `atome-ndgen` (`74/74` OxCaml + `QCheck` tests, clean `dune build @fmt`, `OxCaml 5.4.0+ox` Linux + macOS CI) producing verified 22/23-nuclide `JEFF-3.3` + `SPH` bundles (`Schema 2.0.0`) with elastic and inelastic data.
- Added JSON `"region_mixtures"` configuration so builds are driven purely by config files.
- Deferred items: package rename (`M11`), separate elastic/inelastic covariance tags `Schema 2.1` (`M20`), and 150–300 nuclide burnup expansion (`M25`).

### M11 (`v0.2.0`) — Package Naming Alignment *(Status: Planned)*
- Coordinated rename of the opam package and CLI executable from `atome_service_a` → `atome-ndgen` in sync with `atome-results` cross-language tests and pipeline scripts.

### M20 (`v0.4.0`) — Retire `ERRORR` + Thermal Scattering & Fine Grids (`Schema 2.1`) *(Status: Planned)*
- **Literature sprint:** Audit the `ENDF-6` Formats Manual (`BNL-203218`, `MF=7` and `MF=31/33/35`) and `NJOY2016` Manual (`LA-UR-17-20093`, `ERRORR`) to lock exact covariance collapse and thermal scattering equations.
- Implement a native parallel OxCaml covariance compiler (`errorr`), removing the first external Fortran `NJOY2016` call.
- Support fine energy group structures (`172`, `361`, `1968` groups), thermal scattering laws (`MF=7` for water, heavy water, graphite, and `BeO`), and separate elastic vs. inelastic covariance tags (`Schema 2.1`).

### M25 (`v0.6.0`) — Retire Pointwise Modules (`RECONR`, `BROADR`, `UNRESR`) & Burnup Expansion *(Status: Planned)*
- **Literature sprint:** Review `ENDF-6` `MF=2` resonance formalisms (`SLBW`, `MLBW`, `Reich–Moore`, `LRF=7`), Red Cullen's `PREPRO` / `SIGMA1` Doppler-broadening reports, `NJOY2016` (`RECONR`/`BROADR`/`UNRESR`), and JAEA `FRENDY` papers.
- Implement resonance reconstruction (`reconr`), exact `SIGMA1` Doppler broadening (`broadr`), and unresolved resonance self-shielding (`unresr`) in multicore OxCaml.
- Expand default real-ENDF burnup inventory to **150–300 nuclides** and cross-check every isotope across `JEFF-3.3` and `ENDF/B-VIII.1` against `NJOY2016` pointwise outputs.

### M30 (`v0.8.0`) — Retire `GROUPR` + `THERMR` (Zero Fortran in Production, `Schema 3.0`) *(Status: Planned)*
- **Literature sprint:** Review `ENDF-6` `MF=4/5/6/7` secondary energy–angle transfer laws, `NJOY2016` (`GROUPR`/`THERMR`), and `GALILEE` multigroup and probability-table documentation.
- Implement native multigroup transfer matrix integration (`groupr`, Legendre orders `P0`–`P3`) and thermal bound-kernel scattering (`thermr`).
- Emit `HDF5 Schema 3.0.0` with separate elastic, inelastic, and thermal upscatter matrices.
- Retire `NJOY2016` from all production workflows (kept strictly as an optional CI oracle).

### M35 (`v1.0.0`) — Multi-Library Release Compendium *(Status: Planned)*
- **Literature sprint:** Audit evaluation release notes and benchmark deltas across `JEFF-3.3`, `JEFF-4.0`, `ENDF/B-VIII.1`, and `JENDL-5` before automating multi-library CI builds.
- Run automated CI builds across **`JEFF-3.3`**, **`JEFF-4.0`**, **`ENDF/B-VIII.1`**, and **`JENDL-5`** across standard fast and thermal group grids.
- Support posterior covariance adjustments produced by `atome-core` / `atome-nuclear`'s data assimilation pipeline.

---

## Companion Roadmaps

- [`atome-core` Roadmap](https://github.com/atome-project/atome-core/blob/main/doc/ROADMAP.md)
- [`atome-nuclear` Roadmap](https://github.com/atome-project/atome-nuclear/blob/main/doc/ROADMAP.md)
- [`atome-results` Roadmap](https://github.com/atome-project/atome-results/blob/main/doc/ROADMAP.md)
