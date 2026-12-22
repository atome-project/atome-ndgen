# Roadmap — `atome-ndgen`

This roadmap tracks how `atome-ndgen` transitions from an OxCaml HDF5 compiler paired with `NJOY2016` into a **100% autonomous, Fortran-free nuclear data compiler** (`M10` to `M35`).

For completed work (`M0`–`M9`), see [Done Milestones](DONE-MILESTONES.md). For release versions (`0.1.0` = `M10` through `1.0.0` = `M35`), see [Changelog](../CHANGELOG.md). For exact numeric pass/fail targets, see [Validation Thresholds](ROADMAP-VALIDATION-THRESHOLDS.md).

---

## Milestones

Each major compiler milestone (`M20`–`M35`) begins with a focused literature and specification sprint to lock `ENDF-6` format rules and `NJOY2016` algorithm references before writing code.

### M10 (`v0.1.0`) — Full-Inventory Bundle & Burnup Chains *(Status: Complete; burnup expansion & `Schema 2.1` deferred to `M20`–`M25`)*
- Verified the 22/23-nuclide `JEFF-3.3` + `SPH` bundle (`Schema 2.0.0`) with full elastic and inelastic data.
- 150–300 nuclide burnup chains and separate elastic vs. inelastic uncertainty tags (`Schema 2.1`) roll forward into `M20`–`M25`.

### M15 (`v0.2.0`) — Repository Split & Standalone Packaging *(Status: Complete)*
- Moved the OxCaml `ENDF-6` and bundle compiler codebase cleanly into standalone `atome-ndgen` (`72/72` tests green).
- Added JSON `"region_mixtures"` configuration so builds are driven purely by config files.
- Ready to publish versioned HDF5 bundles and SHA-256 manifests via GitHub Releases.

### M20 (`v0.4.0`) — Remove `ERRORR` + Add Thermal Scattering & Fine Grids *(Status: Planned)*
- **Literature sprint:** Audit the `ENDF-6` Formats Manual (`BNL-203218`, `MF=7` and `MF=31/33/35`) and `NJOY2016` Manual (`LA-UR-17-20093`, `ERRORR`) to lock exact covariance collapse and thermal scattering equations.
- Implement a native parallel OxCaml covariance compiler (`errorr`), removing the first external Fortran `NJOY2016` call.
- Support fine energy group structures (`172`, `361`, `1968` groups) and thermal scattering laws (`MF=7` for water, heavy water, graphite, and `BeO`).

### M25 (`v0.6.0`) — Replace Pointwise NJOY Modules (`RECONR`, `BROADR`, `UNRESR`) *(Status: Planned)*
- **Literature sprint:** Review `ENDF-6` `MF=2` resonance formalisms (`SLBW`, `MLBW`, `Reich–Moore`, `LRF=7`), Red Cullen's `PREPRO` / `SIGMA1` Doppler-broadening reports, `NJOY2016` (`RECONR`/`BROADR`/`UNRESR`), and JAEA `FRENDY` papers.
- Implement resonance reconstruction (`reconr`), exact `SIGMA1` Doppler broadening (`broadr`), and unresolved resonance self-shielding (`unresr`) in multicore OxCaml.
- Cross-check every isotope across `JEFF-3.3` and `ENDF/B-VIII.1` against `NJOY2016` pointwise outputs.

### M30 (`v0.8.0`) — Replace `GROUPR` + `THERMR` (Zero Fortran in Production) *(Status: Planned)*
- **Literature sprint:** Review `ENDF-6` `MF=4/5/6/7` secondary energy–angle transfer laws, `NJOY2016` (`GROUPR`/`THERMR`), and `GALILEE` multigroup and probability-table documentation.
- Implement native multigroup transfer matrix integration (`groupr`, Legendre orders `P0`–`P3`) and thermal bound-kernel scattering (`thermr`).
- Emit `HDF5 Schema 3.0.0` with separate elastic, inelastic, and thermal upscatter matrices.
- Retire `NJOY2016` from all production workflows (kept strictly as an optional CI check).

### M35 (`v1.0.0`) — Multi-Library Release Compendium *(Status: Planned)*
- **Literature sprint:** Audit evaluation release notes and benchmark deltas across `JEFF-3.3`, `JEFF-4.0`, `ENDF/B-VIII.1`, and `JENDL-5` before automating multi-library CI builds.
- Run automated CI builds across **`JEFF-3.3`**, **`JEFF-4.0`**, **`ENDF/B-VIII.1`**, and **`JENDL-5`** across standard fast and thermal group grids.
- Support posterior covariance adjustments produced by `atome-core`'s data assimilation pipeline.

---

## Companion Roadmaps

- [`atome-core` Roadmap](https://github.com/atome-project/atome-core/blob/main/doc/ROADMAP.md)
- [`atome-results` Roadmap](https://github.com/atome-project/atome-results/blob/main/doc/ROADMAP.md)
