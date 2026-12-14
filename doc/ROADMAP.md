# Roadmap — `atome-ndgen`

This roadmap tracks how `atome-ndgen` transitions from an OxCaml HDF5 compiler paired with `NJOY2016` into a **100% autonomous, Fortran-free nuclear data compiler** (`M10` to `M35`).

For completed work (`M0`–`M9`), see [Done Milestones](DONE-MILESTONES.md). For release versions (`0.1.0` = `M10` through `1.0.0` = `M35`), see [Changelog](../CHANGELOG.md). For exact numeric pass/fail targets, see [Validation Thresholds](ROADMAP-VALIDATION-THRESHOLDS.md).

---

## Milestones

### M10 (`v0.1.0`) — Full-Inventory Bundle & Burnup Chains (Before the Repo Split)
- Verify the complete 23-nuclide `JEFF-3.3` + `SPH` bundle (`Schema 2.0.0`) with full elastic and inelastic data.
- Expand decay, fission-yield, and activation parsing to 150–300 actinides, fission products, and absorbers for full-cycle burnup.
- Add separate elastic vs. inelastic uncertainty tags (`Schema 2.1`).

### M15 (`v0.2.0`) — Repository Split & Standalone Packaging
- Move the OxCaml `ENDF-6` and bundle compiler codebase cleanly into `atome-ndgen`.
- Publish versioned HDF5 bundles and SHA-256 manifests via GitHub Releases.
- Remove any reactor-specific constants from the library so builds are driven purely by config files.

### M20 (`v0.4.0`) — Remove `ERRORR` + Add Thermal Scattering & Fine Grids
- Implement a native parallel OxCaml covariance compiler (`errorr`), removing the first external Fortran `NJOY2016` call.
- Support fine energy group structures (`172`, `361`, `1968` groups) and thermal scattering laws (`MF=7` for water, heavy water, graphite, and `BeO`).

### M25 (`v0.6.0`) — Replace Pointwise NJOY Modules (`RECONR`, `BROADR`, `UNRESR`)
- Implement resonance reconstruction (`reconr`), exact `SIGMA1` Doppler broadening (`broadr`), and unresolved resonance self-shielding (`unresr`) in multicore OxCaml.
- Cross-check every isotope across `JEFF-3.3` and `ENDF/B-VIII.1` against `NJOY2016` pointwise outputs.

### M30 (`v0.8.0`) — Replace `GROUPR` + `THERMR` (Zero Fortran in Production)
- Implement native multigroup transfer matrix integration (`groupr`, Legendre orders `P0`–`P3`) and thermal bound-kernel scattering (`thermr`).
- Emit `HDF5 Schema 3.0.0` with separate elastic, inelastic, and thermal upscatter matrices.
- Retire `NJOY2016` from all production workflows (kept strictly as an optional CI check).

### M35 (`v1.0.0`) — Multi-Library Release Compendium
- Run automated CI builds across **`JEFF-3.3`**, **`JEFF-4.0`**, **`ENDF/B-VIII.1`**, and **`JENDL-5`** across standard fast and thermal group grids.
- Support posterior covariance adjustments produced by `atome-core`'s data assimilation pipeline.

---

## Companion Roadmaps

- [`atome-core` Roadmap](https://github.com/atome-project/atome-core/blob/main/doc/ROADMAP.md)
- [`atome-results` Roadmap](https://github.com/atome-project/atome-results/blob/main/doc/ROADMAP.md)
