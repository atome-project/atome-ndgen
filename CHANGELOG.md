# Changelog — `atome-ndgen`

All notable changes to **`atome-ndgen`** will be documented in this file.

Releases follow a shared project scale where **`0.1.0`** corresponds to Milestone **`M10`** (the first complete release) and **`1.0.0`** corresponds to Milestone **`M35`** (the final roadmap goal).

## Version Map (`0.1.0` → `1.0.0`)

| Version | Milestone | Goal in `atome-ndgen` |
| :--- | :--- | :--- |
| **`0.1.0`** | **M10** | Verified 23-nuclide `JEFF-3.3` + `SPH` bundle (`Schema 2.0/2.1`) and 150–300 nuclide burnup chains |
| **`0.2.0`** | **M15** | Clean repository split, standalone `dune` build/releases, and config-driven builds with no hard-coded reactors |
| **`0.4.0`** | **M20** | Native OxCaml covariance compiler (`errorr`, replacing Fortran `NJOY ERRORR`), fine grids, and thermal `MF=7` |
| **`0.6.0`** | **M25** | Native OxCaml resonance reconstruction (`reconr`), Doppler broadening (`broadr`), and self-shielding (`unresr`) |
| **`0.8.0`** | **M30** | Native multigroup & thermal transfer (`groupr` + `thermr`) with **zero Fortran/NJOY** in production (`Schema 3.0`) |
| **`1.0.0`** | **M35** | Automated multi-library CI builds (`JEFF-3.3`, `JEFF-4.0`, `ENDF/B-VIII.1`, `JENDL-5`) and assimilated bundles |

Details and numeric pass/fail gates: [doc/ROADMAP.md](doc/ROADMAP.md) · [doc/ROADMAP-VALIDATION-THRESHOLDS.md](doc/ROADMAP-VALIDATION-THRESHOLDS.md).

---

## [Unreleased]

### Added
- Initialized the standalone `atome-ndgen` repository scaffold (`ci/`, `doc/`, `scripts/`, `Makefile`).
- Added dual licensing: MIT ([`LICENSE`](LICENSE)) for source code and CC-BY 4.0 ([`doc/LICENSE`](doc/LICENSE)) for documentation.
- Added plain-language documentation covering the compiler role ([`doc/OVERVIEW.md`](doc/OVERVIEW.md)), already-completed work ([`doc/DONE-MILESTONES.md`](doc/DONE-MILESTONES.md)), future roadmap ([`doc/ROADMAP.md`](doc/ROADMAP.md)), and numeric pass/fail gates ([`doc/ROADMAP-VALIDATION-THRESHOLDS.md`](doc/ROADMAP-VALIDATION-THRESHOLDS.md)).

### Planned for `0.1.0` (`M10`)
- Validate and publish the complete 23-nuclide `JEFF-3.3` + color-set `SPH` bundle (`Schema 2.0.0`).
- Expand decay, fission-yield, and activation ingestion to 150–300 burnup nuclides.
- Tag separate elastic (`MT=2`) vs. inelastic (`MT=4`) covariance entries cleanly (`Schema 2.1`).

---

## Pre-`0.1.0` Prototype History (`M0`–`M9`)

The typed OxCaml `ENDF-6` / `GENDF` / `ERRORR` compiler (`service_a/`), compile-time physical unit checks, HDF5 `Schema 1.0–2.0` writers, OpenMC deck emitters, and 23-nuclide pipeline (`34/34` tests passing) were built and verified in the prototype monorepo before the split. See [doc/DONE-MILESTONES.md](doc/DONE-MILESTONES.md) for the full list.
