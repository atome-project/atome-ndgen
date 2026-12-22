# Changelog — `atome-ndgen`

All notable changes to **`atome-ndgen`** are documented in this file.

Releases follow a shared project scale where **`0.1.0`** corresponds to **`M10`** and **`1.0.0`** corresponds to **`M35`**.

## Version Map (`0.1.0` → `1.0.0`)

| Version | Milestone | Status | Goal in `atome-ndgen` |
| :--- | :--- | :--- | :--- |
| **`0.1.0`** | **M10** | Complete *(burnup/v2.1 deferred)* | Verified 22/23-nuclide `JEFF-3.3` + `SPH` bundle (`Schema 2.0.0`) |
| **`0.2.0`** | **M15** | Complete | Standalone repo, JSON `region_mixtures`, `72/72` OxCaml tests passing |
| **`0.4.0`** | **M20** | Planned | Native OxCaml `errorr`, fine grids (`172`/`361`/`1968`), thermal `MF=7`, `Schema 2.1` |
| **`0.6.0`** | **M25** | Planned | Native OxCaml `reconr`, `broadr`, `unresr`, and 150–300 burnup nuclides |
| **`0.8.0`** | **M30** | Planned | Native `groupr` + `thermr` with **zero Fortran/NJOY** in production (`Schema 3.0`) |
| **`1.0.0`** | **M35** | Planned | Automated multi-library CI builds (`JEFF-3.3`, `JEFF-4.0`, `ENDF/B-VIII.1`, `JENDL-5`) |

Details and numeric pass/fail gates: [doc/ROADMAP.md](doc/ROADMAP.md) · [doc/ROADMAP-VALIDATION-THRESHOLDS.md](doc/ROADMAP-VALIDATION-THRESHOLDS.md).

---

## [0.2.0] — M15 Standalone Split & Config-Driven Builds (Unreleased Tag)

### Added
- Migrated standalone OxCaml workspace (`lib/`, `bin/`, `test/`, `dune*`, `atome_service_a.opam`, `scripts/`, `Makefile`, `.github/workflows/ci.yml`).
- Added optional JSON `"region_mixtures"` parsing and forwarding into multiregion collapse (`load_config_region_mixtures` test).

### Verified
- **`72/72` OxCaml tests passing** (`dune runtest --profile release`) and clean `dune build @fmt`.

---

## [0.1.0] — M10 `JEFF-3.3` Schema `2.0.0` Baseline

- Verified 22/23-nuclide `JEFF-3.3` + `PCHIP`/`PAV` Bondarenko compression + twin color-set `SPH` pipeline (`Schema 2.0.0`). See [doc/DONE-MILESTONES.md](doc/DONE-MILESTONES.md).
