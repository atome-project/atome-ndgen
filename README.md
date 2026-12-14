# atome-ndgen

**`atome-ndgen`** is the nuclear data compiler of the **[Atome Project](https://github.com/atome-project)**.

Written in **OxCaml**, it reads raw public nuclear data evaluations (such as `JEFF-3.3` or `ENDF/B-VIII.1`) and compiles them into checksummed HDF5 cross-section and uncertainty bundles ready for `atome-core`. Over the next milestones, it replaces legacy Fortran `NJOY2016` step by step while using `NJOY2016` strictly as a verification check.

---

## What It Does

- **Parses raw ENDF-6 tapes:** Zero-allocation reader for cross sections, decay chains, fission yields, and uncertainty covariances.
- **Checks units at compile time:** Phantom types in OxCaml catch energy-group direction mistakes and physical unit mismatches before the program even runs.
- **Builds verified HDF5 bundles:** Writes self-contained, SHA-256-checked `NuclearDataBundle` archives for `atome-core`.
- **Prepares uncertainty data:** Packs multi-group nuclear data covariance matrices for GPU uncertainty studies.

---

## Repository Layout

| Path | Contents |
| :--- | :--- |
| `doc/` | Overview, done milestones, roadmap, validation thresholds, and documentation license |
| `ci/` | Continuous integration workflows (coming with M15) |
| `scripts/` | Nuclear data download and build pipelines (coming with M15) |
| `Makefile` | Common commands to build, test, and generate bundles |
| `CHANGELOG.md` | Version history and release map (`0.1.0` = M10 to `1.0.0` = M35) |
| `LICENSE` | MIT License for all source code |

---

## Documentation

- [**Overview (`doc/OVERVIEW.md`)**](doc/OVERVIEW.md) — Directory structure, component overview, and how `atome-ndgen` connects to the rest of the organization.
- [**Done Milestones (`doc/DONE-MILESTONES.md`)**](doc/DONE-MILESTONES.md) — Milestones `M0`–`M9` already implemented and verified.
- [**Roadmap (`doc/ROADMAP.md`)**](doc/ROADMAP.md) — Plan to achieve a 100% NJOY-free compiler (`M10` / `0.1.0` to `M35` / `1.0.0`).
- [**Validation Thresholds (`doc/ROADMAP-VALIDATION-THRESHOLDS.md`)**](doc/ROADMAP-VALIDATION-THRESHOLDS.md) — Exact accuracy and reproducibility targets for each milestone.
- [**Changelog (`CHANGELOG.md`)**](CHANGELOG.md) — Release history and version map (`0.1.0` = M10 to `1.0.0` = M35).

---

## Other Repositories

- [**`.github`**](https://github.com/atome-project/.github) — Organization overview, purpose, disclaimer, and contribution guide.
- [**`atome-core`**](https://github.com/atome-project/atome-core) — Rust and CUDA reactor physics solver.
- [**`atome-results`**](https://github.com/atome-project/atome-results) — Reactor models, validation studies, and PDF reports.

---

## Licenses

- **Source code:** MIT License ([`LICENSE`](LICENSE)).
- **Documentation and non-code assets:** CC-BY 4.0 ([`doc/LICENSE`](doc/LICENSE)).
