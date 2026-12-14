# Overview — `atome-ndgen`

**`atome-ndgen`** is the OxCaml nuclear data compiler of [`atome-project`](https://github.com/atome-project). This overview reflects the current state of the repository and will be updated as OxCaml modules, build configs, and tests are migrated and added.

---

## Directory Structure

```text
.
├── CHANGELOG.md                          # Release history and version map (0.1.0 to 1.0.0)
├── LICENSE                               # MIT License (source code)
├── Makefile                              # Commands to build, test, and generate bundles (placeholder)
├── README.md                             # Repository introduction and quick links
├── ci/                                   # Continuous integration workflows (placeholder)
├── doc/                                  # Repository documentation
│   ├── DONE-MILESTONES.md                # Completed nuclear data milestones (M0–M9)
│   ├── LICENSE                           # CC-BY 4.0 License (documentation)
│   ├── OVERVIEW.md                       # This directory and component overview
│   ├── ROADMAP-VALIDATION-THRESHOLDS.md  # Concrete numeric pass/fail targets (M10–M35)
│   └── ROADMAP.md                        # Upcoming nuclear data milestones (M10–M35)
└── scripts/                              # Nuclear data download and build pipelines (placeholder)
```

---

## Overview of the Repository

- **`doc/`** — Holds the repository documentation and the `CC-BY 4.0` documentation license (`DONE-MILESTONES.md`, `OVERVIEW.md`, `ROADMAP.md`, `ROADMAP-VALIDATION-THRESHOLDS.md`, and `LICENSE`).
- **`ci/`** — Placeholder directory for continuous integration workflows (builds, formatting, and cross-language bundle checks).
- **`scripts/`** — Placeholder directory for pipelines fetching raw nuclear data evaluations and assembling HDF5 bundles.
- **`Makefile`** — Root command entry point (currently a placeholder for build, test, and bundle-generation targets).
- **`CHANGELOG.md`** — Version history and shared milestone-to-version map (`0.1.0` = `M10` to `1.0.0` = `M35`).
- **`LICENSE` & `README.md`** — Repository MIT code license and landing overview page.

---

## How It Connects

`atome-ndgen` turns raw nuclear data libraries into verified binary inputs for `atome-core`:

```text
Public ENDF-6 tapes ──▶ atome-ndgen (OxCaml compiler) ──▶ Versioned HDF5 Bundle ──▶ atome-core (Rust + CUDA)
```

- **Input:** Evaluated public nuclear data files (`JEFF-3.3`, `ENDF/B-VIII.1`, `JENDL-5`).
- **Output:** Versioned, SHA-256-checked HDF5 `NuclearDataBundle` archives (`bundle.h5` + `manifest.json`).
- **Contract:** [`atome-core`](https://github.com/atome-project/atome-core) consumes the HDF5 bundle strictly through this versioned schema, while [`atome-results`](https://github.com/atome-project/atome-results) publishes the release archives used by benchmarks.
