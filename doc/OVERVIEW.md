# Overview — `atome-ndgen`

**`atome-ndgen`** is the standalone OxCaml nuclear data compiler of [`atome-project`](https://github.com/atome-project).

---

## Directory Structure

```text
.
├── .github/workflows/ci.yml              # CI (OxCaml 5.4.0+ox Linux+macOS: shellcheck, fmt, build, 74 tests, ci-gate)
├── .ocamlformat / .clang-format          # Code formatting rules
├── CHANGELOG.md                          # Release history and version map (0.1.0 to 1.0.0)
├── LICENSE                               # MIT License (source code)
├── Makefile                              # help, build, test, fmt, fmt-check, check-all (supports OPAM_SWITCH)
├── README.md                             # Landing page and quick start
├── atome_service_a.opam                  # Opam package metadata (rename planned in M11)
├── bin/                                  # Standalone CLI entry point
├── doc/
│   ├── DONE-MILESTONES.md                # Completed compiler milestones (M0–M10)
│   ├── LICENSE                           # CC-BY 4.0 License (documentation)
│   ├── OVERVIEW.md                       # This document
│   ├── ROADMAP-VALIDATION-THRESHOLDS.md  # Concrete numeric pass/fail targets (M10–M35)
│   └── ROADMAP.md                        # Staged plan to full NJOY2016 replacement (M11–M35)
├── dune / dune-project / dune-workspace  # Dune build definitions
├── lib/                                  # OxCaml ENDF-6, collapse, subgroup, covariance, HDF5 modules
├── scripts/                              # JEFF-3.3 pipeline & NJOY2016 parity helpers
└── test/                                 # 74 Alcotest + QCheck unit/property/IO tests
```

---

## How It Connects

```text
Public ENDF-6 tapes ──▶ atome-ndgen (OxCaml + JSON region_mixtures) ──▶ SHA-256 HDF5 Bundle ──▶ atome-nuclear
```

- **Input:** Evaluated public nuclear data files (`JEFF-3.3`, `ENDF/B-VIII.1`, `JENDL-5`) and a JSON `region_mixtures` build config.
- **Output:** Versioned, SHA-256-checked HDF5 `NuclearDataBundle` archives (`bundle.h5` + `manifest.json`).
- **Isolation:** Uses its own OxCaml `opam` switch (`5.4.0+ox`), separate from [`atome-proof-layering`](https://github.com/atome-project/atome-proof-layering).
