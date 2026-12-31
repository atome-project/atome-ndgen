# Overview — `atome-ndgen`

**`atome-ndgen`** is the standalone OxCaml nuclear data compiler of [`atome-project`](https://github.com/atome-project).

---

## Directory Structure

```text
.
├── .github/workflows/ci.yml              # CI (OxCaml 5.4.0+ox Linux+macOS -> ci-gate)
├── .ocamlformat / .clang-format          # Code formatting rules
├── CHANGELOG.md                          # Release history and version map (0.1.0 to 1.0.0)
├── LICENSE                               # MIT License (source code)
├── Makefile                              # OxCaml, audit & check-all targets
├── README.md                             # Landing page and quick start
├── SECURITY.md                           # Private disclosure and safety posture
├── atome-ndgen.opam                      # Opam package metadata (M11 rename complete)
├── bin/                                  # Standalone CLI entry point
├── doc/
│   ├── ARCHITECTURE-GUIDE.md             # Diagrams (assurance, pipeline, CI, OxCaml memory model)
│   ├── DONE-MILESTONES.md                # Completed compiler milestones (M0–M10)
│   ├── LICENSE                           # CC-BY 4.0 License (documentation)
│   ├── NJOY-MVP-SPEC.md                  # Full NJOY2016-replacement MVP & Schema 3.x-CE spec
│   ├── OVERVIEW.md                       # This document
│   ├── PROBLEM.md                        # Software assurance & verification scope
│   ├── ROADMAP-VALIDATION-THRESHOLDS.md  # Concrete numeric pass/fail targets (M10–M35)
│   ├── ROADMAP.md                        # Staged plan to full NJOY2016 replacement (M11–M35)
│   ├── TCB-BOUNDARIES.md                 # Trust matrix, mandatory caveats, threat model
│   ├── TESTING-AND-PROMOTION.md          # Five verification gates and live status
│   └── TODO.md                           # Actionable ND-1a..ND-4, ND-6 implementation checklist
├── dune / dune-project / dune-workspace  # Dune build definitions
├── lib/                                  # OxCaml ENDF-6, collapse, subgroup, covariance, HDF5 modules
├── scripts/                              # JEFF-3.3 pipeline, NJOY2016 parity & OxCaml/status audits
└── test/                                 # 130 Alcotest + QCheck unit/property/zero-alloc/IO tests
```

---

## How It Connects

```text
Public ENDF-6 tapes ──▶ atome-ndgen (OxCaml + JSON region_mixtures)
                          ├──▶ Schema 2.0/2.1 MG HDF5 Bundle ──▶ atome-nuclear
                          └──▶ Schema 3.0.0-ce CE HDF5 Bundle ──▶ atome-mc  (offline active; ACE gate pending)
```

- **Input:** Evaluated public nuclear data files (`JEFF-3.3`, `ENDF/B-VIII.1`, `JENDL-5`) and a JSON `region_mixtures` build config.
- **Output:** Versioned, SHA-256-checked HDF5 `NuclearDataBundle` archives (`bundle.h5` + `manifest.json`) — multigroup (`Schema 2.0.0`/`2.1.0`/`3.0.0`) for `atome-nuclear`, and continuous-energy (`Schema 3.0.0-ce`, offline active; external `8`-nuclide `ACE` cross-validation pending) for `atome-mc`.
- **Compiler & Scope:** Built on `OxCaml 5.4.0+ox` for static dimensional/mode/zero-alloc safety and native performance replacing Fortran `NJOY2016`. Formal deductive proofs (Rocq/Creusot/Kani) are intentionally scoped to the scientific computation solvers (`atome-core`, `atome-nuclear`, `atome-mc`, `atome-astro`), not `atome-ndgen`.
