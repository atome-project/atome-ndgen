# Overview — `atome-ndgen`

**`atome-ndgen`** is the standalone OxCaml nuclear data compiler of [`atome-project`](https://github.com/atome-project).

---

## Directory Structure

```text
.
├── .github/workflows/ci.yml              # CI (OxCaml 5.4.0+ox Linux+macOS + rocq-replay -> ci-gate)
├── .ocamlformat / .clang-format          # Code formatting rules
├── CHANGELOG.md                          # Release history and version map (0.1.0 to 1.0.0)
├── LICENSE                               # MIT License (source code)
├── Makefile                              # OxCaml, Rocq (ROCQ_SWITCH=atome-rocq), audit & check-all targets
├── README.md                             # Landing page and quick start
├── SECURITY.md                           # Private disclosure and safety posture
├── atome-ndgen.opam                      # Opam package metadata (M11 rename complete)
├── bin/                                  # Standalone CLI entry point
├── doc/
│   ├── ARCHITECTURE-GUIDE.md             # Vertical diagrams (stack, pipeline, isolation, CI)
│   ├── BRIDGE-MAP.md                     # Machine-checked 35-row (21/21 Rocq) theorem-to-artifact map
│   ├── DONE-MILESTONES.md                # Completed compiler milestones (M0–M10)
│   ├── LICENSE                           # CC-BY 4.0 License (documentation)
│   ├── NJOY-MVP-SPEC.md                  # Full NJOY2016-replacement MVP & Schema 3.x-CE spec
│   ├── OVERVIEW.md                       # This document
│   ├── PROBLEM.md                        # Bounded verification problem & non-goals
│   ├── PROOF-LAYERS.md                   # Layer 1 Rocq / Layer 2 OxCaml / Layer 3 C-FFI+oracle
│   ├── ROADMAP-VALIDATION-THRESHOLDS.md  # Concrete numeric pass/fail targets (M10–M35)
│   ├── ROADMAP.md                        # Staged plan to full NJOY2016 replacement (M11–M35)
│   ├── TCB-BOUNDARIES.md                 # Trust matrix, mandatory caveats, threat model
│   ├── TESTING-AND-PROMOTION.md          # Six verification gates and live status
│   └── TODO.md                           # Actionable ND-1a..ND-6 implementation checklist
├── dune / dune-project / dune-workspace  # Dune build definitions ((dirs :standard \ rocq))
├── lib/                                  # OxCaml ENDF-6, collapse, subgroup, covariance, HDF5 modules
├── rocq/                                 # Out-of-tree Dune Rocq Layer 1 proofs (AtomeNdgen, 7 files, 217 Qed.)
├── scripts/                              # JEFF-3.3 pipeline, NJOY2016 parity & Rocq/bridge audits
└── test/                                 # 116 Alcotest + QCheck unit/property/zero-alloc/IO tests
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
- **Switch Isolation:** Uses `OxCaml 5.4.0+ox` (`OPAM_SWITCH`) for `lib/`/`bin/`/`test/`, strictly isolated from the shared `atome-rocq` OCaml `5.3.0` switch (`ROCQ_SWITCH`) used by `rocq/`.
