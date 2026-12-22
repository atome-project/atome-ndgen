# atome-ndgen

**`atome-ndgen`** is the nuclear data compiler of the **[Atome Project](https://github.com/atome-project)**.

Written in **OxCaml**, it compiles raw public nuclear data evaluations (`JEFF-3.3`, `ENDF/B-VIII.1`, `JENDL-5`) into SHA-256-checked HDF5 `NuclearDataBundle` archives (`Schema 2.0.0`) for [`atome-core`](https://github.com/atome-project/atome-core). Builds are parameterized by JSON `region_mixtures` so no reactor layout is hard-coded inside the compiler.

---

## Verified Baseline

- **Tests:** **`72/72` passing** (`make test`, including `load_config_region_mixtures`, Bondarenko PCHIP/PAV, `ERRORR` PSD clipping, and HDF5 round-trips).
- **Formatting:** clean under `dune build @fmt` (`make fmt-check`).
- **Safety:** phantom-typed physical units and directed energy-group indexing checked at compile time.

---

## Quick Start

```bash
make build       # Release build (dune build --profile release)
make test        # Run all 72 OxCaml tests
make fmt-check   # Check ocamlformat compliance
# Pass OPAM_SWITCH=/path/to/switch if using an external 5.4.0+ox switch
```

---

## Repository Layout

| Path | Contents |
| :--- | :--- |
| `lib/` | OxCaml libraries (`atome_units`, `atome_endf`, `atome_bundle`, `atome_log`, ...) |
| `bin/` | Standalone compiler CLI (`main.exe`) |
| `test/` | `72` unit, property (`QCheck`), and HDF5 validation tests |
| `scripts/` | `JEFF-3.3` retrieval/collapse pipeline and `NJOY2016` parity scripts |
| `.github/workflows/` | GitHub Actions CI (`ci.yml`) |
| `Makefile` | Root `build`, `test`, `fmt`, and `fmt-check` targets |
| `CHANGELOG.md` | Version history and release map (`0.1.0` = `M10` to `1.0.0` = `M35`) |

---

## Documentation

- [**Overview (`doc/OVERVIEW.md`)**](doc/OVERVIEW.md) — Directory structure and bundle contract with `atome-core`.
- [**Done Milestones (`doc/DONE-MILESTONES.md`)**](doc/DONE-MILESTONES.md) — Completed work through `M15` (`v0.2.0`).
- [**Roadmap (`doc/ROADMAP.md`)**](doc/ROADMAP.md) — Staged plan to retire `NJOY2016` from production (`M20`–`M35`).
- [**Validation Thresholds (`doc/ROADMAP-VALIDATION-THRESHOLDS.md`)**](doc/ROADMAP-VALIDATION-THRESHOLDS.md) — Exact accuracy and reproducibility targets.
- [**Changelog (`CHANGELOG.md`)**](CHANGELOG.md) — Release history and version map.

---

## Companion Repositories

- [`.github`](https://github.com/atome-project/.github) · [`atome-core`](https://github.com/atome-project/atome-core) · [`atome-results`](https://github.com/atome-project/atome-results) · [`atome-articles`](https://github.com/atome-project/atome-articles) · [`atome-proof-layering`](https://github.com/atome-project/atome-proof-layering) · [`atome-mc`](https://github.com/atome-project/atome-mc)

## Licenses

- **Source code:** MIT License ([`LICENSE`](LICENSE)).
- **Documentation and non-code assets:** CC-BY 4.0 ([`doc/LICENSE`](doc/LICENSE)).
