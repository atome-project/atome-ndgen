# atome-ndgen

**`atome-ndgen`** is the nuclear data compiler of the **[Atome Project](https://github.com/atome-project)**.

Written in **OxCaml**, it compiles raw public nuclear data evaluations (`JEFF-3.3`, `ENDF/B-VIII.1`, `JENDL-5`) into SHA-256-checked HDF5 `NuclearDataBundle` archives (`Schema 2.0.0`) for [`atome-nuclear`](https://github.com/atome-project/atome-nuclear) (built atop [`atome-core`](https://github.com/atome-project/atome-core)). Builds are parameterized by JSON `region_mixtures` so no reactor layout is hard-coded inside the compiler.

Release **`0.1.0` (`M10`)** delivers the standalone OxCaml baseline (`JEFF-3.3` Schema `2.0.0`, JSON `region_mixtures`, `74/74` OxCaml + `QCheck` tests, clean `dune build @fmt`, and CI on `OxCaml 5.4.0+ox`).

## Compiler Requirement (`OxCaml 5.4.0+ox`)

Standard OCaml cannot compile this repository. It requires **OxCaml `5.4.0+ox`** (Jane Street's OCaml fork with mode/layout/capsule extensions: `@@ portable`, `[@@zero_alloc]`, `: immutable_data`, `let mutable`, and `Capsule`), versioned in sync with the `0.1.0` release as a standalone git tag (not published to crates.io or opam).

Create a local switch inside the repository (`_opam/` is git-ignored):

```bash
opam switch create . ocaml-variants.5.4.0+ox \
  --repositories="ox=git+https://github.com/oxcaml/opam-repository.git,default=https://opam.ocaml.org"
opam install --yes . --deps-only --with-test
opam install --yes ocamlformat.0.29.0+ox
```

---

## Verified Baseline (`0.1.0` / `M10`)

- **Tests:** **`74/74` passing** (`make test`, including `load_config_region_mixtures`, `load_config_negative_errors`, arbitrary-byte `Endf_record` fuzzing, Bondarenko PCHIP/PAV, `ERRORR` PSD clipping, and HDF5 round-trips).
- **Formatting:** clean under `dune build @fmt` (`make fmt-check`).
- **Safety:** phantom-typed physical units and directed energy-group indexing checked at compile time.

---

## Quick Start

```bash
make check-all   # Run fmt-check, bash syntax checks, build, test, and version check
make build       # Release build (dune build --profile release)
make test        # Run all 74 OxCaml tests
make fmt-check   # Check ocamlformat compliance
# Pass OPAM_SWITCH=/path/to/switch if using an external 5.4.0+ox switch
```

---

## Repository Layout

| Path | Contents |
| :--- | :--- |
| `lib/` | OxCaml libraries (`atome_units`, `atome_endf`, `atome_bundle`, `atome_log`, `atome_error`) |
| `bin/` | Standalone compiler CLI (`main.exe`) |
| `test/` | `74` unit, property (`QCheck`), and HDF5 validation tests |
| `scripts/` | `JEFF-3.3` retrieval/collapse pipeline and `NJOY2016` parity helpers |
| `.github/workflows/` | GitHub Actions CI (`ci.yml` on `OxCaml 5.4.0+ox`) |
| `Makefile` | Root `help`, `build`, `test`, `fmt`, `fmt-check`, and `check-all` targets |
| `CHANGELOG.md` | Version history and release map (`0.1.0` = `M10` to `1.0.0` = `M35`) |

---

## Documentation

- [**Overview (`doc/OVERVIEW.md`)**](doc/OVERVIEW.md) — Directory structure and bundle contract with `atome-nuclear`.
- [**Done Milestones (`doc/DONE-MILESTONES.md`)**](doc/DONE-MILESTONES.md) — Completed work through `M10` (`v0.1.0`).
- [**Roadmap (`doc/ROADMAP.md`)**](doc/ROADMAP.md) — Staged plan from `M11` to `M35` to retire `NJOY2016` from production.
- [**Validation Thresholds (`doc/ROADMAP-VALIDATION-THRESHOLDS.md`)**](doc/ROADMAP-VALIDATION-THRESHOLDS.md) — Exact accuracy and reproducibility targets.
- [**Changelog (`CHANGELOG.md`)**](CHANGELOG.md) — Release history and version map.

---

## Companion Repositories

- [`.github`](https://github.com/atome-project/.github) · [`atome-core`](https://github.com/atome-project/atome-core) · [`atome-nuclear`](https://github.com/atome-project/atome-nuclear) · [`atome-results`](https://github.com/atome-project/atome-results) · [`atome-articles`](https://github.com/atome-project/atome-articles) · [`atome-proof-layering`](https://github.com/atome-project/atome-proof-layering) · [`atome-mc`](https://github.com/atome-project/atome-mc)

## Licenses

- **Source code:** MIT License ([`LICENSE`](LICENSE)).
- **Documentation and non-code assets:** CC-BY 4.0 ([`doc/LICENSE`](doc/LICENSE)).
