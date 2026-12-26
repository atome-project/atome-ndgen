# Validation Thresholds — `atome-ndgen`

These are the concrete numeric pass/fail gates required before closing each milestone in [ROADMAP.md](ROADMAP.md).

**Quick glossary of terms:**
- **ENDF-6:** Standard international file format for evaluated raw nuclear data libraries (`JEFF-3.3`, `ENDF/B-VIII.1`, `JENDL-5`).
- **HDF5 bundle:** Self-contained binary archive (`NuclearDataBundle`) produced by `atome-ndgen` and read by `atome-nuclear`.
- **NJOY2016 oracle:** Legacy Fortran nuclear data processor used strictly as a reference check while replacing each module in OxCaml.
- **pcm:** Per cent mille (`1e-5` reactivity), measuring tiny full-core reactivity differences caused by cross-section changes.

---

## M10 (`v0.1.0`) — Standalone `JEFF-3.3` + `SPH` Compiler

| Check | Pass Threshold |
| :--- | :--- |
| Standalone build, format, and test suite | `make check-all` green on Linux CI (`OxCaml 5.4.0+ox`) and macOS without cloning `atome-core` or `atome-nuclear` |
| 22/23-nuclide `JEFF-3.3` + `SPH` bundle validation | Passes all `Schema 2.0.0` and cross-language Rust/OxCaml HDF5 tests |
| Library generality | Builds accept JSON `region_mixtures`; no hard-coded layout required for custom configs |

## M11 (`v0.2.0`) — Package Naming Alignment

| Check | Pass Threshold |
| :--- | :--- |
| Coordinated package/CLI rename | `atome_service_a` → `atome-ndgen` passes `dune build`, `dune runtest`, and `atome-results` cross-language tests with zero broken callers *(M11 rename complete in `atome-ndgen`)* |

## M20 (`v0.4.0`) — Retire `ERRORR` + Thermal Scattering & Fine Grids (`Schema 2.1`)

| Check | Pass Threshold |
| :--- | :--- |
| Native OxCaml `errorr` vs. `NJOY2016` covariances | `<= 1e-4` relative matrix norm across 23+ nuclides (`MF=31/33/35`) |
| Legacy `ERRORR` dependency | Zero external calls to Fortran `NJOY2016 ERRORR` |
| Thermal `172` / `361`-group water & graphite bundles | Validate cleanly inside `atome-nuclear` (`Schema 2.1`) |

## M25 (`v0.6.0`) — Retire Pointwise Modules (`RECONR`, `BROADR`, `PURR`/`UNRESR`) & Burnup Expansion

| Check | Pass Threshold |
| :--- | :--- |
| Pointwise cross sections (`reconr` + `broadr`) vs. `NJOY2016` | `< 0.05%` pointwise error (`< 0.01%` resonance integral error) |
| Unresolved resonance probability tables (`purr`/`unresr`) vs. `NJOY2016` | `<= 0.1%` across `[1, 1e10]` barn background dilutions (`20` bins, `64` ladders, deterministic `SplitMix64`) |
| `Schema 3.x-CE` vs. independent `ACE` path (`atome-mc` `MC-2`) | `8`-nuclide cross-validation green (`U-238`, `Pu-239`, `U-235`, `Na-23`, `Fe-56`, `B-10`, `Li-6`, `Li-7`) |
| 150–300 nuclide burnup bundle reproducibility | Deterministic build with identical SHA-256 across macOS and Linux |
| Runtime performance | Strictly faster than single-threaded `NJOY2016` Fortran |

## M30 (`v0.8.0`) — Retire `GROUPR` + `THERMR` (Zero Fortran in Production, `Schema 3.0`)

| Check | Pass Threshold |
| :--- | :--- |
| Group cross sections vs. `NJOY2016` `GENDF` | `<= 0.05%` on all major reaction channels |
| Full-core reactivity parity (`atome-nuclear`) | `< 10 pcm` across Superphénix, `VERA PWR`, and `OECD/NEA` cores |
| Multicore OxCaml speed vs. serial `NJOY2016` | `>= 10x` speedup on full 200+ isotope libraries |
| Production stack independence | Zero calls to Fortran `NJOY2016` in any production script |

## M35 (`v1.0.0`) — Multi-Library Release Compendium

| Check | Pass Threshold |
| :--- | :--- |
| Automated multi-library CI pipeline | Regenerates, cross-verifies against oracle rules, and publishes `JEFF-3.3`, `JEFF-4.0`, `ENDF/B-VIII.1`, and `JENDL-5` bundles with SHA-256 manifests |
