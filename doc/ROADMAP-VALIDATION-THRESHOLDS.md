# Validation Thresholds — `atome-ndgen`

These are the concrete numeric pass/fail gates required before closing each milestone in [ROADMAP.md](ROADMAP.md).

**Quick glossary of terms:**
- **ENDF-6:** Standard international file format for evaluated raw nuclear data libraries (`JEFF-3.3`, `ENDF/B-VIII.1`, `JENDL-5`).
- **HDF5 bundle:** Self-contained binary archive (`NuclearDataBundle`) produced by `atome-ndgen` and read by `atome-core`.
- **NJOY2016 oracle:** Legacy Fortran nuclear data processor used strictly as a reference check while replacing each module in OxCaml.
- **pcm:** Per cent mille (`1e-5` reactivity), measuring tiny full-core reactivity differences caused by cross-section changes.

---

## M10 — Full-Inventory Bundle & Burnup Chains

| Check | Pass Threshold |
| :--- | :--- |
| 23-nuclide `JEFF-3.3` + `SPH` bundle validation | Passes all schema and cross-language Rust/OxCaml HDF5 tests |
| 200+ nuclide burnup bundle reproducibility | Deterministic build with identical SHA-256 across macOS and Linux |

## M15 — Repository Split & Standalone Packaging

| Check | Pass Threshold |
| :--- | :--- |
| Standalone build and test suite | `dune build && dune runtest && dune build @fmt` green on Linux & macOS without cloning `atome-core` |
| Library generality | Zero hard-coded reactor constants in OxCaml source modules |

## M20 — Remove `ERRORR` + Thermal Scattering & Fine Grids

| Check | Pass Threshold |
| :--- | :--- |
| Native OxCaml `errorr` vs. `NJOY2016` covariances | `<= 1e-4` relative matrix norm across 23+ nuclides (`MF=31/33/35`) |
| Legacy `ERRORR` dependency | Zero external calls to Fortran `NJOY2016 ERRORR` |
| Thermal `172` / `361`-group water & graphite bundles | Validate cleanly inside `atome-core` |

## M25 — Replace Pointwise NJOY Modules (`RECONR`, `BROADR`, `UNRESR`)

| Check | Pass Threshold |
| :--- | :--- |
| Pointwise cross sections (`reconr` + `broadr`) vs. `NJOY2016` | `< 0.05%` pointwise error (`< 0.01%` resonance integral error) |
| Unresolved resonance tables (`unresr`) vs. `NJOY2016` | `<= 0.1%` across `[1, 1e10]` barn background dilutions |
| Runtime performance | Strictly faster than single-threaded `NJOY2016` Fortran |

## M30 — Replace `GROUPR` + `THERMR` (Zero Fortran in Production)

| Check | Pass Threshold |
| :--- | :--- |
| Group cross sections vs. `NJOY2016` `GENDF` | `<= 0.05%` on all major reaction channels |
| Full-core reactivity parity (`atome-core`) | `< 10 pcm` across Superphénix, `VERA PWR`, and `OECD/NEA` cores |
| Multicore OxCaml speed vs. serial `NJOY2016` | `>= 10x` speedup on full 200+ isotope libraries |
| Production stack independence | Zero calls to Fortran `NJOY2016` in any production script |

## M35 — Multi-Library Release Compendium

| Check | Pass Threshold |
| :--- | :--- |
| Automated multi-library CI pipeline | Regenerates, cross-verifies against oracle rules, and publishes `JEFF-3.3`, `JEFF-4.0`, `ENDF/B-VIII.1`, and `JENDL-5` bundles with SHA-256 manifests |
