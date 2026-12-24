# Done Milestones — `atome-ndgen`

Milestones **`M0`–`M10`** (`v0.1.0`) — core `JEFF-3.3` + `SPH` pipeline, standalone packaging, and JSON `region_mixtures` — are implemented and verified inside **`atome-ndgen`**.

For upcoming work through full `NJOY2016` replacement (`M11`–`M35`), see [ROADMAP.md](ROADMAP.md). For release versions, see [CHANGELOG.md](../CHANGELOG.md).

---

## Summary of Completed Compiler Milestones

### M0 — Typed OxCaml Workspace & Compile-Time Unit Safety
- Set up the OxCaml/Dune workspace with phantom-typed physical units (`barn`, `cm_inv`, `atom_per_b_cm`, `kelvin`, `ev`, `s_inv`) and strict incoming/outgoing energy group indices (`src` vs. `dst`).
- Added compile-fail tests confirming unit or group-direction mistakes are rejected before code runs.

### M1 — ENDF-6 & GENDF Compiler (`NuclearDataBundle` Schema `1.0`)
- Built zero-allocation parsers for `ENDF-6` (`MF=1/MT=458`, `MF=8` decay and yields) and `NJOY2016` `GENDF` multigroup tapes.
- Implemented `ECCO-33` condensation, Bondarenko background self-shielding (`T`, `sigma0`), closure checks, and SHA-256-locked HDF5 + JSON emission.

### M7a — Pin Form Factors & OpenMC Lattice Helpers (Schema `1.5`)
- Extended HDF5 schema (`1.5.0`) to carry pin-by-pin fission form factors (`/pin_recon/{region}/form_factors`).
- Added headless **OpenMC** XML deck emitters (`emit-openmc-supercell`, `emit-openmc-tier1-decks`) and HDF5 `statepoint` tally extractors (`sph-from-openmc`, `pin-recon-from-openmc`) directly in OxCaml.

### M8c — Nuclear Data Uncertainty Parsing & Cholesky Packing (Schema `2.0`)
- Built the `ERRORR` (`MF=31/33/35`) covariance parser, PSD eigenvalue clipping, and Cholesky factor packing under `/uq/covariances/` (`Schema 2.0.0`).

### M9 / M10 (`v0.1.0`) — Standalone `JEFF-3.3` + `SPH` Compiler & Config-Driven Builds
- Expanded the default `JEFF-3.3` pipeline with `"inelastic"` (`MT=4`), `PCHIP` + `PAV` Bondarenko compression, and twin heterogeneous/homogenized `OpenMC` color-set decks for automatic Selengut `SPH` factor extraction.
- Migrated all OxCaml libraries, CLI, tests, and pipeline scripts cleanly into standalone `atome-ndgen` (`Atome_endf.version = "0.1.0"`).
- Added optional JSON `"region_mixtures"` parsing in `Pipeline_config` and forwarded it through `Pipeline` into `Collapse.collapse_bundle_multiregion_branched`, disabling built-in defaults when custom mixtures are supplied.
- Verified **`74/74` OxCaml tests passing** (`dune runtest --profile release`), clean `dune build @fmt`, and automated `OxCaml 5.4.0+ox` Linux + macOS CI.
- Deferred items tracked in [ROADMAP.md](ROADMAP.md): coordinated package rename `atome_service_a` → `atome-ndgen` (`M11`), separate elastic/inelastic covariance tags `Schema 2.1` (`M20`), and 150–300 real-ENDF burnup nuclide expansion (`M25`).

---

- **Next Milestones (`M11`–`M35`):** [ROADMAP.md](ROADMAP.md)
- **Release Versions (`0.1.0`–`1.0.0`):** [CHANGELOG.md](../CHANGELOG.md)
