# Done Milestones — `atome-ndgen`

Milestones **`M0` through `M9`** for nuclear data preparation are already implemented and verified in the prototype OxCaml workspace (`service_a/`). They will migrate cleanly into **`atome-ndgen`** at Milestone `M15` (`v0.2.0`).

For upcoming work (`M10` to `M35`), see [ROADMAP.md](ROADMAP.md). For release versions, see [CHANGELOG.md](../CHANGELOG.md).

---

## Summary of Completed Nuclear Data Milestones (`M0`–`M9`)

### M0 — Typed OxCaml Workspace & Compile-Time Unit Safety
- Initialized the `service_a/` OxCaml/Dune workspace with phantom-typed physical units (`barn`, `cm_inv`, `atom_per_b_cm`, `kelvin`, `ev`, `s_inv`) and strict incoming/outgoing energy group indices (`src` vs. `dst`).
- Added compile-fail tests confirming unit or group-direction mistakes are rejected before code can run.

### M1 — ENDF-6 & GENDF Compiler (`NuclearDataBundle` Schema `1.0`)
- Built zero-allocation parsers for raw `ENDF-6` files (`MF=1/MT=458` fission energy, `MF=8` decay and fission-product yields) and `NJOY2016` `GENDF` multigroup tapes.
- Implemented `ECCO-33` group condensation, Bondarenko background self-shielding (`T`, `sigma0`), neutron-production matrix closure checks, and SHA-256-locked HDF5 + JSON bundle emission.
- Verified with `QCheck` property suites and cross-language Rust/OxCaml HDF5 round-trip tests.

### M7a — Pin Form Factors & OpenMC Lattice Helpers (Schema `1.5`)
- Extended the HDF5 schema (`1.5.0`) to carry pin-by-pin fission form factors (`/pin_recon/{region}/form_factors`).
- Added headless **OpenMC** XML deck emitters (`emit-openmc-supercell`, `emit-openmc-tier1-decks`) and HDF5 `statepoint` tally extractors (`sph-from-openmc`, `pin-recon-from-openmc`) without any Python glue.

### M8c — Nuclear Data Uncertainty Parsing & Cholesky Packing (Schema `2.0`)
- Built the `ERRORR` (`MF=31/33/35`) covariance parser (`Atome_endf.Errorr`), eigenvalue clipping for positive semidefiniteness, and Cholesky factor packing under `/uq/covariances/` (`Schema 2.0.0`).
- Automated end-to-end `JEFF-3.3` retrieval, `NJOY2016` processing, covariance assembly, and `OpenMC` processing (`scripts/colab_jeff33_pipeline.sh`), verified live with a 10-nuclide starter bundle on A100 GPU.

### M9 — Full 23-Nuclide Pipeline, Inelastic Slot & Twin Color-Set `SPH`
- Expanded the default `JEFF-3.3` pipeline to **23 nuclides** (8 actinides, oxygen, sodium, 10 `316Ti` steel isotopes, natural boron, and carbon).
- Added the explicit `"inelastic"` (`MT=4`) infinite-dilution cross-section slot (`11` reaction channels total) in `gendf.ml` and verified `MT=4` covariance tagging.
- Updated `external_decks.ml` to emit matched heterogeneous and homogenized `OpenMC` color-set decks for automatic Selengut `SPH` factor extraction, with `34/34` OxCaml tests passing.

---

- **Next Milestones (`M10`–`M35`):** [ROADMAP.md](ROADMAP.md)
- **Release Versions (`0.1.0`–`1.0.0`):** [CHANGELOG.md](../CHANGELOG.md)
