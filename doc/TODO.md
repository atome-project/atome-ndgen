# Implementation TODO — `atome-ndgen`

Open items for **`atome-ndgen`** (standalone, Fortran-free `NJOY2016` replacement emitting `Schema 2.0/2.1` multigroup and `Schema 3.x-CE` continuous-energy HDF5 bundles).

For functional/schema specs, see [`NJOY-MVP-SPEC.md`](NJOY-MVP-SPEC.md); for assurance scope and TCB boundaries, see [`TCB-BOUNDARIES.md`](TCB-BOUNDARIES.md); for numeric gates, see [`ROADMAP-VALIDATION-THRESHOLDS.md`](ROADMAP-VALIDATION-THRESHOLDS.md).

---

## Completed Offline Baseline (`0.2.0`)

All offline implementation tracks (Tracks 0–4 and Track 6) are complete and verified (`130/130` OxCaml + `QCheck` tests, `atome-ndgen 0.2.0` CLI, zero external dependencies):
- **`ENDF-6` / `RECONR` (`ND-1a`/`1b`):** `TAB1`/`TAB2` (`INT=1..5`), `MF=3`, `MF=2/MT=151` (`SLBW`, `MLBW`, `Reich–Moore`, `R-Matrix Limited LRF=7`), `LRU=2` URR parsing, adaptive linearization, and knot thinning.
- **`BROADR` (`ND-2`):** exact Cullen-Weisbin `SIGMA1` Doppler broadening (`293.6–2500 K`), `1/v` invariance, semigroup composition, and `Par` domain parallelism (`50×` CPU speedup in Pass 3).
- **`PURR`, `MF=4/5/6` & `Schema 3.0.0-ce` (`ND-3`):** deterministic `SplitMix64` URR probability tables, `mf1_nubar`, `mf4_angle`, `mf5_energy`, `mf6_correlated`, and SHA-256-sealed `build-ce` bundles.
- **`GROUPR` & `ERRORR` (`ND-4`):** `iwt=4`/`-4` weighting, `P0..P3` transfer matrices, `MF=31/33/35` covariance processing, `build-native-mg`, and `--no-njoy` pipeline.
- **Post-MVP (`ND-6`):** `M11` rename to `atome-ndgen 0.2.0`, `M30` `Mf7_thermal`/`Thermr`/`Heatr_gaminr`, `M35` `180`-nuclide `Burnup_inventory` + `Posterior_cov` GLLS, structured JSON logging (`Atome_log.Json`), and strict `.mli`/`.ml` OCamlDoc separation.

```bash
# Inner dev loop (local _opam OxCaml switch):
make test
make fmt-check
make check-all
```

---

## Remaining Open Items (External Data & Reference Parity)

*`JEFF-3.3` `v8b` Colab run reached `+22.9 pcm` vs `NJOY2016` on 3D 919-SA Superphénix and `+0.5/+43.0/+71.0 pcm` CE+URR parity in `OpenMC 0.15.3`. Remaining:*

- [ ] Close **`< 10 pcm`** reactivity parity vs `NJOY2016` (`RECONR`, `BROADR`, `PURR`, `GROUPR`) across all `22` `JEFF-3.3` Superphénix nuclides (`< 0.05%` pointwise/MG XS, `<= 0.1%` URR self-shielding, byte-identical macOS/Linux SHA-256, `>= 10x` multicore speedup).
- [ ] Add `MF=32` resonance-parameter covariance processing and `<= 1e-4` relative-norm parity vs `NJOY2016 ERRORR`.
- [ ] Pass **`8`-nuclide cross-validation** (`U-238`, `Pu-239`, `U-235`, `Na-23`, `Fe-56`, `B-10`, `Li-6`, `Li-7`) against `atome-mc`/`atome-continuous-mc` independent `ACE` ingestion, plus Level 3 `export-openmc-h5`.
- [ ] Run automated external multi-library archive evaluations (`JEFF-3.3`, `JEFF-4.0`, `ENDF/B-VIII.1`, `JENDL-5`) and thermal `MF=7`/`HEATR`/`GAMINR` parity checks.
