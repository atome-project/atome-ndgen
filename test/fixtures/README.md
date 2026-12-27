# Test Fixtures Provenance

## `endfb80_pu241_real.endf`

- **Source:** Official NNDC ENDF/B-VIII.0 neutron sub-library (`ENDF-B-VIII.0_neutrons/n-094_Pu_241.endf` inside `https://www.nndc.bnl.gov/endf-b8.0/zips/ENDF-B-VIII.0_neutrons.zip`)
- **License:** US DOE / Brookhaven National Laboratory (BNL) public-domain evaluated nuclear data (unmodified)
- **Material:** `94-Pu-241` (`MAT=9443`, `ZAI=942410`, `$Rev:: 1451 $  $Date:: 2018-01-17#$`)
- **Size:** `324292` bytes (`4267` lines)
- **SHA-256:** `8fe214040ef887a285e2593c2ca30f5d794bb2474c26baf43bcea645312b5f25`

Vendored as a compact real-world integration test fixture so `make test` and `make check-all` exercise `atome_endf` and both native pipelines (`build-native-mg` Schema 2.0.0 and `build-ce` Schema 3.0.0-ce) against authentic evaluated ENDF-6 data on every run:

- `MF=1`: `MT=451, 452, 455` (6-family delayed precursors), `456, 458` (prompt/decay fission energy)
- `MF=2/MT=151`: `LRU=1 LRF=3` (Reich-Moore RRR, `1e-5`–`300 eV`) and `LRU=2 LRF=2` (URR, `300 eV`–`40.2 keV`)
- `MF=3`: `23` reaction sections including `TAB1` jump discontinuity (`4.020000+4` repeated knot) and redundant MTs (`MT=1, 51..`)
- `MF=4`: `20` angular distribution sections
- `MF=5`: `MT=16, 17, 18, 91, 455` secondary energy spectra
- `MF=31/MT=456` and `MF=33/MT=2, 4, 16, 18, 102` real multigroup covariance blocks

## `endf_mf7_h_in_h2o_mini.endf`

- **Source:** Generated synthetic compact ENDF-6 `MF=7/MT=4` (`H_in_H2O`) thermal scattering law fixture (effective-temperature broadened symmetric `S(alpha, beta, T)`, `MAT=1`, `ZA=101`, `AWR=0.999167`, `SB=82.03 b`, `E_max=4.0 eV`, `T=[293.6 K, 600.0 K]`, 6 `beta` tables x 6 `alpha` knots)
- **Size:** `3645` bytes (`45` lines)
- **SHA-256:** `c40dd5df7d4acd15b2e1a88ad1da30971cdd344dab87cd96a63888dd4439202d`

Exercises `Mf7_thermal`, `Thermr` (including parallel `Par_endf` thermal transfer), and Schema `3.0.0` / `3.0.0-ce` HDF5 round-trips in `Native_pipeline`.
