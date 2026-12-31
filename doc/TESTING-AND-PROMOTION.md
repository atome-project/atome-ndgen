# Verification Gates & Audit Status — `atome-ndgen`

The five verification gates for `atome-ndgen` and their live status. Pending external checks are marked honestly and never silently skipped.

## Gate Status Summary (`0.2.0`)

| Gate | Name | Status |
| :--- | :--- | :--- |
| 1 | OxCaml type/mode/`zero_alloc` checks, `Validate`, and `Alcotest`/`QCheck` regression | **Active** — **`130/130`** tests green on `OxCaml 5.4.0+ox` |
| 2 | C-FFI (`hdf5_stubs.c`) integrity + `NJOY2016`/`OpenMC`/`ACE` differential parity | Partial — `hdf5_stubs.c`, `Schema 2.0.0`, `Schema 3.0.0-ce`, `M30`/`M35` offline, `build-ce`, `build-native-mg` & `--no-njoy` **active**; `v8b` `JEFF-3.3` + `OpenMC` parity achieved; remaining `< 10 pcm` closure & `8`-nuclide `ACE` cross-validation pending |
| 3 | Formatting, strict warning wall, shell lint, and version lock | **Active** — `dune build @fmt`, `check_ocaml_style.sh`, `shellcheck -S error -x`, `check_status_claims.sh` |
| 4 | Honest TCB, preconditions & caveat alignment | **Active** — [`TCB-BOUNDARIES.md`](TCB-BOUNDARIES.md) published with mandatory caveats |
| 5 | Standalone packaging & CI gate | **Active** — `oxcaml` (`ubuntu-latest` + `macos-latest`) → `ci-gate` |

## Gate Details

### Gate 1 — OxCaml Type/Mode Safety & Regression Suite
- Commands: `make build`, `make test`, `make check-all`.
- Enforces `dune` warning wall (`-w +a-4-9-40-41-42-44-45-70`), phantom physical units, `@@ portable`, `[@zero_alloc]`, and all **`130/130`** Alcotest + `QCheck` tests.

### Gate 2 — C-FFI Integrity & Differential Oracle Parity
- Active: `hdf5_stubs.c` compiled with `-Wall -Wextra -Wpedantic`, `static_assert` ABI checks, `test_bundle_io.ml`, `test_mf456_ce.ml`, `test_thermr_heatr.ml`, `test_burnup_posterior.ml` round-trips (`Schema 2.0.0` and `Schema 3.0.0-ce`), `build-ce`, `build-native-mg`, `inventory-info`, `emit-multilib-config`, `--no-njoy` dry-run, and deterministic SHA-256 manifests.
- External runs: `scripts/bench_njoy_parity.sh` tolerances against `NJOY2016` (`< 0.05%` pointwise, `<= 0.1%` URR, `<= 0.05%` multigroup, `<= 1e-4` covariance rel norm, `< 10 pcm` Superphénix) and `8`-nuclide `Schema 3.0.0-ce` ↔ `ACE` cross-validation with `atome-mc`.

### Gate 3 — Formatting, Strict Shell & Version Lock
- Commands: `make fmt-check`, `make check-ocaml-style`, `shellcheck -S error -x scripts/*.sh scripts/lib/*.sh` (Linux CI), `make check-status-claims`.
- Enforces `ocamlformat 0.29.0+ox`, SPDX headers, canonical `(* - <name> section - *)` banners, `.mli` module docstrings, zero `Obj.magic`/heap `ref`, strict shell quoting, and synchronized version numbers.

### Gate 4 — Honest TCB, Preconditions & Caveat Alignment
- [`TCB-BOUNDARIES.md`](TCB-BOUNDARIES.md) records the trust matrix, explicit non-goals (including no formal deductive proofs in `atome-ndgen`), mandatory caveats, and per-module precondition matrix.

### Gate 5 — Standalone Packaging & CI Gate
- `.github/workflows/ci.yml` runs `oxcaml` (`ubuntu-latest` + `macos-latest`) into required `ci-gate`.
