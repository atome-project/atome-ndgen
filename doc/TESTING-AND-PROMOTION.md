# Verification Gates & Audit Status — `atome-ndgen`

The six verification gates (aligned with `atome-core`, `atome-nuclear`, and `atome-mc`) and their live status. Gates activate milestone by milestone; pending checks are marked honestly and never silently skipped.

## Gate Status Summary (`0.1.0` / `ND-5` + `M30`/`M35` offline, 2026-12-25)

| Gate | Name | Status |
| :--- | :--- | :--- |
| 1 | Zero unapproved axioms, locked Rocq switch, fresh bridge map | **Active** — `21/21` theorems (`217 Qed.`, `1` closed, `20` stdlib-classical, `0` disallowed), `10/10` locked packages, `35`-row bijection |
| 2 | OxCaml type/mode checks, `Validate`, and `Alcotest`/`QCheck` regression | **Active** — **`116/116`** tests green on `OxCaml 5.4.0+ox` |
| 3 | C-FFI (`hdf5_stubs.c`) integrity + `NJOY2016`/`ACE` differential parity | Partial — `hdf5_stubs.c`, `Schema 2.0.0`, `Schema 3.0.0-ce`, `M30`/`M35` offline, `build-ce`, `build-native-mg` & `--no-njoy` **active** offline; external `JEFF-3.3`/`NJOY2016`/`OpenMC-ACE` parity runs pending |
| 4 | Formatting, strict warning wall, shell lint, Rocq 80-col style | **Active** — `dune build @fmt`, `check_ocaml_style.sh`, `shellcheck -S error -x`, `check_rocq_style.sh` |
| 5 | Honest TCB, hypotheses & caveat alignment | **Active** — [`TCB-BOUNDARIES.md`](TCB-BOUNDARIES.md) published with mandatory caveats |
| 6 | Standalone packaging, switch isolation & CI gate | **Active** — `oxcaml` (Linux+macOS) + `rocq-replay` (`ubuntu-latest`) → `ci-gate` |

## Gate Details

### Gate 1 — Zero Unapproved Axioms, Locked Deps, Fresh Bridge Map
- Commands: `make rocq`, `make check-axioms-strict`, `make check-assumptions`, `make check-rocq-switch`, `make check-bridge-map`, `make check-rocq-all`.
- All `7` Rocq theory files pass `--strict` (`217 Qed.`, zero `Admitted`/custom axioms); `check_rocq_assumptions.sh` verifies **`21/21`** headline theorems (`1` closed, `20` stdlib-classical, `0` disallowed).
- `check_bridge_map.sh` verifies exact **`21/21`** `L1 Rocq` theorem bijection, all `35` unique `ND-*` rows, and every backticked artifact path in [`BRIDGE-MAP.md`](BRIDGE-MAP.md).

### Gate 2 — OxCaml Type/Mode Safety & Regression Suite
- Commands: `make build`, `make test`, `make check-all`.
- Enforces `dune` warning wall (`-w +a-4-9-40-41-42-44-45-70`), phantom physical units, `@@ portable`, `[@zero_alloc]`, and all **`116/116`** Alcotest + `QCheck` tests (Tracks 0–6 offline complete and `M11` package/CLI rename complete; external `JEFF-3.3`/`NJOY2016`/`OpenMC-ACE` parity gates pending).

### Gate 3 — C-FFI Integrity & Differential Oracle Parity
- Active: `hdf5_stubs.c` compiled with `-Wall -Wextra -Wpedantic`, `static_assert` ABI checks, `test_bundle_io.ml`, `test_mf456_ce.ml`, `test_thermr_heatr.ml`, `test_burnup_posterior.ml` round-trips (`Schema 2.0.0` and `Schema 3.0.0-ce`), `build-ce`, `build-native-mg`, `inventory-info`, `emit-multilib-config`, `--no-njoy` dry-run, and deterministic SHA-256 manifests.
- Pending external runs: `scripts/bench_njoy_parity.sh` tolerances against `NJOY2016` (`< 0.05%` pointwise, `<= 0.1%` URR, `<= 0.05%` multigroup, `<= 1e-4` covariance rel norm, `< 10 pcm` Superphénix) and `8`-nuclide `Schema 3.0.0-ce` ↔ `ACE` cross-validation with `atome-mc`.

### Gate 4 — Formatting, Strict Shell & Rocq Style
- Commands: `make fmt-check`, `make check-ocaml-style`, `shellcheck -S error -x scripts/*.sh scripts/lib/*.sh` (Linux CI), `make check-rocq-style`.
- Enforces `ocamlformat 0.29.0+ox`, SPDX headers, canonical `(* - <name> section - *)` banners, `.mli` module docstrings, zero `Obj.magic`, strict shell quoting, 80-col Rocq limits, ASCII `<=`/`>=`, and clean `rocq/theories/`.

### Gate 5 — Honest TCB, Hypotheses & Caveat Alignment
- [`TCB-BOUNDARIES.md`](TCB-BOUNDARIES.md) records the trust matrix, explicit non-goals, mandatory caveats, and hypothesis-preservation matrix. Any PR adding a theorem row to `BRIDGE-MAP.md` must verify caveat coverage here.

### Gate 6 — Standalone Packaging, Switch Isolation & CI Gate
- `.github/workflows/ci.yml` runs `oxcaml` (`ubuntu-latest` + `macos-latest`) and `rocq-replay` (`ubuntu-latest`) into required `ci-gate`.
- `OxCaml 5.4.0+ox` (`OPAM_SWITCH`) and `atome-rocq` OCaml `5.3.0` (`ROCQ_SWITCH`) stay strictly isolated via `(dirs :standard \ rocq)` in root `dune`.
