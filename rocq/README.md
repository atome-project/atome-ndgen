# `atome-ndgen/rocq/` — Layer 1 Formal Proofs (`AtomeNdgen`)

Out-of-tree **Dune** (`3.25` / `rocq 0.11`) Rocq `9.3.1` + Flocq `4.2.2` + Interval `4.11.5` build for the `7` nuclear-data compiler Layer 1 theory modules (**`21/21`** headline theorems, **`217 Qed.`**).

**Status:** **Active** — all `7` `theories/*.v` modules are proved and verified (`21/21` headline theorems, `217 Qed.`, `0 Admitted`, `0` custom axioms: `1` closed, `20` stdlib-classical). `make check-rocq-all` compiles all `7` modules out-of-tree into `rocq/_build/default/theories/` and enforces style, strict axioms, `21/21` `Print Assumptions`, `10/10` switch lock, and the `35`-row `doc/BRIDGE-MAP.md` bijection.

## Strict Switch Isolation (`atome-rocq` vs. `OxCaml 5.4.0+ox`)

Do **not** mix `atome-ndgen`'s `OxCaml 5.4.0+ox` switch (`OPAM_SWITCH`) with the shared `atome-rocq` (OCaml `5.3.0`) switch (`ROCQ_SWITCH`). Root `dune` excludes this directory via `(dirs :standard \ rocq)`.

```bash
opam switch create atome-rocq ocaml-base-compiler.5.3.0
opam repo add --all-switches --set-default coq-released https://rocq-prover.org/opam/released
opam switch import --switch=atome-rocq rocq/atome-rocq.opam.switch
make check-rocq-switch   # verify all 10 tracked packages against the lock
```

## Commands (from repo root)

- `make rocq` — out-of-tree Dune build under `rocq/_build/default/theories/` (`ROCQ_SWITCH=atome-rocq`)
- `make rocq-clean` — remove `rocq/_build/`
- `make check-rocq-style` — enforce SPDX, 80-col, canonical banners, ASCII `<=`/`>=`
- `make check-axioms` / `make check-axioms-strict` — fail-closed axiom audit
- `make check-assumptions` — fail-closed `21/21` `Print Assumptions` audit on headline theorems
- `make check-rocq-switch` — verify all `10/10` installed packages match `rocq/atome-rocq.opam.switch`
- `make check-bridge-map` — verify `35`-row (`21/21` Rocq) theorem-to-artifact bijection
- `make check-rocq-all` — run build + style + strict axioms + assumptions + switch + bridge

## Modules

| File | Headline Theorems | `Qed.` Count | Status |
| :--- | :---: | :---: | :--- |
| `theories/L1_ND_Interp.v` | `3` | `25` | Active |
| `theories/L1_ND_Resonance.v` | `3` | `31` | Active |
| `theories/L1_ND_Doppler.v` | `3` | `71` | Active |
| `theories/L1_ND_ProbTable.v` | `3` | `32` | Active |
| `theories/L1_ND_GroupCollapse.v` | `3` | `36` | Active |
| `theories/L1_ND_Covariance.v` | `3` | `13` | Active |
| `theories/L1_ND_SchemaCe.v` | `3` | `9` | Active |
| **Total** | **`21/21`** | **`217`** | **Active** |

## Conventions

- Line 1: `(* SPDX-License-Identifier: MIT *)`, max `80` columns (`scripts/check_rocq_style.sh`).
- Canonical exact 80-column unique section banners: `(* - <name> section ... - *)`.
- ASCII comparisons (`<=` / `>=`) only; zero stray `.vo`/`.glob`/`.aux` files in `rocq/theories/`.
- Zero `Admitted` at code position; every headline theorem is listed in [`../doc/BRIDGE-MAP.md`](../doc/BRIDGE-MAP.md).
- Concrete non-vacuity witnesses required for every conditional or probabilistic statement.
