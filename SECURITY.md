# Security Policy (`atome-ndgen`)

## Supported Versions

| Version | Status |
| :--- | :--- |
| `0.1.x` | Supported (active security & correctness fixes) |
| `< 0.1.0` | Unsupported |

## Reporting a Vulnerability

Please report security issues privately by emailing **contact@buzzybis.com**. Do **not** open a public GitHub issue or pull request for an unpatched vulnerability.

Include:
- Affected library, module, and version (`0.1.x`).
- Minimal reproduction case or malformed `ENDF-6`/`GENDF`/`ERRORR`/JSON/HDF5 input triggering the issue.
- Impact assessment (crash/DoS on untrusted input, incorrect numeric invariant, silent checksum bypass, C-FFI memory issue, etc.).

We aim to acknowledge reports within **72 hours** and coordinate disclosure once a fix is verified.

## Security Scope & Safety Posture

- **Memory-safe OxCaml core:** Business logic, parsers, validators, and numerical pipelines are written in `OxCaml 5.4.0+ox` with phantom-typed physical units (`Atome_units`), directed group indices (`Group_idx.{src,dst}`), `@@ portable` domain isolation, and closed `Atome_error.*` error variants.
- **Audited low-level boundaries:**
  - `lib/atome_bundle/hdf5_stubs.c` isolates all C-FFI calls to `libhdf5` behind `static_assert` ABI checks, explicit OCaml GC runtime release/acquire discipline, and deterministic `untimed_create_plist` creation.
  - Hot-path `Endf_record` parsing guards `unsafe_*` accesses with explicit `SAFETY:` banners and is fuzzed via `QCheck` (`qcheck_endf_arbitrary_bytes_no_crash`).
- **In scope:** Crashes, out-of-bounds reads, integer overflows, or silent validation bypasses when ingesting untrusted `ENDF-6`, `GENDF`, `ERRORR`, JSON `region_mixtures`, or HDF5 bundle inputs; flaws in `hdf5_stubs.c` or SHA-256 manifest verification.
- **Out of scope:** Bugs inside external system `libhdf5`, external `NJOY2016` / `OpenMC` binaries, or regulatory nuclear safety-licensing qualification (see [`doc/TCB-BOUNDARIES.md`](doc/TCB-BOUNDARIES.md)).