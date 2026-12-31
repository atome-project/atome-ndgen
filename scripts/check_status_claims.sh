#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Drift detector for version lock and repository hygiene in atome-ndgen.
set -euo pipefail
cd "$(dirname "$0")/.."

python3 - <<'PY'
import pathlib
import re
import sys

root = pathlib.Path(".")
issues = 0

dune_proj = (root / "dune-project").read_text(encoding="utf-8")
m_ver = re.search(r"^\(version\s+([0-9.]+)\)", dune_proj, flags=re.MULTILINE)
ver = m_ver.group(1) if m_ver else ""

readme = (root / "README.md").read_text(encoding="utf-8")
makefile = (root / "Makefile").read_text(encoding="utf-8")
ci_yml = (root / ".github/workflows/ci.yml").read_text(encoding="utf-8")

excluded = {".git", "_build", "_opam"}
v_files = [
    p for p in root.rglob("*.v")
    if not any(part in excluded for part in p.parts)
]

checks = [
    (bool(ver), "dune-project missing (version ...)"),
    (f"atome-ndgen {ver}" in makefile, f"Makefile version check != {ver}"),
    (f"atome-ndgen {ver}" in ci_yml, f"ci.yml version check != {ver}"),
    (f"`{ver}`" in readme, f"README.md missing '`{ver}`'"),
    (not (root / "rocq").exists(), "unexpected rocq/ directory present in atome-ndgen"),
    (not v_files, f"unexpected Rocq source file(s) present: {[str(p) for p in v_files]}"),
]
for ok, msg in checks:
    if not ok:
        print(f"check_status_claims: {msg}", file=sys.stderr)
        issues += 1

if issues:
    print(f"check_status_claims: {issues} drifted claim(s)", file=sys.stderr)
    sys.exit(1)

print(f"check_status_claims: OK (version={ver})")
PY
