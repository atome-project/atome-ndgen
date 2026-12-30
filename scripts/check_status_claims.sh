#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Drift detector for hand-maintained status claims in atome-ndgen docs.
set -euo pipefail
cd "$(dirname "$0")/.."

python3 - <<'PY'
import pathlib
import re
import sys

root = pathlib.Path(".")
issues = 0

def strip_coq_comments(src: str) -> str:
    out = []
    depth = 0
    i = 0
    n = len(src)
    while i < n:
        if src[i:i+2] == "(*":
            depth += 1
            i += 2
        elif depth > 0 and src[i:i+2] == "*)":
            depth -= 1
            i += 2
        else:
            if depth == 0:
                out.append(src[i])
            elif src[i] == "\n":
                out.append("\n")
            i += 1
    return "".join(out)

qed_re = re.compile(r"\bQed\s*\.")
qed = sum(len(qed_re.findall(strip_coq_comments(p.read_text(encoding="utf-8"))))
          for p in sorted((root / "rocq/theories").glob("*.v")))

assump = (root / "scripts/check_rocq_assumptions.sh").read_text(encoding="utf-8")
theorems = len(re.findall(r"^Print Assumptions\s+", assump, flags=re.MULTILINE))

dune_proj = (root / "dune-project").read_text(encoding="utf-8")
m_ver = re.search(r"^\(version\s+([0-9.]+)\)", dune_proj, flags=re.MULTILINE)
ver = m_ver.group(1) if m_ver else ""

readme = (root / "README.md").read_text(encoding="utf-8")
bridge = (root / "doc/BRIDGE-MAP.md").read_text(encoding="utf-8")
m_cnt = re.search(r"\*\*Count:\*\*\s+(\d+)\s+rows", bridge)
rows = int(m_cnt.group(1)) if m_cnt else -1

checks = [
    (bool(ver), "dune-project missing (version ...)"),
    (f"atome-ndgen {ver}" in (root / "Makefile").read_text(encoding="utf-8"), f"Makefile version check != {ver}"),
    (f"atome-ndgen {ver}" in (root / ".github/workflows/ci.yml").read_text(encoding="utf-8"), f"ci.yml version check != {ver}"),
    (f"{qed} Qed." in readme, f"README.md missing '{qed} Qed.'"),
    (f"{theorems}/{theorems}" in readme, f"README.md missing '{theorems}/{theorems}' theorems"),
    (f"{theorems}/{theorems}" in bridge, f"doc/BRIDGE-MAP.md missing '{theorems}/{theorems}' theorems"),
    (rows == 35, f"doc/BRIDGE-MAP.md Count row mismatch: expected 35, found {rows}"),
]
for ok, msg in checks:
    if not ok:
        print(f"check_status_claims: {msg}", file=sys.stderr)
        issues += 1

if issues:
    print(f"check_status_claims: {issues} drifted claim(s)", file=sys.stderr)
    sys.exit(1)

print(f"check_status_claims: OK (version={ver} qed={qed} theorems={theorems} rows={rows})")
PY
