#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Mechanically verifies doc/BRIDGE-MAP.md against:
#   1. scripts/check_rocq_assumptions.sh (exact 21/21 theorem bijection)
#   2. rocq/theories/*.v (every cited L1 theorem exists at code position)
#   3. Every backticked artifact path (*.v / *.ml / *.mli / *.c / *.sh) exists
#   4. Every row id (| ND-...) is unique

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

python3 - "${ROOT_DIR}" <<'PY'
import pathlib
import re
import sys

root = pathlib.Path(sys.argv[1])
bridge = (root / "doc" / "BRIDGE-MAP.md").read_text(encoding="utf-8")
assump = (root / "scripts" / "check_rocq_assumptions.sh").read_text(encoding="utf-8")

errors = []

# 1. Unique row ids
ids = re.findall(r"^\|\s*(ND-[A-Z]+-[0-9]+)\s*\|", bridge, flags=re.MULTILINE)
if len(ids) != len(set(ids)):
    seen = set()
    dupes = sorted({x for x in ids if x in seen or seen.add(x)})
    errors.append(f"BRIDGE-MAP.md contains duplicate ids: {dupes}")

# 2. Exact 21/21 L1 Rocq theorem bijection with scripts/check_rocq_assumptions.sh
assump_thms = re.findall(r"^Print Assumptions ([A-Za-z0-9_.]+)\.$", assump, flags=re.MULTILINE)
rocq_row_re = re.compile(
    r"^\|\s*ND-[A-Z]+-[0-9]+\s*\|\s*`([A-Za-z0-9_.]+)`\s*\|\s*L1 Rocq\s*\|\s*`(rocq/theories/[^`]+\.v)`\s*\|\s*([^|]+?)\s*\|",
    flags=re.MULTILINE,
)
rocq_rows = rocq_row_re.findall(bridge)
bridge_thms = [t for t, _, _ in rocq_rows]

if len(assump_thms) != 21:
    errors.append(f"check_rocq_assumptions.sh has {len(assump_thms)} theorems (expected 21)")
if len(bridge_thms) != len(set(bridge_thms)):
    errors.append("BRIDGE-MAP.md contains duplicate L1 Rocq theorem entries")
if set(bridge_thms) != set(assump_thms):
    missing = sorted(set(assump_thms) - set(bridge_thms))
    extra = sorted(set(bridge_thms) - set(assump_thms))
    if missing:
        errors.append(f"BRIDGE-MAP.md missing L1 Rocq theorems: {missing}")
    if extra:
        errors.append(f"BRIDGE-MAP.md has un-audited L1 Rocq theorems: {extra}")

# 3. Every cited Rocq theorem exists in its declared rocq/theories/*.v file and is active
for thm, rel_v, status in rocq_rows:
    if status.strip() != "active":
        errors.append(f"L1 Rocq row '{thm}' status is '{status.strip()}' (expected 'active')")
    vpath = root / rel_v
    if not vpath.is_file():
        errors.append(f"missing Rocq file: {rel_v}")
        continue
    leaf = thm.split(".")[-1]
    text = vpath.read_text(encoding="utf-8")
    if not re.search(rf"^[ \t]*(?:Lemma|Theorem|Corollary|Proposition)\s+{re.escape(leaf)}\b", text, flags=re.MULTILINE):
        errors.append(f"theorem '{thm}' not found at code position in {rel_v}")

# 4. Every backticked artifact path (*.v / *.ml / *.mli / *.c / *.sh) exists on disk
artifacts = sorted(set(re.findall(r"`([a-zA-Z0-9_./-]+\.(?:v|ml|mli|c|sh))`", bridge)))
for rel in artifacts:
    if not (root / rel).is_file():
        errors.append(f"BRIDGE-MAP.md missing artifact: {rel}")

if errors:
    for e in errors:
        print(f"FAIL: {e}", file=sys.stderr)
    sys.exit(1)

print(
    f"PASS: BRIDGE-MAP.md verified "
    f"({len(ids)} rows, {len(bridge_thms)}/21 Rocq theorems, {len(artifacts)} artifacts)"
)
PY
