#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Audits OxCaml source files under lib/, bin/, and test/ for:
#   - SPDX-License-Identifier: MIT on line 1
#   - canonical section banners: (* - <name> section - *)
#   - at least 1 canonical section banner in every file > 40 lines
#   - module docstrings ((** ... *)) and val/type docstrings in every lib/*/*.mli
#   - zero Obj.magic, zero Array.make_matrix, zero heap ref cells in lib/*/*.ml
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT_DIR}"

python3 - <<'PY'
import glob, os, re, sys

BANNER_RE = re.compile(
    r"^\s*\(\* - [a-zA-Z0-9_ \t/&()+=.,-]+section - \*\)$"
)

def strip_comments_and_strings(src):
    """Replace OCaml nested (* ... *) comments and "..." literals with spaces, preserving newlines."""
    out = []
    i, n = 0, len(src)
    depth = 0
    in_str = False
    while i < n:
        c = src[i]
        if in_str:
            if c == "\\" and i + 1 < n:
                out.append("  ")
                if src[i + 1] == "\n":
                    out[-1] = " \n"
                i += 2
            elif c == '"':
                in_str = False
                out.append(" ")
                i += 1
            else:
                out.append("\n" if c == "\n" else " ")
                i += 1
        elif depth > 0:
            if c == "(" and i + 1 < n and src[i + 1] == "*":
                depth += 1
                out.append("  ")
                i += 2
            elif c == "*" and i + 1 < n and src[i + 1] == ")":
                depth -= 1
                out.append("  ")
                i += 2
            else:
                out.append("\n" if c == "\n" else " ")
                i += 1
        else:
            if c == "(" and i + 1 < n and src[i + 1] == "*":
                depth = 1
                out.append("  ")
                i += 2
            elif c == '"':
                in_str = True
                out.append(" ")
                i += 1
            else:
                out.append(c)
                i += 1
    return "".join(out)

paths = []
for top in ("lib", "bin", "test"):
    if os.path.isdir(top):
        for p in glob.glob(os.path.join(top, "**", "*.ml"), recursive=True):
            paths.append(p)
        for p in glob.glob(os.path.join(top, "**", "*.mli"), recursive=True):
            paths.append(p)
paths.sort()

files = 0
banners = 0
issues = 0

def err(msg):
    global issues
    issues += 1
    print(f"ERROR: {msg}", file=sys.stderr)

for f in paths:
    files += 1
    with open(f, "r", encoding="utf-8") as fh:
        raw = fh.read()
    lines = raw.splitlines()
    if not lines or "SPDX-License-Identifier: MIT" not in lines[0]:
        err(f"{f}:1: missing SPDX-License-Identifier: MIT header")

    file_banners = 0
    for idx, line in enumerate(lines, 1):
        if "(* - " in line:
            banners += 1
            file_banners += 1
            if not BANNER_RE.match(line):
                err(f"{f}:{idx}: non-canonical banner: {line}")

    if len(lines) > 40 and file_banners == 0:
        err(f"{f}:1: file > 40 lines missing canonical (* - <name> section - *) banner")

    if f.startswith("lib/") and f.endswith(".mli"):
        if "(**" not in raw:
            err(f"{f}:1: missing module docstring ((** ... *))")
        for idx, line in enumerate(lines):
            if line.startswith("val ") or line.startswith("type "):
                prev = "\n".join(lines[max(0, idx - 4) : idx])
                if "*)" not in prev:
                    err(f"{f}:{idx + 1}: undocumented top-level item: {line.strip()[:60]}")

    for idx, line in enumerate(lines, 1):
        if "Obj.magic" in line:
            err(f"{f}:{idx}: forbidden Obj.magic")

    if f.startswith("lib/") and f.endswith(".ml"):
        code_lines = strip_comments_and_strings(raw).splitlines()
        for idx, cline in enumerate(code_lines, 1):
            if "Array.make_matrix" in cline:
                err(f"{f}:{idx}: forbidden Array.make_matrix")
            if re.search(r"\bref\s+[^=;,\)]", cline) or ":=" in cline:
                err(f"{f}:{idx}: forbidden heap ref / := in lib/")

if issues != 0:
    print(f"FAIL: {files} OxCaml files, {banners} banners, {issues} issue(s)", file=sys.stderr)
    sys.exit(1)

print(f"AUDITED {files} OxCaml files, {banners} banners, 0 issues")
PY
