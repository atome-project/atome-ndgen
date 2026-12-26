#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Audits OxCaml source files under lib/, bin/, and test/ for:
#   - SPDX-License-Identifier: MIT on line 1
#   - canonical section banners: (* - <name> section - *)
#   - module docstrings ((**) in every lib/*/*.mli
#   - zero Obj.magic occurrences
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT_DIR}"

files=0
banners=0
issues=0

while IFS= read -r -d '' f; do
  files=$((files + 1))

  first_line="$(head -n 1 "${f}")"
  if [[ "${first_line}" != *"SPDX-License-Identifier: MIT"* ]]; then
    echo "ERROR: ${f}:1: missing SPDX-License-Identifier: MIT header" >&2
    issues=$((issues + 1))
  fi

  while IFS=: read -r lineno content; do
    [[ -z "${lineno}" ]] && continue
    banners=$((banners + 1))
    if [[ ! "${content}" =~ ^[[:space:]]*\(\*[[:space:]]-[[:space:]][a-zA-Z0-9_[:space:]/\&\(\)+=.,-]+section[[:space:]]-[[:space:]]\*\)$ ]]; then
      echo "ERROR: ${f}:${lineno}: non-canonical banner: ${content}" >&2
      issues=$((issues + 1))
    fi
  done < <(grep -n '(\* - ' "${f}" || true)

  if [[ "${f}" == lib/*.mli ]] && ! grep -q '(\*\*' "${f}"; then
    echo "ERROR: ${f}:1: missing module docstring ((** ... *))" >&2
    issues=$((issues + 1))
  fi

  if grep -q 'Obj\.magic' "${f}"; then
    while IFS=: read -r lineno _; do
      echo "ERROR: ${f}:${lineno}: forbidden Obj.magic" >&2
      issues=$((issues + 1))
    done < <(grep -n 'Obj\.magic' "${f}")
  fi
done < <(find lib bin test -type f \( -name '*.ml' -o -name '*.mli' \) -print0 | sort -z)

if [[ "${issues}" -ne 0 ]]; then
  echo "FAIL: ${files} OxCaml files, ${banners} banners, ${issues} issue(s)" >&2
  exit 1
fi

echo "AUDITED ${files} OxCaml files, ${banners} banners, 0 issues"
