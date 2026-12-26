#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Fail-closed axiom checker for rocq/theories/*.v.
#   default:  no code-position Admitted/admit./Abort./Axiom/Parameter/Conjecture
#   --strict: additionally requires >= 1 code-position "Qed." per file
# "Code position" = keyword at line start (after optional whitespace).
# Scaffold spec files keep all planned statements inside (* ... *)
# comments, so comment lines must never start with these keywords.
set -euo pipefail
cd "$(dirname "$0")/.."

strict=0
if [[ "${1:-}" == "--strict" ]]; then
  strict=1
fi

issues=0
shopt -s nullglob
files=(rocq/theories/*.v)
if [[ ${#files[@]} -eq 0 ]]; then
  echo "check_rocq_axioms: no theories found (nothing to check)"
  exit 0
fi

kw='^[[:space:]]*(Admitted|admit|Abort|Axiom|Parameter|Conjecture)\b'

for f in "${files[@]}"; do
  if grep -nE "$kw" "$f" >/dev/null 2>&1; then
    echo "$f: unproved statement at code position:"
    grep -nE "$kw" "$f"
    issues=$((issues + 1))
  fi
  if [[ "$strict" -eq 1 ]]; then
    if ! grep -qE '^[[:space:]]*Qed\.' "$f"; then
      echo "$f: --strict requires a code-position Qed. (proofs pending)"
      issues=$((issues + 1))
    fi
  fi
done

if [[ "$issues" -gt 0 ]]; then
  echo "check_rocq_axioms: $issues issue(s)"
  exit 1
fi
echo "check_rocq_axioms: OK (${#files[@]} files, strict=$strict)"
