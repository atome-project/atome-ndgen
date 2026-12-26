#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Runs `Print Assumptions` on every headline Layer 1 theorem compiled by Dune
# under rocq/_build/default/theories/ and fails closed if any assumption
# appears outside standard Rocq/Flocq/Interval classical-reals axioms or if
# the exact audited theorem count drifts from EXPECTED_THEOREMS.
# Never writes temporary files into rocq/ or rocq/theories/.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
BUILD_THEORIES="${ROOT_DIR}/rocq/_build/default/theories"
ROCQ_SWITCH="${ROCQ_SWITCH:-atome-rocq}"
EXPECTED_THEOREMS="${EXPECTED_THEOREMS:-21}"

if [[ ! -d "${BUILD_THEORIES}" ]]; then
  echo "error: Dune build output not found at '${BUILD_THEORIES}' — run 'make rocq' first." >&2
  exit 1
fi

ROCQ_ASSUMPTIONS_TIMEOUT="${ROCQ_ASSUMPTIONS_TIMEOUT:-300}"

run_rocq_compile() {
  local vfile="$1"
  local outfile="$2"
  python3 - "${BUILD_THEORIES}" "${ROCQ_SWITCH}" "${vfile}" "${outfile}" "${ROCQ_ASSUMPTIONS_TIMEOUT}" <<'PY'
import shutil, subprocess, sys

build_theories, rocq_switch, vfile, outfile, timeout_s = sys.argv[1:6]
timeout = int(timeout_s)

if shutil.which("rocq"):
    cmd = ["rocq", "compile", "-Q", build_theories, "AtomeNdgen", vfile]
elif shutil.which("coqc"):
    cmd = ["coqc", "-Q", build_theories, "AtomeNdgen", vfile]
elif shutil.which("opam"):
    switches = subprocess.run(
        ["opam", "switch", "list", "--color=never", "--short"],
        capture_output=True, text=True, check=False,
    ).stdout.splitlines()
    if rocq_switch not in switches:
        print(f"error: opam switch '{rocq_switch}' not found.", file=sys.stderr)
        sys.exit(1)
    cmd = [
        "opam", "exec", f"--switch={rocq_switch}", "--", "sh", "-c",
        "if command -v rocq >/dev/null 2>&1; then rocq compile -Q \"$1\" AtomeNdgen \"$2\"; else coqc -Q \"$1\" AtomeNdgen \"$2\"; fi",
        "_", build_theories, vfile,
    ]
else:
    print(f"error: neither 'rocq'/'coqc' nor opam switch '{rocq_switch}' found.", file=sys.stderr)
    sys.exit(1)

try:
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=timeout)
except subprocess.TimeoutExpired as exc:
    partial = exc.stdout or ""
    if isinstance(partial, bytes):
        partial = partial.decode("utf-8", errors="replace")
    with open(outfile, "w", encoding="utf-8") as f:
        f.write(partial)
    print(f"error: Rocq assumptions probe timed out after {timeout}s (override with ROCQ_ASSUMPTIONS_TIMEOUT).", file=sys.stderr)
    sys.exit(124)

with open(outfile, "w", encoding="utf-8") as f:
    f.write(proc.stdout)
if proc.returncode != 0:
    sys.stderr.write(proc.stdout)
    sys.exit(proc.returncode)
PY
}

TMP_DIR="$(mktemp -d)"
trap 'rm -rf "${TMP_DIR}"' EXIT

PROBE_FILE="${TMP_DIR}/_assumption_probe.v"
cat > "${PROBE_FILE}" <<'EOF'
From AtomeNdgen Require Import
  L1_ND_Interp
  L1_ND_Resonance
  L1_ND_Doppler
  L1_ND_ProbTable
  L1_ND_GroupCollapse
  L1_ND_Covariance
  L1_ND_SchemaCe.

Print Assumptions interp_linlin_bounds.
Print Assumptions interp_linlin_error_flt.
Print Assumptions adaptive_thinning_error_bound.

Print Assumptions slbw_mlbw_nonneg.
Print Assumptions reich_moore_unitarity.
Print Assumptions resonance_channel_closure.

Print Assumptions sigma1_positivity.
Print Assumptions sigma1_inv_v_conservation.
Print Assumptions sigma1_semigroup_composition.

Print Assumptions prob_table_normalized.
Print Assumptions prob_table_monotone_bands.
Print Assumptions bondarenko_moment_bounds.

Print Assumptions group_collapse_rate_conserved.
Print Assumptions scatter_p0_sum_closure.
Print Assumptions bondarenko_pav_monotone.

Print Assumptions cov_symmetry_preserved.
Print Assumptions psd_clip_frobenius_optimal.
Print Assumptions cholesky_reconstruction_bound.

Print Assumptions zai_encode_decode_bijective.
Print Assumptions union_grid_monotone_superset.
Print Assumptions ce_reaction_sum_sound.
EOF

OUT_FILE="${TMP_DIR}/assumptions.out"
run_rocq_compile "${PROBE_FILE}" "${OUT_FILE}"

python3 - "${OUT_FILE}" "${EXPECTED_THEOREMS}" <<'PY'
import pathlib
import re
import sys

text = pathlib.Path(sys.argv[1]).read_text(encoding="utf-8")
expected_count = int(sys.argv[2])

ALLOWED_STDLIB_PREFIXES = (
    "ClassicalDedekindReals.",
    "Classical_Prop.",
    "Classical_Pred_Type.",
    "FunctionalExtensionality.",
    "IndefiniteDescription.",
    "ProofIrrelevance.",
    "Choice.",
    "Epsilon.",
    "RelationalChoice.",
    "Logic.",
    "Stdlib.Reals.",
    "Coq.Reals.",
    "Stdlib.Logic.",
    "Coq.Logic.",
)

ALLOWED_PRIM_PREFIXES = (
    "PrimFloat.",
    "FloatAxioms.",
    "PrimInt63.",
    "Uint63Axioms.",
    "Sint63Axioms.",
    "PrimArray.",
)

ALLOWED_EXACT = {
    "classic",
    "functional_extensionality_dep",
    "constructive_indefinite_description",
    "sig_forall_dec",
    "sig_not_dec",
    "dependent_unique_choice",
    "proof_irrelevance",
}

def classify(name: str) -> str:
    if name.startswith("AtomeNdgen."):
        return "FORBIDDEN"
    if name in ALLOWED_EXACT or name.startswith(ALLOWED_STDLIB_PREFIXES):
        return "OK-STDLIB"
    if name.startswith(ALLOWED_PRIM_PREFIXES):
        return "OK-PRIM"
    if any(tok in name for tok in (
        "ClassicalDedekindReals",
        "functional_extensionality",
        "constructive_indefinite_description",
        "sig_forall_dec",
        "sig_not_dec",
        "proof_irrelevance",
    )):
        return "OK-STDLIB"
    return "FORBIDDEN"

lines = text.splitlines()
stdlib_axioms = set()
prim_prefix_counts = {}
disallowed = []
closed_count = 0
stdlib_only_count = 0
prim_count = 0
in_axioms = False
cur_uses_prim = False

def finish_block():
    global stdlib_only_count, prim_count, in_axioms, cur_uses_prim
    if in_axioms:
        if cur_uses_prim:
            prim_count += 1
        else:
            stdlib_only_count += 1
    in_axioms = False
    cur_uses_prim = False

for line in lines:
    stripped = line.strip()
    if stripped == "Closed under the global context":
        finish_block()
        closed_count += 1
        continue
    if stripped == "Axioms:":
        finish_block()
        in_axioms = True
        cur_uses_prim = False
        continue
    if in_axioms:
        if not stripped:
            finish_block()
            continue
        m = re.match(r"^([A-Za-z0-9_'.]+)\s*:", stripped)
        if m:
            ax = m.group(1)
            cat = classify(ax)
            if cat == "OK-STDLIB":
                stdlib_axioms.add(ax)
            elif cat == "OK-PRIM":
                cur_uses_prim = True
                prefix = ax.split(".", 1)[0] + ".*"
                prim_prefix_counts.setdefault(prefix, set()).add(ax)
            else:
                disallowed.append(ax)

finish_block()
total_checked = closed_count + stdlib_only_count + prim_count
print(
    f"checked {total_checked} headline theorems "
    f"({closed_count} closed, {stdlib_only_count} stdlib-classical, {prim_count} stdlib-classical+kernel-prim)"
)
if stdlib_axioms:
    print("stdlib classical-reals axioms:")
    for ax in sorted(stdlib_axioms):
        print(f"  [OK-STDLIB] {ax}")
if prim_prefix_counts:
    print("kernel machine primitives:")
    for prefix in sorted(prim_prefix_counts):
        print(f"  [OK-PRIM]   {prefix} ({len(prim_prefix_counts[prefix])} symbols)")
if disallowed:
    print("disallowed axioms:")
    for ax in sorted(set(disallowed)):
        print(f"  [FORBIDDEN] {ax}")

if disallowed:
    print(f"FAIL: {len(disallowed)} disallowed axiom(s)", file=sys.stderr)
    sys.exit(1)
if total_checked != expected_count:
    print(
        f"FAIL: expected exactly {expected_count} audited headline theorems, found {total_checked}",
        file=sys.stderr,
    )
    sys.exit(1)

print("PASS: zero custom or unapproved axioms, exact theorem count verified.")
PY
