#!/usr/bin/env bash
# Acceptance test for the oxo-flow-clindet port (zyllifeworld/clindet @ 360c81d6).
# Single-entry workflow (upstream Snakefile form): run_type selects
# wes / wgs / rna; paired vs unpaired WES derives from the sample sheet
# (wildcard.control), so each run type validates + dry-runs here.
# Usage: ./test/run.sh            (uses ./main.oxoflow)
#        OXO=/path/to/oxo-flow ./test/run.sh
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}
TMP_ROOT=$(mktemp -d "${TMPDIR:-/tmp}/clindet-test.XXXXXX")
trap 'rm -rf "$TMP_ROOT"' EXIT

python3 test/check_static.py

# Only run/dry-run take --arg overrides; validate/lint/debug are static
# structure checks (run_type-gated behavior is exercised by the dry-run loop).
"$OXO" validate main.oxoflow
"$OXO" lint main.oxoflow > "$TMP_ROOT/lint.txt" 2>&1
"$OXO" debug main.oxoflow 2>&1 | grep -E '\{config\.|\{pair_id\}' > /dev/null && {
  echo "unexpanded wildcards in debug output"
  exit 1
}

i=0
for ARGS in "" "--arg run_type=wgs" "--arg run_type=rna"; do
  i=$((i + 1))
  LABEL=${ARGS:-default-wes}
  echo "==> [$LABEL] dry-run"
  "$OXO" dry-run main.oxoflow $ARGS > "$TMP_ROOT/dryrun-$i.txt" 2>&1
  # v0.16.0 prints "DAG: (dry-run) N rules would execute";
  # post-v0.20.0 main prints "Plan: would run: N | skip: M | completed: K".
  grep -qE "would (execute|run:)" "$TMP_ROOT/dryrun-$i.txt"
done

echo "PASS"
