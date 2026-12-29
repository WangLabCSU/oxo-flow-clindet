#!/usr/bin/env bash
# Acceptance test for the oxo-flow-clindet port (zyllifeworld/clindet @ 360c81d6).
# Single-entry workflow (upstream Snakefile form): run_type selects
# wes / wgs / rna; paired vs unpaired WES derives from the sample sheet
# (wildcard.control), so each run type validates + dry-runs here.
# Usage: ./test/run.sh            (uses ./main.oxoflow)
#        OXO=/path/to/oxo-flow ./test/run.sh
#
# Requires an oxo-flow binary (>= 0.38.0) on PATH, or OXO=/path/to/oxo-flow.
# CI installs oxo-flow v0.38.0; the static/executed suite below still runs
# offline, but validate/lint/dry-run and test/test_audit_g1.py plan checks
# need the engine.
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}
PY=${PYTHON:-python3}
if ! command -v "$OXO" >/dev/null 2>&1 && [ ! -x "$OXO" ]; then
  echo "ERROR: oxo-flow not found. Install it or set OXO=/path/to/oxo-flow (see README Test)." >&2
  exit 2
fi
export OXO
TMP_ROOT=$(mktemp -d "${TMPDIR:-/tmp}/clindet-test.XXXXXX")
trap 'rm -rf "$TMP_ROOT"' EXIT
# Fresh execution trace for the offline suites; check_exec_trace.py fails if
# any manifest-executed rule has no actual rule-shell execution record.
export CLINDET_EXEC_LOG="$TMP_ROOT/exec-trace.log"
: > "$CLINDET_EXEC_LOG"

"$PY" test/check_static.py
"$PY" test/env_pin_check.py
"$PY" test/test_env_pin.py
# Executed offline regression suites (stubbed external tool boundaries):
# merge/sample rename, CNV R fail-closed branches, CNV/FREEC shells, shared
# reference/target-BED staging, RNA STAR/TRUST4, optional WGS/SV/CaVEMan,
# optional RNA/vcf2maf, opt-in BQSR/Sequenza, ngs-bits QC, Mutect2 PoN
# contract, static guard mutations, the former plan+static rules, the 47
# historical WES rules, and the manifest/execution-trace contract.
"$PY" test/test_merge_and_rename.py
"$PY" test/test_static_guards.py
"$PY" test/test_shared_rules.py
"$PY" test/test_rna_rules.py
"$PY" test/test_cnv_shell.py
"$PY" test/test_cnv_r.py
"$PY" test/test_optional_wgs.py
"$PY" test/test_lumpy.py
"$PY" test/test_optional_rna.py
"$PY" test/test_optional_shells.py
"$PY" test/test_pon_contract.py
"$PY" test/test_ngs_bit.py
"$PY" test/test_split_maf.py
"$PY" test/test_merge_maf.py
"$PY" test/test_audit_g1.py
"$PY" test/test_plan_static_rules.py
"$PY" test/test_historical_wes_rules.py
"$PY" test/check_exec_trace.py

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
  # Current engines print "Plan: would run: N | skip: M | completed: K"
  # (older 0.16 printed "DAG: (dry-run) N rules would execute").
  grep -qE "would (execute|run:)" "$TMP_ROOT/dryrun-$i.txt"
done

echo "PASS"
