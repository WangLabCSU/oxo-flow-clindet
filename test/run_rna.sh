#!/usr/bin/env bash
# Acceptance test for the oxo-flow-clindet RNA sub-workflow port
# (zyllifeworld/clindet workflow/RNA). Usage: ./test/run_rna.sh
#        OXO=/path/to/oxo-flow ./test/run_rna.sh
#
# Requires an oxo-flow binary (>= 0.38.0) on PATH, or OXO=/path/to/oxo-flow.
# Executed RNA shell/behavior tests live in test/test_rna_rules.py,
# test/test_optional_rna.py and test/test_audit_g1.py (run by test/run.sh).
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}
if ! command -v "$OXO" >/dev/null 2>&1 && [ ! -x "$OXO" ]; then
  echo "ERROR: oxo-flow not found. Install it or set OXO=/path/to/oxo-flow (see README Test)." >&2
  exit 2
fi
export OXO
TMP_ROOT=$(mktemp -d "${TMPDIR:-/tmp}/clindet-rna-test.XXXXXX")
trap 'rm -rf "$TMP_ROOT"' EXIT

# validate/lint/debug are static structure checks and do not accept --arg
# or -t (run_type-gated behavior is exercised by the default dry-run below;
# run.sh covers the same wildcard-placeholder check for the default WES).
echo "==> validate"
"$OXO" validate main.oxoflow

echo "==> lint (warnings are acceptable, errors are not)"
"$OXO" lint main.oxoflow >/dev/null

echo "==> default RNA dry-run (no -t targets): optional empty-index stages skipped"
"$OXO" dry-run main.oxoflow --arg run_type=rna > "$TMP_ROOT/dryrun-rna-default.txt" 2>&1
grep -qE "would (execute|run:)" "$TMP_ROOT/dryrun-rna-default.txt"
for r in fastp_trim_mini STAR_1_pass_mini STAR_arriba_map_mini STAR_mut_map_mini \
         arriba_fusion_mini link_bam_mini SplitNCigarReads_mini mutect2_call_mini; do
  grep -qE "^  [0-9]+\. ${r}  \[run" "$TMP_ROOT/dryrun-rna-default.txt" \
    || { echo "default RNA dry-run: ${r} not scheduled"; exit 1; }
done
for r in cal_exp_RSEM_mini RSEM_sort_genome_mini arriba_draw_mini kallisto_mini \
         salmon_mini STAR_isofox_map_mini isofox_call_mini TRUST4_setup \
         TRUST4_TBCR_mini; do
  if grep -qE "^  [0-9]+\. ${r}  \[run" "$TMP_ROOT/dryrun-rna-default.txt"; then
    echo "default RNA dry-run: optional rule ${r} scheduled without its index/target"; exit 1
  fi
done
if grep -qE '^  [0-9]+\. cal_exp_RSEM.*\[run' "$TMP_ROOT/dryrun-rna-default.txt"; then
  echo "default RNA dry-run: RSEM scheduled with empty index"; exit 1
fi

echo "==> optional RNA stages enable when indexes/references are configured"
"$OXO" dry-run main.oxoflow --arg run_type=rna \
  --arg rsem_index=/ref/rsem_index \
  --arg kallisto_index=/ref/kallisto_index \
  --arg salmon_index=/ref/salmon_index \
  --arg hmftools_ensembl_data_dir=/ref/ensembl_data \
  --arg trust4_enabled=true > "$TMP_ROOT/dryrun-rna-extras.txt" 2>&1
grep -qE "would (execute|run:)" "$TMP_ROOT/dryrun-rna-extras.txt"
for r in cal_exp_RSEM_mini RSEM_sort_genome_mini arriba_draw_mini kallisto_mini \
         salmon_mini STAR_isofox_map_mini isofox_call_mini TRUST4_setup \
         TRUST4_TBCR_mini; do
  grep -qE "^  [0-9]+\. ${r}  \[run" "$TMP_ROOT/dryrun-rna-extras.txt" \
    || { echo "RNA extras dry-run: ${r} not scheduled after enabling"; exit 1; }
done

echo "PASS"
