# Verification notes

Historical verification records and scope notes for oxo-flow-clindet.
See the README for user instructions and current verified scope.

## Prior default-WES fixture run

An earlier default WES pass on the mini fixture reported 67 paired +
tumor-only rules succeeded (exit 0, 2026-12-15, engine 0.35.1) with
`--arg skip_caveman=true` and `vep_cache_ready=false`, covering the default
WES callers, normalization, VCF merge and MultiQC. It did not cover the
CaVEMan branch, the VEP/MAF/case-report tail, opt-in BQSR/CNV, or the
WGS/RNA trees.

## Later port changes

Subsequent changes added shared reference staging rules (`reference_index`,
`reference_bwa_index`, `target_bed_index`, `known_sites_index`),
`STAR_index`/`TRUST4_setup`, per-pair read columns, optional RNA stage
gates, WGS whole-genome intervals, single-instance pair aggregations, and
exact full-closure conda environment pins. After those changes, a fresh
full end-to-end run requires rebuilding the changed env hashes; the current
CI validates the workflows and executes the offline static/rule-shell
suites described in the README Test section.

## Unpaired CNV pair-level gate (issue #8)

Tumor-only WES pairs now have a pair-level `wildcard.control == ''`
Control-FREEC branch (`unpair_freec_config` / `freec_call_unpaired` /
`plot_freec_unpaired` / `all_cnv_unpaired`) using the tumor-only recal BAM,
no `[control]` section, and `forceGCcontentNormalization=1` (upstream WES
setting). WGS unpaired is intentionally not wired because the port has no
WGS unpaired BAM producers; WGS tumor-only pairs schedule no unpaired CNV
rules. Executed offline tests cover config generation, success numerics,
fail-closed errors, fallback and rerun cleanup; static mutation tests verify
the pair-level gate and config contract.

## ngs-bits QC branch

`ngs_bit_sample_gender` and `ngs_bit_mapping_tumor`/`_normal` were added with
executed offline rule-shell tests (stubbed SampleGender/MappingQC boundaries,
numeric output assertions, rerun/stale, failure and malformed-output branches)
and a real temporary ngs-bits 2025_12 conda environment probe confirming both
CLIs run and emit the expected formats. Full end-to-end paired WES/WGS runs
with the real tools are not part of the offline CI gate.

## split_maf_snp_indel branch

The conda-portable `split_maf_snp_indel` rule and verbatim upstream
`scripts/split_maf.R` were exercised with real local Rscript tests (numeric
SNP/indel filtering, comment preservation, DNP exclusion, header-only
zero-category success, rerun/stale cleanup and missing-column/missing-input
failure injection). `moalmanac_annotation` remains excluded (container path +
excluded CNV purity inputs).

## Earlier branch notes

The opt-in BQSR/CNV, WGS and RNA trees were exercised on earlier
development hosts at different times; only the offline executed suites and
dry-runs listed in the README are part of the current CI gate. Where a
branch has not been re-run end-to-end with the latest pins, it is labelled
accordingly in the README verified-scope table.

## Mini-fixture degeneracy

CNV tools fail closed on real errors and only take the documented fallback
when `cnv_fixture_fallback = true` and the error matches a known fixture
signature, writing an explicit `*.fixture_fallback` provenance note (and
ExomeDepth `*.zero_calls` for legitimate zero-call results). Real-data
runs take the verbatim upstream path.

## Issue #9 gated-branch audit (2026-12-28)

The gated-branch audit is recorded in
[gated_branch_audit.md](gated_branch_audit.md): it lists every gated rule
as executed offline (130 gated + 2 ungated rules total, including the
hardened delly/svaba/sansa/SVAnnotate SV branches and the #8 tumor-only
Control-FREEC, #16 LUMPY/SVTyper, ngs-bits QC, split-MAF and Mutect2 PoN
contract branches), historical end-to-end + dry-run plan (47), plan + static
only (21), or aggregator sentinel (7), and
records the excluded CNV/SV/resource container families with upstream rule
names and blockers. The dry-run gate matrix was produced with oxo-flow
0.38.1 on the combined stack. Plan evidence is not a substitute for executed
tests; the static-only and historical lists are explicit gaps, not claimed
execution.
