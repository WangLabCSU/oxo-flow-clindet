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
ExomeDepth `*.zero_calls` for legitimate zero-call results). Control-FREEC
also treats an exit-0 ratio with data rows but no plottable baseline window
(`MedianRatio`/`CopyNumber` = -1, 0-byte CNVs — the live 11.6b mini-fixture
shape) as a degenerate signature: fail-closed by default, explicit fallback
only with the flag. Real-data runs take the verbatim upstream path.

## Symlink and staging rules fail closed

Rules that publish symlinks (`reference_index`, `known_sites_index`,
`recal_link_normal`/`tumor`/`tumor_unpaired`, and RNA `link_bam`) validate
non-empty inputs before calling `realpath`. GNU `realpath` resolves a missing
final component and `ln` would otherwise exit 0 with a dangling symlink; the
guards clear stale outputs, quote `realpath` arguments, and fail closed with
a `missing or empty input` error. After staging, each rule also verifies the
published links/files are non-empty (following symlinks), removing them and
exiting nonzero if a source vanished during the race window. Executed tests
cover missing and empty values for both inputs of all six rules, and static
mutation guards enforce the contract.

## Live branch verification (2026-12-30)

Isolated mini-fixture runs on the bench host with oxo-flow 0.38.1 and
`--rerun --profile bench-slurm -j 4` verified the hardened branches:
paired/tumor-only WES with `skip_caveman=true` + VEP/vcf2maf + full MAF/report
tail (94/94 rules); paired/tumor-only WES CNV with `cnv_enabled=true` +
`cnv_fixture_fallback=true` (87/87); WGS CNV with `run_type=wgs` (76/76); and
RNA with VEP (`run_type=rna`, `vep_cache_ready=true`, 69/69). Header-only
`#version 2.4` caller MAFs produced valid header-only merged/split MAFs.
Control-FREEC 11.6b's tumor-only call exited 0 with the degenerate ratio
signature (handled by the new explicit fallback classifier); the paired calls
hit a Control-FREEC segmentation fault and took the pre-existing log-signature
fallback, both under `cnv_fixture_fallback=true`. A real `makeGraph2.0.R` plot
was verified directly on a synthetic baseline ratio in the 11.6b environment.
Fallback provenance notes were asserted (including the actual trigger:
`error=degenerate-mini-fixture` for the exit-0 ratio signature versus
`error=known-error-signature` for the log-signature path), and stale
outputs/plots were cleared across reruns.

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
