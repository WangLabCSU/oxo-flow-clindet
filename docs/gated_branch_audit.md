# Gated branch audit (issue #9)

Audit date: 2026-12-28. Tree: combined stack (207 rules). Engine used for
dry-run plans: oxo-flow 0.38.1 (temporary staging copy; validate, lint,
then `dry-run main.oxoflow` with each `--arg` row below).

## Scope and method

Issue #9 asks for an honest audit of CNV/SV gated branches in the
conda port: either the branch is executed by offline tests, or it is
explicitly excluded/documented. This tree has **207 rules**; **205**
declare a `when` gate (the two ungated rules are the shared
`reference_index` and `target_bed_index` staging rules). The audit
uses three evidence levels:

1. **Executed offline** — the rendered rule shell (or, for the CNV R
   wrappers, the real R script it drives) is run in `test/*.py` with
   deterministic minimal fixtures/stubs (success,
   numeric/content assertions, rerun/stale-output checks and failure
   injection).
2. **Historical end-to-end + plan** — the rule belongs to the earlier
   default-WES mini-fixture run or was only exercised by a dry-run plan
   (no current offline shell assertion).
3. **Plan + static only** — statically checked and present in a
   dry-run plan with its gate enabled, but no executed shell test in
   this tree; listed explicitly so this is not mistaken for execution.

Counts: **132 executed rules** (130 gated + 2 ungated), **47**
historical end-to-end + plan, **21** plan + static, **7** aggregator
sentinels. The 21 plan+static rules are named below; the excluded
#9 families have no ported rule at all (and no container directive in
the tree).

## Excluded CNV/SV/resource families (issue #9 exclusion list)

These families are **not ported** — there is no executable branch to
run in the conda port. Each upstream rule requires a custom
container and/or a multi-GB reference/PoN tree that is not staged in
this repository; they are recorded in `metadata.json` `excluded`,
`docs/not_ported.md`, `docs/fidelity.md` and, where individual rule
names are listed, `docs/excluded_rules.md`.

| Family | Upstream files / representative rules | Blocker (upstream) | Port status |
|---|---|---|---|
| purple / amber / cobalt (HMF) | `WES/rules/rtm/paired/CNV/purple.smk`, `WES/rules/rtm/unpaired/CNV/purple.smk`, `WGS/rules/rtm/paired/CNV/purple.smk`: `paired_amber`, `paired_cobalt`, `paired_purple`, `unpaired_amber`, `unpaired_cobalt`, `unpaired_purple` | `hmftools.sif` + multi-GB `hmf_pipeline_resources` tree built via `pull_zenodo` (no portable conda image) | not ported |
| FACETS / facets-suite + snp-pileup PoN | `WGS/rules/rtm/paired/CNV/facets.smk`, `facets_suite.smk`, WES `cnv_facets.smk`: `CNA_snp_pileup_nor`, `CNA_snp_pileup_tum`, `pon_facetsCH`, `facets_pileup`, `facets_calling`, `facets_gene_cna`, `facets_annotate_maf` | `facets-suite-dev.img`; compiling `cnv_facets` C++; snp-pileup PoN chain | not ported |
| gridss / BRASS / linx / igcaller / jasmine | `WGS/rules/SV.smk`, `SV/BRASS.smk`, `SV/gridss.smk`, `SV/linx.smk`, `SV/igcaller.smk`, `SV/jasmine_merge.smk`: `SV_gridss`, `SV_gridss_filter`, `gridss_rename_tumor`, `SV_brass`, `SV_brass_bamstat`, `brass_cnv`, `brass_pre_merge`, `brass_ascat`, `paired_linx`, `report_linx`, `SV_igcaller`, `jasmine_merge`, `gridss_pre_merge`, `manta_pre_merge`, `delly_pre_merge`, `svaba_pre_merge`, `SV_sansa_merge` | custom `gridss2` / `brass634` / `jasminesv` sifs and `igcaller-1.2.1.simg` + Sanger VAGrENT/BRASS and HMF resource trees; hardcoded upstream local paths | not ported; delly/svaba/lumpy+svtyper/Manta SV are ported |
| sage / deepvariant / pindel / octopus / UnifiedGeniTyper | WES/WGS `SNV/sage.smk`, `DeepVariant.smk`, WES `SNV/octopus.smk`, `unpaired/SNV/pindel.smk`, `cgp/cgppindel.smk`, `UnifiedGeniTyper.smk`: `paired_sage`, `pave_anno_sage`, `sage_filter_pass`, `paired_pave_filter_pass`, `paired_sage_germline`, `sage_germline_filter_pass`, `deepvariant_somatic_call`, `deepvariant_filter_germline`, `deepvariant_filter_somatic`, `deepvariant_call`, `unpaird_deepvariant_call`, `deepvariant_norm`, `octopus_call_paired`, `octopus_paired_somatic`, `octopus_paired_germline`, `octopus_call_tumor_only`, `unpaired_PI_call`, `PI_ggz_unpaired`, `build_unpaired_fake_bam`, `cgppindel_filter_somatic_unpaired`, `cgppindel_filter_somatic`, `call_variants_UnifiedGenoTyper`, `unpaired_call_variants_UnifiedGenoTyper` | custom `deepvariant_somatic`/`cgppindel`/`sage`/`octopus` containers and reference/resource trees | not ported |
| WGS Battenberg / ecDNA / VirusScan | `WGS/rules/rtm/paired/CNV/Battenberg.smk`, `CNV/ecDNA.smk`, `VirusScan.smk`, WES `cgp/cgpBattenberg.smk`: `CNA_Battenberg`, `CNA_Battenberg_v2`, `CNA_Battenberg_combine`, `CNA_Battenberg_ABSOLUTE_GISTIC`, `battenberg_call`, `ampliconsuite`, `virusbreakend` | `cgpbattenberg371.sif` + 1000G impute references; custom ecDNA/ampliconsuite and gridss/VirusScan containers + virusbreakend DB | not ported |
| conpair contamination check | `workflow/WGS/rules/qc.smk`: `conpair_pileup`, `conpair_concordance`, `conpair_contamination`, `conpair` | `conpair_latest.sif` container | not ported |

Related already-excluded CNV families (`SM_check`, `CNA_ABSOLUTE_GISTIC`, `ASCATsc`, `CNA_Battenberg`, unpaired CNV beyond the ported freec branch) are documented in `metadata.json`/`docs/fidelity.md` and `docs/excluded_rules.md`; none has a ported rule in this tree.

## Dry-run gate matrix (engine 0.38.1)

The mini fixture has paired WES (`mini`) and tumor-only WES (`mini2`).
The matrix below shows the plan after each gate override; the default
row is the shipped config and every optional gate is off/empty there.

| `--arg` configuration | would run | skip | Observation |
|---|---:|---:|---|
| default (`run_type=wes`) | 78 | 86 | paired WES plus 3 paired ngs-bits QC rules; VEP/MAF tail, CNV, absolute-RNA stages off |
| `skip_caveman=true` | 73 | 86 | removes 5 CaVEMan rules from default WES |
| `vep_cache_ready=true` | 100 | 86 | enables MAF/report tail, VEP-gated flagging and `split_maf_snp_indel` |
| `vep_cache_ready=true skip_caveman=true` | 94 | 86 | VEP tail without CaVEMan |
| `cnv_enabled=true` | 92 | 86 | enables paired CNV subset plus tumor-only Control-FREEC (mini2) and `all_cnv_unpaired` |
| `recal_bqsr=true` | 82 | 85 | BQSR replaces recal_link |
| `run_type=wgs` | 71 | 85 | WGS caller/SV trees including paired LUMPY+SVTyper and ngs-bits QC; no WES-only exome rules |
| `run_type=wgs cnv_enabled=true` | 81 | 85 | paired WGS CNV subset; tumor-only WGS Control-FREEC is not wired (no WGS unpaired BAM producers) |
| `run_type=wgs sansa_db=... sansa_g=... svanno_gtf=...` | 74 | 85 | adds 2 sansa + SVAnnotate branches (3 rules; dry-run rc 0 with existing placeholder db/g/GTF files) |
| `run_type=rna` | 55 | 37 | default RNA stages; index/resource-gated stages off |
| `run_type=rna` + RSEM/kallisto/salmon/ensembl/TRUST4 keys | 72 | 20 | enables optional RNA branches (RSEM, arriba_draw, kallisto, salmon, trust4, etc.) |
| `run_report=false` | 74 | 88 | disables report/prep rules |

The plan rows are evidence of gate wiring only; they are not a claim of
tool execution. Offline executed tests and explicit static-only lists
follow.

## Executed offline gated branches (130)

These are the executed rules that also carry a `when` gate (the two
ungated executed scaffolding rules are `reference_index` and
`target_bed_index`). Each is exercised by the listed suite with
deterministic stubs/fixtures; the new SV chain tests additionally
cover failure injection, rerun/stale cleanup, preflight refusal,
header/output validation and exact tool arguments.

**test_optional_rna** (35): `M2_filter_unpaired_rna`, `SplitNCigarReads`, `arriba_fusion`, `call_variants_HaplotypeCaller_rna`, `isofox_call`, `lofreq_call_up`, `lofreq_norm_filter`, `mutect2_call`, `norm_filter_HaplotypeCaller`, `norm_filter_freebayes`, `unpaired_freebayes_rna`, `unpaired_vardict_single_mode_rna`, `varscan2_call_unpaired_indel_rna`, `varscan2_call_unpaired_snp_rna`, `varscan2_mpileup_unpaired_rna`, `vcf2maf_HaplotypeCaller`, `vcf2maf_Mutect2`, `vcf2maf_germ_caveman`, `vcf2maf_germ_strelkamanta`, `vcf2maf_muse`, `vcf2maf_rna_HaplotypeCaller`, `vcf2maf_rna_Mutect2`, `vcf2maf_rna_freebayes`, `vcf2maf_rna_lofreq`, `vcf2maf_rna_vardict`, `vcf2maf_rna_varscan2`, `vcf2maf_unpaired_HaplotypeCaller`, `vcf2maf_unpaired_Mutect2`, `vcf2maf_unpaired_freebayes`, `vcf2maf_unpaired_lofreq`, `vcf2maf_unpaired_strelka`, `vcf2maf_unpaired_vardict`, `vcf2maf_unpaired_varscan2`, `vcf2maf_vardict`, `vcf2maf_varscan2`

**test_optional_wgs** (30): `CM_call`, `CM_cnv`, `CM_flag`, `CM_germ_flag`, `M2_SNC_wgs`, `M2_ST_wgs`, `M2_filter_wgs`, `SV_delly`, `SV_delly_filter_somatic`, `SV_delly_germ`, `SV_delly_sample_tsv`, `SV_delly_to_vcf`, `SV_sansa_anno_svaba`, `SV_sansa_annodelly`, `SV_svaba`, `SV_svanno_svaba`, `call_config_strelka_wgs`, `call_strelka_manta_wgs`, `call_strelka_somatic_manta_wgs`, `call_variants_HaplotypeCaller_wgs`, `delly2bnd`, `delly_filter`, `mutect2_wgs`, `picard_collect_wgs_normal`, `picard_collect_wgs_tumor`, `picard_flength_wgs_normal`, `picard_flength_wgs_tumor`, `vardict_paired_mode_wgs`, `vardict_wgs_bed_wgs`, `varscan2_mpileup_wgs`

**test_shared_rules** (19): `call_config_strelka`, `call_strelka_manta_germline`, `call_strelka_somatic_manta`, `known_sites_index`, `map_reads_normal`, `map_reads_tumor`, `map_reads_tumor_unpaired`, `muse_call`, `muse_call_wgs`, `recalibrate_base_qualities_normal`, `recalibrate_base_qualities_tumor`, `recalibrate_base_qualities_tumor_unpaired`, `reference_bwa_index`, `unpaired_call_config_strelka`, `unpaired_call_config_strelka_rna`, `unpaired_call_strelka_manta`, `unpaired_call_strelka_manta_rna`, `vcf_norm_muse`, `vcf_norm_vardict`

**test_optional_shells** (13): `apply_base_quality_recalibration_normal`, `apply_base_quality_recalibration_tumor`, `apply_base_quality_recalibration_tumor_unpaired`, `freec_config`, `merge_paired_germ_maf`, `merge_paired_germ_maf_no_caveman`, `merge_paired_maf`, `merge_rna_maf`, `merge_unpaired_maf`, `run_cancer_report`, `sequenza_bam2seqz`, `sequenza_seqz_binning`, `unpair_freec_config`

**test_rna_rules** (7): `STAR_1_pass`, `STAR_arriba_map`, `STAR_index`, `STAR_isofox_map`, `STAR_mut_map`, `TRUST4_TBCR`, `TRUST4_setup`

**test_merge_and_rename** (4): `merge_strelka_manta`, `merge_strelka_manta_wgs`, `merge_strelka_somatic_manta`, `merge_strelka_somatic_manta_wgs`

**test_cnv_r** (4): `ASCAT_EXTRACT_PURITYPLOIDY`, `CNA_ASCAT`, `CNA_exomedepth`, `sequenza_call`

**test_cnv_shell** (4): `freec_call_paired`, `freec_call_unpaired`, `plot_freec`, `plot_freec_unpaired`

**test_audit_g1 / shared aggregations** (4): `combined_multiqc`, `combined_multiqc_prep_multiqc_data`, `fastp_trim`, `fastp_tumor_sample`

**test_lumpy** (4): `extract_lumpy_evidence_normal`, `extract_lumpy_evidence_tumor`, `lumpy_call_paired`, `lumpy_svtyper_paired`

**test_ngs_bit** (3): `ngs_bit_mapping_normal`, `ngs_bit_mapping_tumor`, `ngs_bit_sample_gender`

**test_split_maf** (1): `split_maf_snp_indel`

**test_pon_contract** (2): `mutect2`, `unpaired_mutect2_call`

Executed ungated scaffolding rules (2): `reference_index`, `target_bed_index`.

Key executed evidence for the #9 SV/CNV area:

- `test/test_optional_wgs.py` runs the complete delly chain
  (`SV_delly`, `SV_delly_sample_tsv`, `SV_delly_filter_somatic`,
  `SV_delly_to_vcf`, `delly_filter`, `delly2bnd`), `SV_delly_germ`,
  `SV_svaba`, the two default-off sansa branches and the default-off
  `SV_svanno_svaba` with real argument assertions, numeric/output
  assertions, rerun/stale cleanup, failure injection and malformed
  sample/headerless/empty-output fail-closed branches (21 tests).
- `test/test_cnv_r.py` executes the real R wrappers (`ascat.R`,
  `ascat_pp.R`, `sequenza_call.R`, `exomedepth.R`) through `scripts/smk.R`
  with package-level stubs and asserts fail-closed/fallback provenance,
  rerun cleanup and numeric table values; `test/test_cnv_shell.py`
  executes the paired and tumor-only `freec_call_*`/`plot_freec*` branches
  with fail-closed/rerun checks; `test/test_optional_shells.py` executes
  `freec_config`, `unpair_freec_config`, `sequenza_bam2seqz`,
  `sequenza_seqz_binning`.
- `test/test_lumpy.py` (8 tests) executes the paired WGS LUMPY+SVTyper
  chain with synthetic BAM/evidence/VCF numeric assertions, stale/rerun
  and failure/headerless checks; `test/test_ngs_bit.py` (5 tests) executes
  paired SampleGender/MappingQC with numeric assertions and malformed/
  missing-input failures; `test/test_split_maf.py` (3 real-Rscript tests)
  executes the split-MAF branches with numeric/comment/rerun/failure checks.

## Historical end-to-end + current dry-run plan (47)

These rules were part of the earlier default-WES mini-fixture run
recorded in `docs/verification.md` (67 rules, engine 0.35.1) and/or
appear in the dry-run plans above, but this tree has no dedicated
offline shell test for them. They remain a disclosed verification gap
rather than being counted as executed here.

`M2_SNC`, `M2_ST`, `M2_contam`, `M2_filter`, `M2_filter_unpaired`, `bam_flagstat_normal`, `bam_flagstat_tumor`, `bed_to_interval_list`, `call_variants_HaplotypeCaller`, `fastp_normal_sample`, `fastp_tumor_sample_unpaired`, `lofreq_somatic_unpaired`, `make_region_bed_list`, `mark_duplicates_normal`, `mark_duplicates_tumor`, `mark_duplicates_tumor_unpaired`, `merge_paired_vcf`, `merge_unpaired_vcf`, `muse_sump`, `picard_collect_wes_normal`, `picard_collect_wes_tumor`, `prep_multiqc_data`, `prep_multiqc_data_tumor_only`, `recal_link_normal`, `recal_link_tumor`, `recal_link_tumor_unpaired`, `unpair_lofreq_filter`, `unpaired_call_variants_HaplotypeCaller`, `unpaired_filter_vardict`, `unpaired_freebayes`, `unpaired_strelka_filter`, `unpaired_vardict_single_mode`, `vardict_filter_somatic`, `vardict_paired_mode`, `varscan2_call`, `varscan2_call_unpaired_indel`, `varscan2_call_unpaired_snp`, `varscan2_merge_somatic`, `varscan2_merge_unpaired`, `varscan2_mpileup`, `varscan2_mpileup_unpaired`, `varscan2_processSomatic`, `varscan2_som_filter`, `vcf_norm_HaplotypeCaller`, `vcf_norm_Mutect2`, `vcf_norm_germline_strelkamanta`, `vcf_norm_varscan2`

## Plan + static only (21)

These optional/gated rules are present, validated and shown in the
dry-run matrix when their gate is enabled, but are **statically
inspected only** (no executed offline shell test in this tree). They
are mostly thin WES/RNA/wrapper rules outside the #9 CNV/SV families;
the table records their gate so the follow-up is actionable.

| Rule | Gate | Evidence / reason |
|---|---|---|
| `M2_contam_wgs` | `config.run_type == 'wgs' && wildcard.control != ''` | static + dry-run plan only |
| `RSEM_sort_genome` | `config.run_type == 'rna' && config.rsem_index != ''` | static + dry-run plan only |
| `arriba_draw` | `config.run_type == 'rna' && config.rsem_index != ''` | static + dry-run plan only |
| `cal_exp_RSEM` | `config.run_type == 'rna' && config.rsem_index != ''` | static + dry-run plan only |
| `flag_mutation_pairead_maf` | `((config.run_type == 'wes' && wildcard.control != '') || (config.run_type == 'wgs' && wildcard.control != '')) && (config.vep_cache_ready)` | static + dry-run plan only |
| `kallisto` | `config.run_type == 'rna' && config.kallisto_index != ''` | static + dry-run plan only |
| `link_bam` | `config.run_type == 'rna'` | static + dry-run plan only |
| `muse_sump_wgs` | `config.run_type == 'wgs' && wildcard.control != ''` | static + dry-run plan only |
| `prep_multiqc_data_wgs` | `(config.run_type == 'wgs' && wildcard.control != '') && (config.run_report)` | static + dry-run plan only |
| `salmon` | `config.run_type == 'rna' && config.salmon_index != ''` | static + dry-run plan only |
| `unpaired_filter_vardict_rna` | `config.run_type == 'rna'` | static + dry-run plan only |
| `unpaired_strelka_filter_rna` | `config.run_type == 'rna'` | static + dry-run plan only |
| `vardict_filter_somatic_wgs` | `config.run_type == 'wgs' && wildcard.control != ''` | static + dry-run plan only |
| `varscan2_call_wgs` | `config.run_type == 'wgs' && wildcard.control != ''` | static + dry-run plan only |
| `varscan2_filter_indel` | `config.run_type == 'rna'` | static + dry-run plan only |
| `varscan2_filter_snp` | `config.run_type == 'rna'` | static + dry-run plan only |
| `varscan2_merge_somatic_wgs` | `config.run_type == 'wgs' && wildcard.control != ''` | static + dry-run plan only |
| `varscan2_merge_unpaired_rna` | `config.run_type == 'rna'` | static + dry-run plan only |
| `varscan2_processSomatic_wgs` | `config.run_type == 'wgs' && wildcard.control != ''` | static + dry-run plan only |
| `varscan2_som_filter_wgs` | `config.run_type == 'wgs' && wildcard.control != ''` | static + dry-run plan only |
| `vcf_norm_germline_caveman` | `((config.run_type == 'wes' && wildcard.control != '') || (config.run_type == 'wgs' && wildcard.control != '')) && !config.skip_caveman` | static + dry-run plan only |

## Aggregator sentinels (7)

`all`, `all_vcf`, `all_cnv`, `all_cnv_unpaired`, `all_sv`, `all_unpaired`,
`all_unpaired_maf` are terminal aggregator sentinel rules (plan-only
markers; they do not compute data). They are rendered/planned in dry-runs
and covered by the static aggregation guards, but are not tool-execution
branches.

## Conclusion for issue #9

- The #9 excluded families (purple/amber/cobalt/FACETS, gridss/BRASS/
  linx/igcaller/jasmine, sage/deepvariant/pindel/octopus/UGT + WGS
  Battenberg/ecDNA/VirusScan, conpair) are not ported and have no
  executable branch; their upstream container/resource blockers are
  recorded in metadata/docs and checked by static guards.
- All ported #9 SV/CNV rules have executed offline coverage; the
  previously untested default-off SV branches were hardened and now
  execute under success, rerun/stale, failure and malformed-output
  tests.
- Remaining gaps are explicit: 47 historical/plan WES rules and 21
  non-CNV/SV plan+static wrappers are listed above, and the 7
  aggregator sentinels are plan-only. No live container/sif branch is
  claimed as verified. The combined stack also executes the #8 unpaired
  Control-FREEC branch, #16 LUMPY/SVTyper, ngs-bits QC and split-MAF
  branches offline as listed above.
