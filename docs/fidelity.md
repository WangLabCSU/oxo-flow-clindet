# Fidelity: upstream-to-port rule mapping

Per-rule mapping from upstream zyllifeworld/clindet @ 360c81d6 to the
oxo-flow port, including tools, versions, fixes and the broad exclusion
families. See also [not_ported.md](not_ported.md) and
[excluded_rules.md](excluded_rules.md).

| Upstream process/rule | oxo-flow rule | Tool (version) | Notes |
|---|---|---|---|
| fastp (T/N) | `fastp_tumor_sample` / `fastp_normal_sample` | fastp | identical flags (`-w 8 -Q -c -L`); inputs are per-pair `{tumor_r1}`/`{tumor_r2}` and `{normal_r1}`/`{normal_r2}` from `samplesheet.csv` |
| bam flagstat (T/N) | `bam_flagstat_tumor` / `bam_flagstat_normal` | samtools | identical command |
| map_reads (T/N) | `map_reads_tumor` / `map_reads_normal` | bwa 0.7.19, samtools | `bwa mem -M -R` + `fixmate` + `sort`; consumes `reference_index` + `reference_bwa_index` staged under output_dir |
| mark_duplicates (T/N) | `mark_duplicates_tumor` / `mark_duplicates_normal` | gatk4 4.6.2.0 (envs/gatk4.yaml) | `MarkDuplicates --CREATE_INDEX true`, `VALIDATION_STRINGENCY SILENT` |
| recal_link (T/N) | `recal_link_tumor` / `recal_link_normal` | ln -s | `when = "!config.recal_bqsr"` (upstream mini-test default `recal_BQSR: False`) |
| recalibrate_base_qualities (T/N) | `recalibrate_base_qualities_tumor` / `recalibrate_base_qualities_normal` | gatk4 4.6.2.0 (envs/gatk4.yaml) | `BaseRecalibrator --use-original-qualities`, known-sites = upstream varanno KNOWN_SITES1/2; `when = "config.recal_bqsr"` |
| apply_base_quality_recalibration (T/N) | `apply_base_quality_recalibration_tumor` / `apply_base_quality_recalibration_normal` | gatk4 4.6.2.0 (envs/gatk4.yaml) | `ApplyBQSR -use-original-qualities` + `samtools index`; `when = "config.recal_bqsr"` |
| bed_to_interval_list | `bed_to_interval_list` | gatk4 (envs/gatk4.yaml) | `BedToIntervalList --SORT true` |
| picard_collect_wes (T/N) | `picard_collect_wes_tumor` / `picard_collect_wes_normal` | gatk4 (envs/gatk4.yaml) | `CollectHsMetrics` |
| call_variants_HaplotypeCaller | `call_variants_HaplotypeCaller` | gatk4 (envs/gatk4.yaml) | identical `-A` annotation flags |
| vardict_paired_mode | `vardict_paired_mode` | vardict-java 1.8.3 (envs/vardict.yaml) | `vardict-java` + `testsomatic.R` + `var2vcf_paired.pl` |
| vardict_filter_somatic | `vardict_filter_somatic` | bcftools 1.25 | StrongSomatic/LikelySomatic + `SSF <= 0.05` |
| varscan2 mpileup/call/processSomatic/filter | `varscan2_mpileup` … `merge_somatic` | varscan 2.4.6, samtools, bcftools | `--strand-filter 1`, `--output-vcf 1`, concat chain |
| muse_call / muse_sump | `muse_call` / `muse_sump` | muse 2.1.2 (envs/muse.yaml) | `sump -E -n {threads} -D {dbsnp_gz}` |
| mutect2 chain | `M2_ST`/`M2_SNC`/`M2_contam`/`mutect2`/`M2_filter` | gatk4 (envs/gatk4.yaml) | user-supplied tabix-indexed PoN via `wes_pon`/`wgs_pon` overriding `pon`; resolved PoN passed as `-pon` (omitted when empty), `--germline-resource` always passed; fail-fast on missing/empty/unindexed PoN and fail-closed on tool/headerless output; upstream PoN build chain excluded (D-class, needs excluded FACETS family) |
| unpaired WES callers | `unpaired_mutect2_call` / `M2_filter_unpaired` / `unpaired_call_variants_HaplotypeCaller` / `mark_duplicates_tumor_unpaired` / `unpaired_vardict_single_mode` / `lofreq_somatic_unpaired` / `unpaired_freebayes` | gatk4 4.6.2.0, vardict-java 1.8.3, lofreq 2.1.5, freebayes 1.3.9 (envs/*.yaml) | tumor-only WES branch; caller flags identical to the paired rules |
| call_config_strelka | `call_config_strelka` | manta | `configManta.py --exome --callRegions`; reads `target_bed_index` staged gz/tbi read-only (no per-pair BED rewrite) |
| call_strelka_manta_germline | `call_strelka_manta_germline` | strelka2, manta | `configureStrelkaGermlineWorkflow` + `runWorkflow.py`; read-only staged target BED |
| merge_strelka_manta | `merge_strelka_manta` | bcftools + rename helper | upstream `{params.indel}` bug fixed (single concat+sort); header-only sample rename via `scripts/rename_vcf_samples.py` (no body sed); accepts real Strelka2 germline headers (`{pair_id}_NC` WES, `{pair_id}_T`/`{pair_id}_NC` WGS) and optionally maps `TUMOR`/`NORMAL`, failing closed on unexpected sample headers |
| strelka somatic (via manta) | `call_strelka_somatic_manta` + `merge_strelka_somatic_manta` | strelka2, manta, bcftools | same pipeline on somatic config; read-only target BED + header-only strict `NORMAL`/`TUMOR` rename |
| CM_cnv | `CM_cnv` | touch | empty tumour/normal CNV beds (upstream default); `when` gated on `!config.skip_caveman` |
| CM_call / CM_flag | `CM_call` / `CM_flag` | caveman 1.15.3 (envs/caveman.yaml + envs/caveman.post-deploy.sh) | `-td 2 -nd 2 -seqType WGS -no-flagging`, flag with `-umv .`; `-ignore-file` fed a one-region bed on a contig absent from the reference (upstream passes `""`, which caveman 1.15.3 rejects — same "no ignore regions" semantics); flagger gets real `-c`/`-v` configs from `test/fixtures/flag` (GRCh38 params verbatim, bed-based flags dropped — no chr21 flag data) plus empty `-b`/`-ab` dirs and `-t genomic` (upstream's `""`/`""`/`"genome"` are rejected by cgpFlagCaVEMan 1.15.3); `when` gated on `!config.skip_caveman` |
| CM_germ_flag | `CM_germ_flag` | bcftools | `-e 'DP<=30' -s LowDP --mode x`; `when` gated on `!config.skip_caveman` |
| vcf_norm (per caller) | `vcf_norm_{Mutect2,vardict,varscan2,muse,HaplotypeCaller,germline_strelkamanta,germline_caveman}` | bcftools 1.25 | per-caller FILTER rules incl. vardict contig header from the staged `.fai` (no lazy `samtools faidx`); WES `vcf_norm_muse` additionally restricts records to the target BED with `bcftools view -T` because MuSE 2.1.2 has no region CLI flag (caveman rule gated on `!config.skip_caveman`) |
| loop_vcf2maf_paired | `vcf2maf_{Mutect2,vardict,varscan2,muse,HaplotypeCaller}` | vcf2maf 1.6.22, ensembl-vep 114.2 | verbatim tumor/normal IDs per `get_vcf_name`; gated on `vep_cache_ready` |
| loop_vcf2maf_germ_paired | `vcf2maf_germ_strelkamanta` / `vcf2maf_germ_caveman` | vcf2maf 1.6.22 | TUMOUR/NORMAL for CaVEMan; gated on `vep_cache_ready` (`vcf2maf_germ_caveman` additionally on `!config.skip_caveman`) |
| unpaired WES vcf2maf tail (freebayes) | `vcf2maf_unpaired_freebayes` | vcf2maf 1.6.22, bcftools | FreeBayes VCF sorted with `bcftools sort` before vcf2maf (upstream `360c81d6`; `bcftools` added to the VEP env) |
| merge_loop (somatic) | `merge_paired_maf` | merge_maf.R (port-hardened) | driven via scripts/smk.R shim; skips the leading vcf2maf `#version` comment line, drops unused tidyverse, and publishes a validated header-only union MAF for zero-variant inputs. The shared script matches the upstream **WES** filter (`workflow/WES/scripts/merge_maf.R:44`, pinned `360c81d6`): `fil1` excludes `Targeted_Region` and `Intron`, so pure `Intron` rows (`Variant_Classification == "Intron"`, e.g. `intron_variant`-only annotations) are dropped. Upstream WGS (`workflow/WGS/scripts/merge_maf.R:51`) and RNA (`workflow/RNA/scripts/merge_maf.R:44`) exclude only `Targeted_Region`, so the port's shared script drops pure `Intron` rows that upstream WGS/RNA would keep; WES is the default catalog path. Only those two classes are excluded by `fil1` — other non-exonic classes such as `3'UTR`, `5'UTR`, `IGR`, `RNA`, `3'Flank` still pass — while rows whose `all_effects` contain any of `missense_variant`, `stop`, `splice`, `inframe`, `frameshift`, or `synonymous` are re-admitted via the `fil1`/`fil2` union. See `scripts/merge_maf.R` and the `test/test_merge_maf.py` guard asserting the `Intron` row is dropped |
| merge_paired_vcf | `merge_paired_vcf` | merge_caller_vcfs.py (fixed) + pysam | splits multiallelic records into one biallelic record per ALT with projected AD/GT/INFO (preserves every allele), preserves caller-only INFO/FORMAT definitions and values from every input header (e.g. VarDict `STATUS`/`SSF`, VarScan2/MuSE `SOMATIC`, Mutect2 `TLOD`), resolves explicit `{pair_id}_T`/`{pair_id}_NC` sample columns and TUMOR/NORMAL aliases without positional guessing, populates `CALLER_FILTERS`/`CALLER_QUALS`/`CONSENSUS_PASS`/`TUMOR_SAMPLE`/`NORMAL_SAMPLE` + consensus FILTER, atomic output |
| merge_loop_germline | `merge_paired_germ_maf` | merge_maf.R (port-hardened) | `skip_caveman = true` uses companion `merge_paired_germ_maf_no_caveman` (same output; Strelka2+Manta MAF only); same comment-skip/zero-row hardening and the same upstream-WES-baseline pure-`Intron` exclusion as the somatic merge |
| make_region_bed_list + flag_mutation_pairead_maf | `make_region_bed_list` + `flag_mutation_pairead_maf` | flag_mutation_maf.R (verbatim) | `make_region_bed_list` is single-instance over the pair domain (fixed `results/bed_list.tsv`, no per-pair fan-out/race); an empty/header-only bed list writes explicit `bed_annotation_count=0` and `bed_annotation_labels=NONE` |
| split_maf_snp_indel | `split_maf_snp_indel` | R (readr/dplyr; envs/clindet.yaml) | upstream common case_report.smk + verbatim `scripts/split_maf.R` via scripts/smk.R; paired WES/WGS + vep_cache_ready gate; splits merged paired MAF into SNP and INS/DEL MAFs preserving `#` comments, ignores other Variant_Type classes; clears stale outputs and fails closed on missing Variant_Type/empty output |
| ngs_bit_sample_gender | `ngs_bit_sample_gender` | ngs-bits 2025_12 (envs/ngs_bit.yaml) | upstream common qc.smk; `SampleGender -in <paired NC recal BAM> -method xy` (upstream declares Tum too but only reads NC; port consumes the used BAM); scratch output + `#file`/data-row validation, fail-closed |
| ngs_bit_mapping | `ngs_bit_mapping_tumor` / `ngs_bit_mapping_normal` | ngs-bits 2025_12 (envs/ngs_bit.yaml) | upstream common qc.smk; `MappingQC -in <paired T/NC recal BAM> -roi <target BED> -txt -ref <staged FASTA> -out`; consumes staged reference `.fai` and BAM `.bai`, isolated TMPDIR scratch, `mapped read percentage:` validation, fail-closed; paired WES/WGS `when` gate |
| run_cancer_report | `run_cancer_report` | R >=4.4 (knitr, gpgr via post-deploy) | passes MAF/panel/Rmd plus the ported ngs-bits assay QC inputs (gender + tumor/normal mapqc); excluded CNV/conpair params stay unset (NULL) as in the upstream default path |
| combined_multiqc | `prep_multiqc_data` + `prep_multiqc_data_wgs` + `prep_multiqc_data_tumor_only` + `combined_multiqc_prep_multiqc_data` + `combined_multiqc` | multiqc | combined gather/report are single-instance over `config.pairs_list` (no per-pair output race) and include tumor-only WES filelists, so a tumor-only-only cohort gets a combined MultiQC report; conpair/purple inputs out of scope |
| freec_config / freec_call_paired / plot_freec | `freec_config` / `freec_call_paired` / `plot_freec` | Control-FREEC 11.6b, sambamba 1.0.1 | paired CNV branch (`wildcard.control != ''`); `config_freec.py` + `config_exome.ini`; requires a plottable ratio baseline (0.8 < MedianRatio < 1.2, CopyNumber > 0), accepts legitimate 0-byte CNVs on zero calls, fails closed on degenerate ratio output unless `cnv_fixture_fallback=true` writes explicit provenance; 11.6b ships `makeGraph2.0.R` for the real plot path; stale outputs/notes/log2 plots + partial PNG cleared on failure/rerun |
| unpair_freec_config / freec_call_unpaired / plot_freec_unpaired | `unpair_freec_config` / `freec_call_unpaired` / `plot_freec_unpaired` + `all_cnv_unpaired` target | Control-FREEC 11.6b, sambamba 1.0.1 | tumor-only WES pair-level gate (`wildcard.control == ''` + `cnv_enabled` + `run_type == 'wes'`); consumes `results/recal/unpaired/{pair_id}-T.bam`; `config_freec.py` removes `[control]`; WES `forceGCcontentNormalization=1`; WGS unpaired not wired (no WGS unpaired BAM producers); same fail-closed/fallback/rerun semantics as paired |
| sequenza bam2seqz/binning/call | `sequenza_bam2seqz` / `sequenza_seqz_binning` / `sequenza_call` | sequenza-utils 3.0.0, r-sequenza 3.0.0 | upstream's referenced `scripts/sequenza.R` does not exist in the tree — port ships the standard extract→fit→results chain (`scripts/sequenza_call.R`), fail-closed with explicit fixture fallback + provenance note + atomic outputs |
| CNA_exomedepth | `CNA_exomedepth` | ExomeDepth 1.1.18 | fail-closed call/annotation/counts; explicit fixture fallback, annotation-fallback and `zero_calls` sidecars; atomic RDS/TSV; upstream counts over hardcoded exons.hg19 (dead `target.file` read) — port keeps that and adds `use_target_bed` for the mini fixture |
| CNA_ASCAT / ASCAT_EXTRACT_PURITYPLOIDY | `CNA_ASCAT` / `ASCAT_EXTRACT_PURITYPLOIDY` | ASCAT 3.2.0, alleleCounter | fail-closed `ASCAT.R` with validated explicit `ascat_gender`/`ascat_chroms`/GC/rt config; `ascat_pp.R` rejects NULL rdata without fixture provenance and copies the sidecar; atomic outputs |
| WGS mapping/recal/QC | shared `00_common` rules | bwa/gatk4/picard | upstream WGS map_reads/markdup/BQSR/recal_link are identical to WES |
| WGS callers (no exome restrictions) | `rules/91_wgs_callers.oxoflow` | gatk4/muse/vardict/varscan/strelka2/manta (conda envs) | no exome `--intervals`/`--callRegions`/`--exome`; Manta emits somaticSV; germline Strelka takes BOTH bams (WES: normal only) and merges real `{pair_id}_T`/`{pair_id}_NC` headers (`_wgs`); WGS regions BED is built once from the staged reference `.fai` (`vardict_wgs_bed_wgs`) and shared by WGS VarDict and `M2_ST_wgs`/`M2_SNC_wgs` GetPileupSummaries (`-L {input.regions}`, never the exome `target_bed`; GATK requires intervals, so the whole-genome BED supplies them without exome restriction); WGS MuSE intentionally no target filter |
| RNA STAR | `STAR_index` + `STAR_1_pass` / `STAR_arriba_map` / `STAR_mut_map` / `STAR_isofox_map` | STAR 2.7.11b | one-time `STAR_index` under output_dir; per-pair reads `{rna_r1}`/`{rna_r2}` from `samplesheet.csv`; per-pair rules consume index read-only; `SJ.filt` keeps all contigs (no chr1/2/X/Y regex); `STAR_isofox_map` is gated on a non-empty `hmftools_ensembl_data_dir` |
| WGS picard_collect_wgs / picard_flength_wgs | `picard_collect_wgs_{tumor,normal}` / `picard_flength_wgs_{tumor,normal}` | picard | CollectWgsMetrics + CollectInsertSizeMetrics (telomerecat is "departed" upstream — not ported) |
| SV_delly chain | `SV_delly` → `SV_delly_sample_tsv` → `SV_delly_filter_somatic` → `SV_delly_to_vcf` → `delly_filter` → `delly2bnd` | delly 1.7.2 (envs/delly.yaml), bcftools | `delly2bnd.py` verbatim (upstream env lacks cyvcf2 — added to envs/clindet.yaml, upstream bug); sample-map/filter/VCF rules hardened with strict mode, temp/atomic publish, stale cleanup, input preflight and header/output validation; executed offline in `test_optional_wgs.py` |
| SV_svaba | `SV_svaba` | svaba 1.2.0 (envs/svaba.yaml) | verbatim run |
| LUMPY + SVTyper | `extract_lumpy_evidence_tumor` / `extract_lumpy_evidence_normal` / `lumpy_call_paired` / `lumpy_svtyper_paired` | lumpy-sv 0.3.1, svtyper 0.7.1, samtools 1.18 (envs/lumpy.yaml) | upstream `lumpy.smk` is not included by `SV.smk` (off-default/dead upstream); port runs it on WGS paired pairs and wires the SVTyper VCF into `all_sv`; upstream split per `{sample}-{group}` evidence is split into tumor/normal rules due to the port's pair wildcard; `lumpy_call_paired` uses lumpyexpress `-B/-S/-D` with isolated `-T` scratch; `lumpy_svtyper_paired` fixes upstream's nonexistent `results/alignment/paired/...dedup.bam` inputs to the port's recal BAMs/indexes; both call tools validate the VCF header before publish and clear stale outputs |
| sansa-annotation (svaba + delly) | `SV_sansa_anno_svaba` / `SV_sansa_annodelly` | site-provided sansa binary (`sansa_call`) | gated on `sansa_db`/`sansa_g` being set (upstream gates on the sansa software config being present — absent upstream by default, so off by default here too; zero instances without the keys); strict/temp/atomic publish, stale cleanup, input preflight and output validation; exercised with deterministic stubs in `test_optional_wgs.py` |
| svanno (gatk SVAnnotate) | `SV_svanno_svaba` | gatk4 4.6.2.0 (envs/gatk4.yaml) | gated on `svanno_gtf` (protein-coding GTF); zero instances without the key; scratch output, stale cleanup, GTF/VCF header validation; exercised with deterministic stubs in `test_optional_wgs.py` |
| Manta SV | `call_config_strelka` (WGS) | manta | `somaticSV.vcf.gz` from the WGS Manta run (upstream SV list entry 'Manta') |

## Broad exclusion families (summary)

See [gated_branch_audit.md](gated_branch_audit.md) for the issue #9
per-rule execution/static audit and the dry-run gate matrix.

**Not ported** (upstream branches with reasons):
- CNV purple/amber/cobalt: HMF tools run in the upstream's custom
  hmftools.sif with the multi-GB hmf_pipeline_resources tree (built
  locally upstream, `pull_zenodo` run type) — not a portable image;
  dryclean has no rule file upstream (list-only).
- CNV FACETS/facets-suite: custom facets-suite-dev.img + snp-pileup PoN
  chain, requires compiling cnv_facets C++.
- CNV CNA_ABSOLUTE_GISTIC / ASCAT_GISTIC: ABSOLUTE + GISTIC2 are Broad
  tools without conda packages; SM_check / CNA_Battenberg are marked
  "for future development" upstream (Battenberg needs cgpbattenberg371.sif
  + 1000G impute reference data).
- SV gridss/BRASS/linx/igcaller/jasmine: custom containers (gridss2/
  brass634/jasminesv sifs, igcaller-1.2.1.simg) + Sanger VAGrENT/BRASS and
  HMF resource trees.
  (LUMPY+SVTyper is ported via `envs/lumpy.yaml`; see the mapping table.)
- WGS unpaired callers (sage/deepvariant/pindel/octopus/UnifiedGeniTyper)
  and WGS Battenberg/ecDNA/VirusScan: custom containers + resource trees
  as above.
- conpair contamination check: custom conpair_latest.sif container.
- Mutect2 PoN build chain (`Mutect2_pon.smk`, `pon_facetsCH` in
  `facets.smk`): D-class excluded because it needs the excluded FACETS
  family (snp-pileup/FACETS container inputs and a facility GenomicsDB
  workspace). The port accepts a user-supplied tabix-indexed PoN via
  `config.pon`/`config.wes_pon`/`config.wgs_pon` (`-pon`, with fail-fast
  validation); see README `Mutect2 panel of normals (PoN)`.
- unpaired CNV purple (upstream `rtm/unpaired/CNV/purple.smk`): the
  HMF containers + multi-GB resources make it non-portable; unpaired
  Control-FREEC IS ported for tumor-only WES pairs (`wildcard.control == ''`
  + `run_type == 'wes'` gate, `unpair_freec_config`/`freec_call_unpaired`/
  `plot_freec_unpaired`), with `all_cnv_unpaired` aggregating its plot.
  WGS unpaired is not wired because the port has no WGS unpaired BAM
  producers.
- conda-portable middle-tier callers that remain excluded:
  - BIC-seq2: upstream WES `bicseq2.smk` rules are empty stubs and
    `bicseq2_norm.sh` hardcodes b37 chr1-23/local paths and writes stats beside
    the input BAM; WGS `bicseq.smk` is broken and not included.
  - esvee: only `esvee_prep` is active, not included by `SV.smk`; hardcoded
    `~/softwares/hmftools/esvee_v1.0-rc.5.jar`/sambamba and HMF resource tree;
    the depth/assembly/caller rules are commented out (no complete caller).
  - lancet2: not included by WES `SNV.smk`; custom registry image
    `lancet:v2.8.6-main-6b2317c8`; writes beside the shared target BED.
  - moalmanac: hardcoded `/moalmanac/moalmanac.py` + ini files in the
    `vanallenlab/moalmanac:latest` container, hardcoded SKCM tumor type, and
    excluded FACETS/ASCAT CNV inputs (`split_maf_snp_indel` is pure R and
    ported separately; see the mapping table).
  - orange + bamMetrics: upstream `report/orange.smk` is not included by the
    WGS Snakefile; HMF `bamtools` flags are non-standard, `orange` has syntax
    typos and consumes excluded linx/purple/sage + HMF `hmf_pipeline_resources`
    trees and a `hmftools-pave` container.
