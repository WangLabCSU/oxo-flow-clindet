# Not ported: upstream rule families

These upstream families are excluded from the oxo-flow-clindet port;
see [fidelity.md](fidelity.md) for what is ported and
[excluded_rules.md](excluded_rules.md) for individual rule names.

- **Mutect2 PoN build chain (M2_CSPN/pon_GB/pon_facetsCH/call_variants_pon)** (`workflow/WGS/rules/rtm/paired/SNV/Mutect2_pon.smk`/`workflow/WES/rules/rtm/paired/SNV/Mutect2_pon.smk`, `pon_facetsCH` in WES/WGS `CNV/facets.smk`): `M2_CSPN`, `M2_SNC`, `M2_ST`, `M2_contam`, `M2_filter`, `call_variants_pon`, `mutect2`, `pon_GB` — **D-class excluded: needs the excluded FACETS family** (snp-pileup/FACETS container inputs and a facility GenomicsDB workspace). The portable surface is a user-supplied tabix-indexed PoN VCF via `config.pon`/`config.wes_pon`/`config.wgs_pon`; see README `Mutect2 panel of normals (PoN)`
- **BIC-seq2** (`workflow/WES/rules/rtm/paired/CNV/bicseq2.smk`/`workflow/WGS/rules/rtm/paired/CNV/bicseq.smk`): `bicseq2_samtools_tumor`, `bicseq2_samtools_normal`, `bicseq2_norm`, `bicseq2_seg`, `bicseq` — upstream WES rules are empty stubs (blank `input`/`conda`/`output`/`params`, undefined `{params.ref_dif}`, `touch {ouput.log}` typo); WGS `bicseq.smk` is not included by `CNV.smk` and references undefined `$bam_processing_lib`/`$tumor_bam`/`$ref`/`$norm_map`; `workflow/WES/scripts/bicseq2/bicseq2_norm.sh` hardcodes b37 chr1-23 names and local site paths, writes `$bam.bam.stats` beside the input BAM, and leaves a non-coherent command. Bioconda provides `bicseq2-norm` 0.2.4 and `bicseq2-seg` 0.7.2 components, but there is no runnable upstream pipeline to port faithfully.
- **esvee** (`workflow/WGS/rules/rtm/paired/SV/esvee.smk`): `esvee_prep` — not included by `SV.smk`; only `esvee_prep` is active (depth/assembly/caller rules commented out), hardcodes `~/softwares/hmftools/esvee_v1.0-rc.5.jar` and `~/.conda/envs/snake/bin/sambamba`, requires the HMF esvee `known_fusion_bed` resource tree, and misnames output `SV_gridss_{sample}.vcf`. Bioconda `hmftools-esvee` 2.0.1 exists, but porting it would be a new implementation rather than this upstream rule.
- **sentieon (WGS)** (`workflow/WGS/rules/rtm/paired/SNV/sentieon.smk`,
  `workflow/WGS/rules/rtm/unpaired/SNV/sentieon.smk`): `call_variants_sentieon`,
  `filter_sentieon`, `sentieon_pon_call_normal`, `sentieon_build_pon`,
  `call_variants_sentieon_unpaired`, `filter_sentieon_tumor_only` (licensed
  commercial tool; the PON/unpaired rules are new in `360c81d6`)
- **alternative splicing** (`workflow/RNA/rules/splicing.smk`):
  `STAR_splice_map`, `splicing_salmon_quant`, `splicing_detect_strandness`,
  `splicing_read_length`, `splicing_rmats`, `splicing_majiq_ini`,
  `splicing_majiq_build`, `splicing_majiq_psi`, `splicing_voila_modulize`,
  `splicing_voila_tsv`, `splicing_suppa2_events`, `splicing_suppa2_tpm`,
  `splicing_suppa2`, `splicing_spladder` (MAJIQ license + custom
  containers/references; not in the mini fixture; RNA stays draft)
- **lancet2** (`workflow/WES/rules/rtm/paired/SNV/Lancet2.smk`): `lancet2_somatic_call` — not included by WES `SNV.smk`; uses the custom upstream registry image `lancet:v2.8.6-main-6b2317c8` from `singularity.yaml` and writes `{input.regions}.lancet2` beside the shared target BED (cross-pair race); no conda-portable upstream branch.
- **moalmanac** (`workflow/common/rules/case_report.smk`): `moalmanac_annotation` — `moalmanac_annotation` invokes hardcoded `/moalmanac/moalmanac.py` and `/moalmanac/{config,annotation-databases,preclinical-databases}.ini` inside the `vanallenlab/moalmanac:latest` container, hardcodes `tumor_type SKCM`, and requires the excluded FACETS `.cna.txt` + ASCAT purity/ploidy outputs. The pure-R `split_maf_snp_indel` half is ported separately.
- **orange / bamMetrics (WGS report)** (`workflow/WGS/rules/report/orange.smk`): `bamMetrics_tumor`, `orange` — not included by the WGS Snakefile; `bamMetrics_tumor` invokes HMF `bamtools` with non-standard `-output_id`/`-sample`/`-bam_file` flags (not bioconda bamtools); `orange` has a trailing-dot output syntax error, `{outpur.output_dir}`/`{input.putple}` typos, consumes excluded linx/purple/sage outputs and HMF `hmf_pipeline_resources` orange doid/cohort/driver-gene/ensembl/signatures trees, plus a `hmftools-pave` container.
- **summary_softwares** (`workflow/common/rules/summary_softwares.smk`): `clindet_hmftool_version`, `clindet_main_version`, `clindet_rsem_version`, `clindet_vep_version`
- **setup reference-data family** (`workflow/setup/*`): `build_b37_ref`, `build_bwa_index`, `build_hg38_ref`, `build_kallisto_salmon_index`, `build_rsem_reference`, `build_star_index`, `bwa_index`, `create_conda_env`, `download_ascat`, `download_ascat_refdata`, `download_b37_gatk`, `download_b37_hmftools`, `download_b37_reference`, `download_cdna`, `download_cdna_fasta`, `download_ensembl_gff3`, `download_gatk_resources`, `download_gatk_software`, `download_grch37_gff3`, `download_grch37_gtf`, `download_gtf`, `download_hg38_genome`, `download_hmftools`, `download_mutation_anno_bed_b37`, `download_mutation_anno_bed_hg38`, `download_rna_edit_vcf`, `download_sanger`, `download_sanger_refdata`, `download_vep_cache`, `download_vep_cache_hg38`, `download_zenodo_containers`, `install_clindet_extras`, `kallisto_salmon_index`, `mass_config`, `prerequisites`, `rsem_star_index`, `star_index`

## CNV/SV/resource container families (issue #9)

- **CNV purple/amber/cobalt (HMF)**: `paired_amber`, `paired_cobalt`,
  `paired_purple`, `unpaired_amber`, `unpaired_cobalt`, `unpaired_purple`
  (`workflow/WES/rules/rtm/paired/CNV/purple.smk`,
  `workflow/WES/rules/rtm/unpaired/CNV/purple.smk`,
  `workflow/WGS/rules/rtm/paired/CNV/purple.smk`) — upstream `hmftools.sif`
  plus the multi-GB `hmf_pipeline_resources` tree built via `pull_zenodo`;
  not a portable conda image.
- **CNV FACETS / facets-suite + snp-pileup PoN**:
  `CNA_snp_pileup_nor`, `CNA_snp_pileup_tum`, `pon_facetsCH`,
  `facets_pileup`, `facets_calling`, `facets_gene_cna`,
  `facets_annotate_maf` (`workflow/WGS/rules/rtm/paired/CNV/facets.smk`,
  `facets_suite.smk`, WES `cnv_facets.smk`) — custom
  `facets-suite-dev.img` and the snp-pileup PoN chain; requires compiling
  `cnv_facets` C++.
- **SV gridss/BRASS/linx/igcaller/jasmine**: `SV_gridss`,
  `SV_gridss_filter`, `gridss_rename_tumor`, `SV_brass_bamstat`,
  `SV_brass`, `brass_cnv`, `brass_pre_merge`, `brass_ascat`,
  `paired_linx`, `report_linx`, `SV_igcaller`, `jasmine_merge`,
  `gridss_pre_merge`, `manta_pre_merge`, `delly_pre_merge`,
  `svaba_pre_merge`, `SV_sansa_merge` (`workflow/WGS/rules/SV.smk`,
  `SV/{BRASS,gridss,linx,igcaller,jasmine_merge}.smk`) — custom
  `gridss2`/`brass634`/`jasminesv` sifs and `igcaller-1.2.1.simg` plus
  Sanger VAGrENT/BRASS and HMF resource trees (and hardcoded upstream local
  paths). delly/svaba/lumpy+svtyper/Manta SV are ported.
- **WES/WGS SNV sage/deepvariant/pindel/octopus/UnifiedGeniTyper**:
  `paired_sage`, `pave_anno_sage`, `sage_filter_pass`,
  `paired_pave_filter_pass`, `paired_sage_germline`,
  `sage_germline_filter_pass`, `deepvariant_somatic_call`,
  `deepvariant_filter_germline`, `deepvariant_filter_somatic`,
  `deepvariant_call`, `unpaird_deepvariant_call`, `deepvariant_norm`,
  `octopus_call_paired`, `octopus_paired_somatic`,
  `octopus_paired_germline`, `octopus_call_tumor_only`,
  `unpaired_PI_call`, `PI_ggz_unpaired`, `build_unpaired_fake_bam`,
  `cgppindel_filter_somatic_unpaired`, `cgppindel_filter_somatic`,
  `call_variants_UnifiedGenoTyper`,
  `unpaired_call_variants_UnifiedGenoTyper` — custom
  `deepvariant_somatic`/`cgppindel`/`sage`/`octopus` containers and
  reference/resource trees.
- **WGS Battenberg/ecDNA/VirusScan**: `CNA_Battenberg`,
  `CNA_Battenberg_v2`, `CNA_Battenberg_combine`,
  `CNA_Battenberg_ABSOLUTE_GISTIC`, `battenberg_call`, `ampliconsuite`,
  `virusbreakend` (`WGS/rules/rtm/paired/CNV/Battenberg.smk`,
  `CNV/ecDNA.smk`, `VirusScan.smk`, WES `cgp/cgpBattenberg.smk`) —
  `cgpbattenberg371.sif` + 1000G impute references; custom
  ecDNA/ampliconsuite and gridss/VirusScan containers + virusbreakend DB.
- **conpair contamination check**: `conpair_pileup`, `conpair_concordance`,
  `conpair_contamination`, `conpair` (`workflow/WGS/rules/qc.smk`) —
  custom `conpair_latest.sif` container.

See [gated_branch_audit.md](gated_branch_audit.md) for the issue #9
per-rule execution inventory.
