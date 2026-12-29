# Not ported: upstream rule families

These upstream families are excluded from the oxo-flow-clindet port;
see [fidelity.md](fidelity.md) for what is ported and
[excluded_rules.md](excluded_rules.md) for individual rule names.

- **Mutect2 PoN build chain (M2_CSPN/pon_GB/pon_facetsCH/call_variants_pon)** (`workflow/WGS/rules/rtm/paired/SNV/Mutect2_pon.smk`/`workflow/WES/rules/rtm/paired/SNV/Mutect2_pon.smk`, `pon_facetsCH` in WES/WGS `CNV/facets.smk`): `M2_CSPN`, `M2_SNC`, `M2_ST`, `M2_contam`, `M2_filter`, `call_variants_pon`, `mutect2`, `pon_GB` — **D-class excluded: needs the excluded FACETS family** (snp-pileup/FACETS container inputs and a facility GenomicsDB workspace). The portable surface is a user-supplied tabix-indexed PoN VCF via `config.pon`/`config.wes_pon`/`config.wgs_pon`; see README `Mutect2 panel of normals (PoN)`
- **BIC-seq2** (`workflow/WES/rules/rtm/paired/CNV/bicseq2.smk`/`workflow/WGS/rules/rtm/paired/CNV/bicseq.smk`): `bicseq`, `bicseq2_norm`, `bicseq2_samtools_normal`, `bicseq2_samtools_tumor`, `bicseq2_seg`
- **esvee** (`workflow/WGS/rules/rtm/paired/SV/esvee.smk`): `esvee_prep`
- **lumpy** (`workflow/WGS/rules/rtm/paired/SV/lumpy.smk`): `extract_lumpy_evidence`, `lumpy_call_paired`, `lumpy_svtyper_paired`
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
- **lancet2** (`workflow/WES/rules/rtm/paired/SNV/Lancet2.smk`): `lancet2_somatic_call`
- **moalmanac + split_maf_snp_indel** (`workflow/common/rules/case_report.smk`): `moalmanac_annotation`, `split_maf_snp_indel`
- **orange / bamMetrics (WGS report)** (`workflow/WGS/rules/report/orange.smk`): `bamMetrics_tumor`, `orange`
- **ngs_bit QC** (`workflow/common/rules/qc.smk`): `ngs_bit_mapping`, `ngs_bit_sample_gender`
- **summary_softwares** (`workflow/common/rules/summary_softwares.smk`): `clindet_hmftool_version`, `clindet_main_version`, `clindet_rsem_version`, `clindet_vep_version`
- **setup reference-data family** (`workflow/setup/*`): `build_b37_ref`, `build_bwa_index`, `build_hg38_ref`, `build_kallisto_salmon_index`, `build_rsem_reference`, `build_star_index`, `bwa_index`, `create_conda_env`, `download_ascat`, `download_ascat_refdata`, `download_b37_gatk`, `download_b37_hmftools`, `download_b37_reference`, `download_cdna`, `download_cdna_fasta`, `download_ensembl_gff3`, `download_gatk_resources`, `download_gatk_software`, `download_grch37_gff3`, `download_grch37_gtf`, `download_gtf`, `download_hg38_genome`, `download_hmftools`, `download_mutation_anno_bed_b37`, `download_mutation_anno_bed_hg38`, `download_rna_edit_vcf`, `download_sanger`, `download_sanger_refdata`, `download_vep_cache`, `download_vep_cache_hg38`, `download_zenodo_containers`, `install_clindet_extras`, `kallisto_salmon_index`, `mass_config`, `prerequisites`, `rsem_star_index`, `star_index`

