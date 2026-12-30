# oxo-flow-clindet — Cancer genome & transcriptome analysis (WES/WGS/RNA): somatic+germline+CNV+SV calling, MAF annotation, case report

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-clindet-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-clindet-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-clindet-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/WangLabCSU/oxo-flow-clindet/actions/workflows/ci.yml/badge.svg)](https://github.com/WangLabCSU/oxo-flow-clindet/actions/workflows/ci.yml)

> ⇄ Port of [`zyllifeworld/clindet`](https://github.com/zyllifeworld/clindet) @ `360c81d6`
> — ported with the documented exclusions and fixes below. Part of the
> [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

Clinical WES tumor/normal pipeline: fastp QC → bwa+fixmate+samtools sort →
GATK MarkDuplicates → five SNV callers (Mutect2, VarDict, VarScan2, MuSE,
HaplotypeCaller) plus germline Strelka2+Manta and CaVEMan → bcftools
normalization → vcf2maf with VEP annotation → merged MAF → region-based
mutation flagging → cancer case report (Rmd/knitr) and MultiQC.

## Contents

- [Installation](#installation)
- [Usage](#usage) — quick start, own-data setup, run types, CaVEMan, RNA stages
- [Outputs and default gates](#outputs-and-default-gates)
- [Non-human genomes (config parity)](#non-human-genomes-config-parity)
- [Fidelity and exclusions](docs/fidelity.md) / [Not ported](docs/not_ported.md) / [Gated branch audit](docs/gated_branch_audit.md)
- [Source](#source)
- [Test](#test)
- [Verified scope and limitations](#verified-scope-and-limitations)
- [License](#license) / [Community](#community)
- [Excluded upstream rule names](docs/excluded_rules.md)

## Installation

### Prerequisites: conda or mamba

Every computational rule runs in a repo-local conda environment declared in
`envs/*.yaml`; oxo-flow creates and reuses these environments automatically
and does not bundle a package solver. Install **conda** (e.g. Miniconda) or
**mamba** and make it available on `PATH` before running the workflow. The
examples use `conda`; substitute `mamba` if that is your manager.

Without conda/mamba on `PATH`, `oxo-flow env list` reports no conda backend
and `oxo-flow env check main.oxoflow` fails for every computational rule with
`conda is not installed or not in PATH`; neither the quick start nor a
real-data run can start.

### 1. Install oxo-flow

Requires **oxo-flow ≥ 0.38.0** (the tested/pinned release). The merged
single-entry form with wildcard-scoped `when` predicates and per-instance
pair binding requires oxo-flow ≥ 0.16.0. Release binary (recommended):

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.38.0/oxo-flow-v0.38.0-x86_64-unknown-linux-gnu.tar.gz
echo "a8896481d03e1145925c1c3b58676ca8a3015d6ee657ff661d0b9ce9180cd84e  oxo-flow.tar.gz" | sha256sum -c -
tar xzf oxo-flow.tar.gz
sudo mv oxo-flow /usr/local/bin/
```

Alternative: `conda install -c bioconda oxo-flow-cli` (the bioconda package
may lag behind releases; other platform binaries are on the releases page).

### 2. Get this workflow

```bash
git clone https://github.com/WangLabCSU/oxo-flow-clindet.git
cd oxo-flow-clindet
```

Run the commands in this README from the repository root.

### 3. Requirements

- **Environment manager**: conda or mamba on `PATH` (see
  [Prerequisites](#prerequisites-conda-or-mamba)); the repo-local conda envs
  in `envs/` are required for every computational rule.
- **Reference data** (paths in `[config]`, edit `main.oxoflow`): genome FASTA
  with `.dict` (a prebuilt `.fai` is optional — `reference_index` creates one
  under `{output_dir}/{genome_version}/results/ref/reference/` without ever
  writing beside the input reference), target BED, dbSNP / Mills
  gold-standard indels / gnomAD VCFs. `reference_bwa_index` builds the BWA
  index once in the output tree (`wes`/`wgs`), and `target_bed_index` builds
  the bgzip+tabix target once for Manta/Strelka; opt-in BQSR similarly stages
  known-sites symlinks + tabix via `known_sites_index`. All per-pair consumers
  read these staged files read-only, so shared references may be read-only or
  pre-staged in a read-only reference directory of your choice. Annotation
  VCFs need tabix indexes (runtime, when running the pipeline for real).
- **VEP cache**: GRCh38, cache version 110, at the configured `vep_data`
  path (upstream default: `resources/ref_genome/hg38/vep`). The vcf2maf
  rules and the downstream MAF merge/flag/cancer-report tail are disabled
  while `vep_cache_ready = false`; set it to `true` once the cache is in
  place to enable them (upstream fails hard without it).
- **Compute**: up to 24 threads / 10 GB per rule (mapping rules request
  24 threads; the cancer report 10 GB). The optional RNA isofox stage uses
  a **30 GB** JVM heap (`isofox_mem_mb = 30000`, passed as `-Xms`/`-Xmx`);
  `isofox_call` declares `memory = "36000M"` so the scheduler allocation
  also covers JVM metaspace/native overhead.
- **Scratch**: every GATK/Picard/STAR/mapping/CNV rule creates a per-rule,
  per-sample `mktemp -d "${TMPDIR:-/tmp}/<rule>.<pair_id>.XXXXXX"` scratch
  dir and cleans it via an EXIT trap (Java rules also pass it as
  `-Djava.io.tmpdir`). Set `TMPDIR` to a large local disk for production runs.
- **Network**: only needed for the optional one-time TRUST4 reference setup
  (`TRUST4_setup`, pinned tag `v1.1.5`, commit
  `54967e39f73f393b0c4cab460d45f7133a15518e`; per-pair `TRUST4_TBCR` rules
  only read the staged result) and initial conda/package downloads (and the
  pinned CaVEMan source build via `envs/caveman.post-deploy.sh`). Pre-stage
  `trust4_f`/`trust4_ref` in the configured `trust4_dir` for air-gapped hosts.
- **Fixture references**: the mini fixture ships synthetic
  `known_sites1/2.mini.vcf.gz` generated by `test/generate_bqsr_refs.py`;
  the multi-MB upstream 1000G known-sites VCF is **not** committed — stage
  real varanno known-sites in a shared reference directory for real-data BQSR.
- **Default gates**: `run_type = wes`, `skip_caveman = false`,
  `vep_cache_ready = false`, `cnv_enabled = false`, `run_report = true`.
  CaVEMan is **on by default** (it requires the one-time
  `envs/caveman.post-deploy.sh` step), and a default WES run stops before the
  VEP/MAF/case-report tail. Pass `--arg skip_caveman=true` to opt out on hosts
  without the CaVEMan binaries; see [Usage](#usage) and
  [Outputs and default gates](#outputs-and-default-gates).
- **Tools**: repo-local conda envs in `envs/` — there are no container
  (`singularity =` / `docker =`) directives left in the workflow. Pinned
  versions include varscan 2.4.6, vcf2maf 1.6.22, ensembl-vep 114.2,
  libboost 1.85.0, strelka 2.9.7 (the 2.9.10 conda build's strelka2 binary
  segfaults in the loader on glibc 2.39, see `envs/strelka.yaml`), GATK
  4.6.2.0 (`envs/gatk4.yaml`), VarDict 1.8.3 (`envs/vardict.yaml`), MuSE
  2.1.2 (`envs/muse.yaml`), LoFreq 2.1.5 (`envs/lofreq.yaml`), FreeBayes
  1.3.9 (`envs/freebayes.yaml`), delly 1.7.2 (`envs/delly.yaml`), svaba
  1.2.0 (`envs/svaba.yaml`) and arriba 2.4.0 (build hdbdd923_4, `envs/arriba.yaml`).
  CaVEMan 1.15.3 has no bioconda/conda-forge package: `envs/caveman.yaml`
  installs its era-consistent dependencies and
  `envs/caveman.post-deploy.sh` builds the pinned upstream
  cgpCaVEManWrapper/cgpCaVEManPostProcessing/CaVEMan sources into the env
  (one-time step; see "Skipping CaVEMan" below). On hosts that have not
  run that step, pass `--arg skip_caveman=true` to drop the CaVEMan branch;
  the default `skip_caveman = false` keeps the upstream CaVEMan path on once
  `envs/caveman.post-deploy.sh` succeeds.
  The `clindet`, `freec`, `sequenza`, `sequenza_r`, `cancer_report`,
  `clindet_mut`, `clindet_vep`, `arriba`, `caveman`, `delly`, `freebayes`,
  `gatk4`, `hmftools`, `lofreq`, `multiqc`, `muse`, `rsem`, `strelka`,
  `svaba` and `vardict` environment specs pin the **full linux-64 conda
  closure** to exact `channel::name=version=build` (direct dependencies
  first, then the complete transitive closure from a conda dry-run solve on
  2026-12-20; the closures were re-solved on 2026-12-21 with `sysroot_linux-64`
  pinned to 2.17 so they solve on glibc 2.17+ hosts, including the glibc 2.28
  older-glibc hosts where the earlier 2.39 sysroot/kernel-headers pins were
  unsatisfiable; see the comments in `envs/*.yaml`. `test/env_pin_check.py`
  checks every spec for exact builds/immutable pins and no ranges. Changing
  any pin changes the env content hash and requires an env rebuild before a
  rerun.

## Usage

Single entry file, mirroring the upstream Snakefile: `[config] run_type`
selects the rule tree, and paired vs tumor-only WES derives **per pair**
from the sample sheet.

### Quick start

From the repository root after [Installation](#installation). All commands
below require `oxo-flow` and conda/mamba (see
[Prerequisites](#prerequisites-conda-or-mamba)):

```bash
# 1. Check the workflow and preview the plan (validate/dry-run are static
#    plan checks; they do not stage references or download large files)
oxo-flow validate main.oxoflow
oxo-flow dry-run main.oxoflow                  # run_type = wes (default)

# 2. Fresh-host run without CaVEMan (no post-deploy step required)
oxo-flow run main.oxoflow -j 8 --arg skip_caveman=true

# 3. For the default CaVEMan-on tree, build its binaries once and run:
ENV="caveman-$(sha256sum envs/caveman.yaml | cut -c1-8)"
conda env create -n "$ENV" -f envs/caveman.yaml
conda run -n "$ENV" envs/caveman.post-deploy.sh
oxo-flow run main.oxoflow -j 8
```

The default command (`run_type = wes`) uses the bundled `samplesheet.csv`
and fixture references, runs paired and tumor-only WES calling,
normalization, merged VCF and MultiQC, and writes under
`mini_test/hg38_chr21/`. With `--arg skip_caveman=true` it skips the CaVEMan
branch; with the default `vep_cache_ready = false` it also skips the VEP /
MAF / cancer-report tail. See [Outputs and default gates](#outputs-and-default-gates)
for the exact layout and how to enable those stages.

Other run types:

```bash
oxo-flow dry-run main.oxoflow --arg run_type=wgs
oxo-flow dry-run main.oxoflow --arg run_type=rna
```

### Running on your own data

1. **Create your sample sheet** (default `samplesheet.csv`, referenced by
   `[workflow] pairs_file = "samplesheet.csv"`). One CSV row per pair. The
   `pairs_file` is the fan-out source: oxo-flow reads each row as a pair
   instance, binds the per-pair read columns into the rules, and derives
   `wildcard.control` from the `control` column (non-empty = paired;
   empty = tumor-only). No separate `[[pairs]]` block is needed.
2. **Point `[config]` at your references** (see the minimum keys below) or
   pass overrides on the command line. Use absolute paths or paths relative
   to the repository root. Paths must not contain `..` path components
   (`.`-containing names like `run..1` are fine): the guarded Manta/Strelka
   runDir cleanup refuses any `..` component fail-closed before deleting
   anything.
3. **Stage reference data** as noted in [Requirements](#3-requirements): genome
   FASTA + `.dict`, target BED, dbSNP/Mills/gnomAD VCFs (with tabix indexes),
   and the VEP cache if you want vcf2maf/MAF/cancer report.
4. **Decide on branches**: CaVEMan is on by default, so run
   `envs/caveman.post-deploy.sh` before a default WES run (or pass
   `--arg skip_caveman=true` to opt out); set `vep_cache_ready=true` for
   VEP/MAF/report; set `cnv_enabled=true` (with the CNV reference keys below)
   for the CNV subset; set `run_type=wgs` or `run_type=rna` for those trees.
5. **Validate, dry-run and run**, for example (absolute `output_dir` values
   are supported; the Manta/Strelka rules guard and quote their per-pair
   cleanup paths so they pass oxo-flow's shell-safety checks):

```bash
oxo-flow dry-run main.oxoflow --arg run_type=wes --arg output_dir=/path/to/out
oxo-flow run main.oxoflow -j 8 --arg run_type=wes --arg output_dir=/path/to/out \
  --arg genome_version=hg38 --arg reference=/ref/hg38/genome.fa \
  --arg reference_dict=/ref/hg38/genome.dict --arg target_bed=/ref/hg38/targets.bed \
  --arg dbsnp=/ref/hg38/dbsnp.vcf.gz --arg dbsnp_indel=/ref/hg38/Mills.vcf.gz \
  --arg dbsnp_gz=/ref/hg38/dbsnp.vcf.gz --arg mutect2_vcf=/ref/hg38/gnomad.vcf.gz \
  --arg mutect2_germline_vcf=/ref/hg38/gnomad.vcf.gz \
  --arg skip_caveman=true
```

#### Sample sheet columns

| Column | Meaning |
|---|---|
| `pair_id` | Pair/case identifier used in output paths and rule wildcards (must be unique and path-safe). |
| `experiment` | Tumor sample label recorded in the pair row (non-empty). |
| `control` | Normal sample label for paired analysis; leave empty for a tumor-only pair (this selects the tumor-only WES tree). |
| `experiment_type` | Experiment label (e.g. `wes`); preserved in the sheet. |
| `tumor_r1`, `tumor_r2` | Tumor FASTQ paths for WES/WGS. |
| `normal_r1`, `normal_r2` | Normal FASTQ paths for paired WES/WGS; leave empty for tumor-only. |
| `rna_r1`, `rna_r2` | RNA FASTQ paths (required for `run_type = rna`; otherwise leave empty). |

Example rows (paired, tumor-only, and RNA columns):

```csv
pair_id,experiment,control,experiment_type,tumor_r1,tumor_r2,normal_r1,normal_r2,rna_r1,rna_r2
mini,mini-T,mini-NC,wes,test/fixtures/reads/mini-T_R1.fq.gz,test/fixtures/reads/mini-T_R2.fq.gz,test/fixtures/reads/mini-NC_R1.fq.gz,test/fixtures/reads/mini-NC_R2.fq.gz,test/fixtures/reads/mini-T_RNA_R1.fq.gz,test/fixtures/reads/mini-T_RNA_R2.fq.gz
mini2,mini-T,,wes,test/fixtures/reads/mini2-T_R1.fq.gz,test/fixtures/reads/mini2-T_R2.fq.gz,,,test/fixtures/reads/mini2-T_RNA_R1.fq.gz,test/fixtures/reads/mini2-T_RNA_R2.fq.gz
```

A missing read path fails the strict placeholder gate at execution instead
of silently reusing another pair's reads. See [Per-pair reads](#per-pair-reads-multi-pair-support)
and [Run types](#run-types-upstream-valid_run_types).

#### Minimum `[config]` keys for real data

Edit `main.oxoflow` or override with `--arg key=value`. Values not listed
here can stay at their fixture defaults unless you use that branch.

| Run type | Keys to change |
|---|---|
| Common (all) | `output_dir` (default `mini_test`), `genome_version` (default `hg38_chr21`), `reference`, `reference_dict`, `target_bed` (required by `target_bed_index` and the WES/RNA callers; WGS also stages it), `dbsnp`, `dbsnp_indel`, `dbsnp_gz`, `mutect2_vcf`, `mutect2_germline_vcf`; annotation VCF tabix indexes must exist. Optional `pon` is the run-type-agnostic Mutect2 panel-of-normals VCF (tabix-indexed); see [Mutect2 panel of normals](#mutect2-panel-of-normals-pon). |
| WES (default) | Common keys; optional `wes_pon` (per-run override of `pon`); optionally `known_sites1`/`known_sites2` with `recal_bqsr=true`; set `vep_data` (+ `vep_species`, `vep_cache_version`, `ncbi_build`) and `vep_cache_ready=true` for vcf2maf/MAF/case report. |
| WGS | Common keys (WGS callers use whole-genome intervals built from the staged `.fai`; `target_bed` is still required by `target_bed_index`/`vcf_norm_muse` inputs, though WGS calling does not restrict intervals to it); WGS SV uses the delly/svaba branch; optional `wgs_pon` (per-run override of `pon`), `known_sites*`. |
| RNA | Common keys plus `rna_gtf` and the four Arriba database keys `arriba_blacklist`, `arriba_known_fusions`, `arriba_protein_domains`, `arriba_cytobands`; `target_bed` is required by the RNA SNV callers and Manta/Strelka; optional `pon`/`wes_pon`; optional `rsem_index`, `kallisto_index`, `salmon_index`, `hmftools_ensembl_data_dir` (30 GB isofox heap / 36 GB declared), `trust4_enabled` + `trust4_f`/`trust4_ref`. |
| Opt-in CNV | All of `freec_ini_template`, `freec_chr_len_file`, `freec_chr_files`, `sequenza_gc_wiggle`, `ascat_loci_prefix`, `ascat_alleles_prefix`, `ascat_gc_file`, `ascat_rt_file`, `ascat_gender`, `ascat_chroms`, `exomedepth_bed`; set `cnv_enabled=true` and keep `cnv_fixture_fallback=false` for real data. |

All `[config]` keys with defaults and units are visible at the top of
`main.oxoflow`; the many optional branches and their gates are documented
below. Override examples (a true single-key dry-run, and a run with an
absolute output directory and CaVEMan skipped):

```bash
oxo-flow dry-run main.oxoflow --arg output_dir=/scratch/clindet_run
oxo-flow run main.oxoflow -j 8 --arg output_dir=/scratch/clindet_run \
  --arg skip_caveman=true
```

Enable the VEP/MAF/case-report tail only after staging the VEP cache and
passing `--arg vep_cache_ready=true` (plus `vep_data` if it is not at the
default path).

### Mutect2 panel of normals (PoN)

The portable PoN surface is a **user-supplied, tabix-indexed VCF**. Configure
it with `--arg pon=/path/to/pon.vcf.gz` (all run types), or with the
per-genome keys `--arg wes_pon=...` (WES/RNA paired, WES tumor-only and RNA
Mutect2) or `--arg wgs_pon=...` (WGS Mutect2); a non-empty per-genome key
wins over `pon`. The four Mutect2 callers (`mutect2`,
`unpaired_mutect2_call`, `mutect2_wgs`, `mutect2_call`) pass the resolved
file as GATK `-pon` while still passing `--germline-resource`
(`mutect2_germline_vcf`; for the unpaired caller the staged germline
resource input). With no PoN configured they omit `-pon` entirely (the
shipped `hg38_chr21` fixture has no PoN).

**Fail-fast contract:** a configured PoN must exist, be non-empty, and have
a sibling `.tbi` or `.csi` index. A missing, empty or unindexed PoN aborts
the rule before GATK runs, and all Mutect2 callers clear stale outputs and
fail closed when the tool exits nonzero or writes a missing/headerless VCF.

**How to obtain/build a PoN outside this workflow (public sources):**
- Use a public resource-bundle PoN such as GATK's
  `1000g_pon.hg38.vcf.gz`
  (`https://storage.googleapis.com/gatk-best-practices/somatic-hg38/1000g_pon.hg38.vcf.gz`,
  bgzip-compressed; create a `.tbi` with `bcftools index -t` if your copy
  lacks one), matched to your reference build.
- Or build one outside the workflow from a set of normal samples with GATK4:
  per-normal `gatk Mutect2 -R <ref.fa> -I <normal.bam> --max-mnp-distance 0
  -O <normal.vcf.gz>`, then `gatk GenomicsDBImport --genomicsdb-workspace-path
  <pon_db> -L <intervals> -V <normal1.vcf.gz> -V ...`, then
  `gatk CreateSomaticPanelOfNormals --germline-resource
  <gnomad.vcf.gz> -V gendb://<pon_db> -O <pon.vcf.gz>`, and index with
  `bcftools index -t <pon.vcf.gz>`. See the GATK somatic calling
  documentation: `https://gatk.broadinstitute.org/hc/en-us/articles/360035531132`.

**Why the upstream build chain is excluded:** the upstream PoN build rules
(`workflow/{WES,WGS}/rules/rtm/paired/SNV/Mutect2_pon.smk`:
`call_variants_pon`, `pon_GB`, `M2_CSPN`, plus the PoN-clone `M2_ST`/
`M2_SNC`/`M2_contam`/`mutect2`/`M2_filter`; and `pon_facetsCH` in
`workflow/{WES,WGS}/rules/rtm/paired/CNV/facets.smk`) are deliberately not
ported — **D-class**: they depend on the excluded FACETS family, including
`snp-pileup`/FACETS container inputs and a hardcoded facility GenomicsDB
PoN workspace, and the port's `M2_ST`/`M2_SNC` are the existing Mutect2
chain rather than PoN-building clones. Build or stage a PoN externally as
above; the port only consumes it.


### Run types (upstream VALID_RUN_TYPES)

| run_type | Tree |
|---|---|
| `wes` (default) | paired WES for pairs with a control; **tumor-only WES for pairs without** (seven portable callers: Mutect2, HaplotypeCaller, varscan2, Strelka+Manta, vardict, lofreq, freebayes) — upstream's sample-sheet-derived branches, one DAG |
| `wgs` | WGS metrics + the paired callers with WGS config (`rules/91_wgs_callers.oxoflow` — no `--intervals`/`--callRegions`/`--exome`, Manta `somaticSV`) + delly/svaba SV chains (`rules/90_wgs.oxoflow`; LUMPY+SVTyper via `envs/lumpy.yaml`, including LUMPY/SVTyper in `all_sv`) |
| `rna` | fastp → STAR (arriba + mutation maps) → arriba fusion → SplitNCigarReads → unpaired SNV callers → VEP-gated MAF tail (upstream default stages `arriba` + `call_mut`) |

Upstream also defines `build_b37`/`build_hg38` (reference builders) and
`pull_zenodo` (data pull) run types — reference-data utilities without a
mini fixture; not ported (documented). The same rule family covers the
setup `download_*` (x19), `build_bwa_index`/`build_star_index`/
`build_kallisto_salmon_index`/`build_rsem_reference`/`rsem_star_index`/
`kallisto_salmon_index`/`bwa_index`, `create_conda_env`, `mass_config`,
`prerequisites(build conda env)` and `install_clindet_extras` rules —
all zero-coverage here.

The samplesheet (`samplesheet.csv`) holds one row per pair:
`pair_id,experiment,control,experiment_type,tumor_r1,tumor_r2,normal_r1,normal_r2,rna_r1,rna_r2`.
Read paths are **per pair**: `tumor_r1/r2` and `normal_r1/r2` feed the WES/WGS
fastp rules, and `rna_r1/r2` feeds the RNA rules via direct pair-column tokens
(`{tumor_r1}`, `{normal_r1}`, `{rna_r1}`, …; supported by oxo-flow ≥ 0.16.0).
Leave `control` and the normal columns empty for a tumor-only pair, and leave
the normal columns empty when no normal exists. A missing read column fails the
strict placeholder gate at execution rather than silently reusing another
pair's reads. Requires oxo-flow ≥ 0.16.0 (wildcard-scoped `when` predicates
and per-pair columns).

### Skipping CaVEMan (skip_caveman)

`envs/caveman.yaml` covers the CaVEMan rules (`CM_call`, `CM_flag`).
cgpCaVEManWrapper 1.15.3, cgpCaVEManPostProcessing 1.8.9 and the CaVEMan
1.14.1 core have no bioconda/conda-forge packages (and the image's base
PCAP-core 4.4.0 is newer than bioconda perl-pcap 3.5.2), so the spec
installs the pinned conda runtime/build toolchain and
`envs/caveman.post-deploy.sh` builds the pinned upstream commit archives
plus the CPAN modules conda lacks (`Attribute::Abstract`, `Config::IniFiles`,
`Term::UI` and its `Log::Message` dependencies) into the env. The env spec
name is `caveman`; the engine env name is `caveman-<hash8>` where
`<hash8> = sha256sum envs/caveman.yaml | cut -c1-8` (`CONDA_ENVS` is
configurable, default `~/.conda/envs`). Run the post-deploy once inside it:

```bash
ENV="caveman-$(sha256sum envs/caveman.yaml | cut -c1-8)"
conda env create -n "$ENV" -f envs/caveman.yaml
conda run -n "$ENV" envs/caveman.post-deploy.sh
# custom CONDA_ENVS: envs/caveman.post-deploy.sh "${CONDA_ENVS:-$HOME/.conda/envs}/$ENV"
# air-gapped/slow egress: CAVEMAN_SRC_CACHE=/path/to/prestaged-11-archives \
#   conda run -n "$ENV" envs/caveman.post-deploy.sh
```

Toolchain pins are `gcc=12.4.0`, `make=4.3`, `binutils=2.43`,
`coreutils=9.12`, `sed=4.10`, `tar=1.35`, `gzip=1.14`, `zlib=1.2.13`,
`bzip2=1.0.8`, `xz=5.2.6` and `curl=8.8.0` (the last curl/libcurl build on
the zlib 1.2.x ABI `vcftools` 0.1.16 requires); the script adds
`-include libgen.h` for `split.c` under GCC 12+ and puts CaVEMan's `-Isrc`
ahead of linasm's installed headers. linasm 1.13 ships a 32-bit x86
`build/fasm`, so the host must be x86_64 with 32-bit ELF support
(`/lib/ld-linux.so.2`).

oxo-flow's conda backend has no post-deploy hook, so hosts that have not
run that step can keep `skip_caveman = true` (in `[config]` or via
`--arg skip_caveman=true`).
The CaVEMan rules (`CM_cnv`, `CM_call`, `CM_flag`, `CM_germ_flag`) and
their downstream consumers (`vcf_norm_germline_caveman`,
`vcf2maf_germ_caveman`) are then skipped, and
`merge_paired_germ_maf_no_caveman` produces the same germline merge output
from Strelka2+Manta only. The default `skip_caveman = false` leaves the
upstream CaVEMan path, rules and outputs unchanged **once
`envs/caveman.post-deploy.sh` has succeeded in that env**; otherwise keep
`skip_caveman = true`.

### Per-pair reads (multi-pair support)

Upstream reads per-sample FASTQ paths from the sample sheet
(`Tumor_R1_file_path` etc.). The port reads them from the same per-pair rows
in `samplesheet.csv` (`tumor_r1/tumor_r2/normal_r1/normal_r2`,
`rna_r1/rna_r2`), and every fastp/alignment/STAR rule consumes those tokens.
The shipped sheet therefore has distinct mini and mini2 fixture read files
(mini2 tumor/RNA files are separate fixture copies), and a multi-pair sheet
maps each pair independently; the executed test suite asserts distinct plans, executes fastp for two pairs,
and proves the old global-read logic fails the guard.

### RNA default stages (optional stages gated)

The upstream mini-test default stages (`arriba`, `call_mut`) are the only
RNA rules scheduled by a default `run_type = "rna"` dry-run. Optional stages
are gated on their required indexes/resources so the default plan never
schedules an empty-index stage:

- RSEM (`cal_exp_RSEM`, `RSEM_sort_genome`, and `arriba_draw` which needs
  the RSEM genome BAM): requires non-empty `rsem_index`.
- kallisto / salmon: require non-empty `kallisto_index` / `salmon_index`.
- isofox (`STAR_isofox_map`, `isofox_call`): requires non-empty
  `hmftools_ensembl_data_dir`.
- TRUST4 (`TRUST4_setup`, `TRUST4_TBCR`): off by default; requires
  `trust4_enabled = true` and non-empty `trust4_f`/`trust4_ref`.

Enable the extras by supplying their resources, e.g.:

```bash
oxo-flow dry-run main.oxoflow --arg run_type=rna \
  --arg rsem_index=/ref/rsem_index \
  --arg kallisto_index=/ref/kallisto_index \
  --arg salmon_index=/ref/salmon_index \
  --arg hmftools_ensembl_data_dir=/ref/ensembl_data \
  --arg trust4_enabled=true

oxo-flow run main.oxoflow --arg run_type=rna -j 8
```

`test/run_rna.sh` dry-runs the default RNA plan without `-t` targets (asserting
optional empty-index rules are skipped) and a second plan with the resources
above (asserting each optional stage schedules).

**TRUST4 reproducibility**: `TRUST4_setup` runs once and checks out
`https://github.com/liulab-dfci/TRUST4.git` at tag `v1.1.5` (commit
`54967e39f73f393b0c4cab460d45f7133a15518e`, matching the exact
`trust4=1.1.5` pin in `envs/rsem.yaml`) under `trust4_dir` when `trust4_f` or
`trust4_ref` is missing, validating the pinned commit and writing a ready
marker; per-pair `TRUST4_TBCR` rules only read those staged files and
depend on the marker (no runtime clone/checkout or shared-directory race).
Pre-stage `trust4_f`/`trust4_ref` (or the pinned checkout) to run
air-gapped; the setup rule fails with a clear offline error otherwise.

## Outputs and default gates

All paths below are relative to
`{config.output_dir}/{config.genome_version}/` (fixture default:
`mini_test/hg38_chr21/`). Files are written per pair under `results/`; the
`when` gates in `main.oxoflow`/`rules/*.oxoflow` decide which branches run.

```
{output_dir}/{genome_version}/
├── results/
│   ├── ref/                              # staged reference/index/bed/known-sites inputs
│   ├── trimmed/                          # fastp-trimmed per-pair FASTQs and fastp QC
│   ├── mapped/paired/{pair_id}-{T,NC}.sorted.bam
│   ├── mapped/unpaired/{pair_id}-T.sorted.bam    # tumor-only: no -NC mate
│   ├── mapped/STAR/{pair_id}/            # RNA STAR BAM/log/_STARpass1/{Log.out,SJ.filt}
│   ├── dedup/paired/{pair_id}-{T,NC}.sorted.{bam,bai}
│   ├── dedup/unpaired/{pair_id}-T.sorted.{bam,bai}
│   ├── recal/                            # BQSR tables (recal_bqsr=true) or symlinks
│   ├── qc/dedup/paired/{pair_id}-{T,NC}.metrics.txt
│   ├── qc/ngs_bit/{pair_id}-gender.tsv            # paired SampleGender (WES/WGS)
│   ├── qc/ngs_bit/paired/{pair_id}/{pair_id}_{T,NC}_mapqc.txt  # paired MappingQC (WES/WGS)
│   ├── qc/dedup/unpaired/{pair_id}-T.metrics.txt
│   ├── vcf/paired/{pair_id}/*.vcf        # per-caller raw VCFs (paired WES/WGS)
│   ├── vcf/unpaired/{pair_id}/*.vcf      # tumor-only caller VCFs
│   ├── vcf/unpaired/{pair_id}/merge/{pair_id}.vcf      # merged tumor-only VCF
│   ├── vcf_norm/paired/{pair_id}/*.vcf   # normalized somatic VCFs
│   ├── vcf_norm/paired/{pair_id}/merge/{pair_id}.vcf   # merged somatic VCF
│   ├── vcf_germline_norm/paired/{pair_id}/*.vcf        # normalized germline VCFs
│   ├── maf/paired/{pair_id}/             # vcf2maf MAFs, merge/{pair_id}.maf, anno/{pair_id}.maf, split/{pair_id}.{snp,indel}.maf (VEP gate)
│   ├── maf_germline/paired/{pair_id}/    # germline MAFs + merge/ (VEP gate + CaVEMan/Strelka choice)
│   ├── maf/unpaired/{pair_id}/           # tumor-only MAF tail (VEP gate)
│   ├── mut/maf/{pair_id}/                # RNA vcf2maf MAFs + merge/{pair_id}.maf (VEP gate)
│   ├── mut/{STAR,dedup,vcf}/             # RNA mapping/dedup/caller intermediates
│   ├── cnv/paired/{freec,sequenza,exomedepth,ascat}/{pair_id}/  # paired CNV tool outputs (cnv_enabled=true)
│   ├── cnv/unpaired/freec/{pair_id}/                            # tumor-only Control-FREEC outputs (cnv_enabled=true)
│   ├── cnv/paired/{pair_id}/{pair_id}_{T,NC}cnv.bed             # CaVEMan empty CNV beds (default-on)
│   ├── fusion/{pair_id}_arriba_fusion.{tsv,pdf}                 # RNA arriba (run_type=rna)
│   ├── IG/TRUST4/{pair_id}_report.tsv                           # RNA TRUST4 (optional)
│   ├── summary/isofox/{pair_id}/                                # RNA isofox (optional hmftools)
│   ├── sv/paired/lumpy/{pair_id}/{pair_id}.lumpy.svtyper.vcf  # LUMPY+SVTyper paired WGS SV (all_sv)
│   ├── stats/paired/wgs_metrics/         # flagstat + WGS metrics / insert sizes
│   ├── stats/paired/wes_metrics/         # WES CollectHsMetrics
│   ├── report/{pair_id}/{pair_id}_cancer_report.html  # run_report=true + VEP gate
│   ├── multiqc/filelist.txt              # combined filelist fed to MultiQC
│   ├── multiqc_data/{pair_id}/filelist.txt
│   └── multiqc_report.html               # combined MultiQC for the selected run_type/pairs
└── logs/                                 # per-rule/per-pair logs
```

| Stage / output | Default WES (`run_type=wes`) | How to enable |
|---|---|---|
| Trimming, mapping, dedup, BAM QC, per-caller VCFs, normalization, merged VCF, MultiQC | **On** | Default (`skip_caveman` only affects CaVEMan rules) |
| CaVEMan (`CM_cnv`/`CM_call`/`CM_flag`/`CM_germ_flag` + germline norm/vcf2maf/merge) | **On by default**; needs `envs/caveman.post-deploy.sh` | Run post-deploy once, or pass `--arg skip_caveman=true` to skip it (merge uses `merge_paired_germ_maf_no_caveman`) |
| BQSR (`recal_bqsr`) | Off | `--arg recal_bqsr=true` with `known_sites1/2` |
| VEP / vcf2maf MAFs, MAF merge, mutation flagging, cancer report | **Off** (`vep_cache_ready=false`) | Stage the VEP cache and `--arg vep_cache_ready=true` (and `vep_data`, etc.) |
| ngs-bits assay QC (`ngs_bit_sample_gender`, `ngs_bit_mapping_tumor`/`_normal`) | **On** for paired WES/WGS | Default when a normal is present; consumed by the cancer report when it renders |
| CNV subset (freec/sequenza/exomedepth/ASCAT) | Off | `--arg cnv_enabled=true` plus the CNV reference keys; paired pairs run the paired subset, tumor-only WES pairs run Control-FREEC (pair-level `wildcard.control` gate; WGS unpaired not wired) |
| WGS callers/SV | Only with `run_type=wgs` | `--arg run_type=wgs` |
| RNA fusion/expression (`arriba`, optional RSEM/kallisto/salmon/isofox/TRUST4) | Only with `run_type=rna` | `--arg run_type=rna` plus the matching index/reference keys |
| RNA alternative splicing | Not ported | — |

Unified per-rule shell behavior clears stale outputs on rerun and fails
closed on missing/empty outputs; CNA tools take an explicit
`cnv_fixture_fallback=true` only for the documented degenerate mini fixture.

## CNV branch (opt-in) and fail-closed semantics

The CNV subset is off by default (`cnv_enabled = false`). Paired pairs
(`wildcard.control != ''`) run the paired subset and tumor-only WES
pairs (`wildcard.control == ''`, `run_type=wes`) run tumor-only Control-FREEC
(`unpair_freec_config` -> `freec_call_unpaired` -> `plot_freec_unpaired`,
aggregated by `all_cnv_unpaired`); a tumor-only pair has no `[control]`
section and uses `forceGCcontentNormalization=1` (upstream WES setting).
WGS unpaired is intentionally not wired because the port has no WGS unpaired
BAM producers, so WGS tumor-only pairs schedule no Control-FREEC rules.
The other paired tools (`sequenza`, `exomedepth`, `ASCAT`) and unpaired
purple remain paired-only/excluded respectively. When enabled, the portable
tools (`freec`, `sequenza`, `exomedepth`, `ASCAT`) are **fail-closed**: real tool crashes, OOMs, missing inputs, malformed outputs
and annotation errors exit nonzero and leave no "successful" empty/NA
output. A legitimate Control-FREEC zero-call success has a plottable ratio
baseline window (`0.8 < MedianRatio < 1.2`, `CopyNumber > 0`) with a
header-only or 0-byte CNVs file; other tools write a valid header-only output
(plus an explicit `*.zero_calls` sidecar for ExomeDepth) and no fallback
note. The documented degenerate-mini-fixture fallbacks require BOTH
`--arg cnv_fixture_fallback=true` and a known fixture error signature
(including Control-FREEC's exit-0 ratio with data rows but no plottable
baseline and 0-byte CNVs); they write explicit `*.fixture_fallback` sidecars
(and ASCAT's purity/ploidy TSV is rejected without provenance when
`ascat.bc` is NULL). Control-FREEC 11.6b ships `makeGraph2.0.R` for the real
plot path; plot rules clear partial/stale PNG and `.log2.png` artifacts on
failure. Fresh runs clear stale outputs and notes before writing atomically
(temp + rename), so a later successful rerun removes an old fallback note
and plot stub.

ASCAT configuration is explicit and validated in `scripts/ascat.R`:
`ascat_gender` (`XX` or `XY`) and `ascat_chroms` (comma-separated positive
integers and/or `X`/`Y` sex chromosomes; e.g. `21` or `1,2,...,22,X`).
The shipped `ascat_gender = "XX"` and `ascat_chroms = "21"` are mini-fixture
defaults for the chr21 reference; real runs must override both. ASCAT
prefixes accept either a directory (`.../ascat_loci/`, with `<chrom>.txt`
inside) or the upstream file-prefix convention (`.../G1000_loci_hg19_chr`,
which resolves `...G1000_loci_hg19_chr<chrom>.txt`).

The shipped FreeC/Sequenza/ASCAT/ExomeDepth paths and flags are
mini-fixture defaults, not real-data defaults. Real CNV runs must override
them: `freec_ini_template`, `freec_chr_len_file`, `freec_chr_files`,
`sequenza_gc_wiggle`, `ascat_loci_prefix`/`ascat_alleles_prefix` (directory
or file prefix), `ascat_gc_file`/`ascat_rt_file`, and `exomedepth_bed`.
In particular `exomedepth_use_target_bed = true` selects the shipped mini
target BED; set `--arg exomedepth_use_target_bed=false` for upstream
`exons.hg19`/`exons.hg38` behavior (or supply a real target BED) and keep
`cnv_fixture_fallback = false` for real runs.

Alternative splicing is **not ported** (upstream `360c81d6` adds
`workflow/RNA/rules/splicing.smk`; see [Upstream pin notes](#upstream-pin-notes-360c81d6-2026-12-12)).
The RNA path is a draft: only the default fusion/expression stages are
covered; no splicing rule or reference is shipped.

## Non-human genomes (config parity)

Upstream ships `workflow/config/conf/genomes.yaml` entries for worm
(`WBcel235`) and mouse (`mm10`) in addition to `b37`/`hg38` — the rules are
species-agnostic (same mapping/calling chain, different reference files),
so any upstream genome works by overriding the `[config]` reference keys:

| Upstream genomes.yaml key | WBcel235 (worm) | mm10 (mouse) |
|---|---|---|
| `REFFA` | `WBcel235_genome.fa` | `Sanger/core_ref_mm10/genome.fa` |
| `GTF` | `Caenorhabditis_elegans.WBcel235.114.gtf` | *(empty upstream)* |
| `DBSNP` / `DBSNP_INDEL` / `MUTECT2_VCF` | worm fake-dbsnp VCFs | *(mostly empty upstream)* |

e.g. `oxo-flow run main.oxoflow --arg reference=…/WBcel235_genome.fa --arg
target_bed=… --arg dbsnp=…` (the paired WES chain is what upstream runs for
these genomes; the exome bed is the genome's capture). The mini fixture kit
ships **no** non-human references, so a user-supplied genome FASTA/GTF,
annotation and capture BED are required.

## Fidelity and exclusions

This is a port with documented exclusions and fixes, not a byte-for-byte copy
of every upstream rule. The default WES chain, callers, BAM/VCF handling and
gates are described in [docs/fidelity.md](docs/fidelity.md) and the README
sections above. Major exclusions include container-only CNV/SV tools, RNA
alternative splicing, licensed sentieon/MAJIQ branches, and upstream
reference-building utilities; they are summarised in the Fidelity document and
[not_ported.md](docs/not_ported.md). The remaining excluded upstream rule names
by file are listed in [docs/excluded_rules.md](docs/excluded_rules.md).
The issue #9 audit ([docs/gated_branch_audit.md](docs/gated_branch_audit.md))
inventories every gated rule as executed offline, historical+plan,
plan+static, or aggregator sentinel, and records the excluded CNV/SV/resource
container families and their upstream blockers.

`scripts/merge_maf.R` is shared by all five MAF merge rules and matches the
upstream **WES** copy at the pinned commit `360c81d6`
(`workflow/WES/scripts/merge_maf.R:44`): `fil1` excludes `Targeted_Region`
and `Intron`, so pure `Intron` rows (`Variant_Classification == "Intron"`,
e.g. `intron_variant`-only annotations) are dropped from the merged MAF. The
upstream WGS and RNA copies (`workflow/WGS/scripts/merge_maf.R:51`,
`workflow/RNA/scripts/merge_maf.R:44`) exclude only `Targeted_Region`, so the
shared port script drops pure `Intron` rows that upstream WGS/RNA would keep;
WES is the default catalog path. Only those two classes are excluded by
`fil1` — other non-exonic classes such as `3'UTR`, `5'UTR`, `IGR`, `RNA`, and
`3'Flank` still pass — while rows whose `all_effects` contain
`missense_variant|stop|splice|inframe|frameshift|synonymous` are re-admitted
via the `fil1 | fil2` union. See `scripts/merge_maf.R` and the
`test/test_merge_maf.py` guard asserting the `Intron` row is dropped.

## Source

Ported from **[zyllifeworld/clindet](https://github.com/zyllifeworld/clindet)**,
version `360c81d6` (MIT). Created 2026-08-15; this workflow **may lag
upstream releases**. Attribution in `NOTICE.md`; upstream license in
`LICENSE.upstream`.

### Upstream pin notes (`360c81d6`, 2026-12-12)

This refresh moves the pin from `582a9131` to `360c81d6` (one upstream
commit, 31 files). Mirrored:

- the FreeBayes VCF sort before vcf2maf in the unpaired WES tail
  (`vcf2maf_unpaired_freebayes`; `bcftools` added to the VEP env so the
  sort is available);
- pin/metadata/README/NOTICE updates.

Explicitly excluded (full per-rule list in [docs/excluded_rules.md](docs/excluded_rules.md)):

- **RNA alternative splicing** (`workflow/RNA/rules/splicing.smk`:
  STAR splice map, Salmon splicing quant, strandness/read-length
  detection, rMATS/MAJIQ/SUPPA2/SplAdder) plus the RNA single-end/layout
  refactor and helper scripts/env — MAJIQ needs an academic license and a
  custom image; the other callers need splicing references not in the mini
  fixture; end-to-end RNA testing is out of scope. The RNA path stays **draft**.
- **WGS sentieon additions** (paired PON build + unpaired TNscope) —
  sentieon is licensed commercial software, already excluded.
- **Genome config split** (per-genome YAML + `load_genome_configs.smk`) —
  the port intentionally keeps a flat `[config]` surface.

Within that upstream refresh itself, no default WES/WGS behavior changed
beyond the FreeBayes sort. The port changes in this port
(staged-reference wiring, multiallelic merge, MuSE WES target filtering,
header-only Strelka merges) are separate and documented above.

## Test

```bash
# Requires oxo-flow >= 0.38.0 on PATH, or OXO=/path/to/oxo-flow.
bash test/run.sh      # DNA: static checks + executed offline regression suites + validate/lint/dry-run
bash test/run_rna.sh  # RNA: validate + lint + default-plan and optional-stage dry-runs
```

`test/run.sh` and `test/run_rna.sh` both require an **oxo-flow** binary on
`PATH` (CI installs v0.38.0) or `OXO=/path/to/oxo-flow`; they fail with a clear
message when it is missing. `test/run.sh` runs `python3 test/check_static.py`
(offline static assertions: metadata scope matches the 207 rule names,
README prerequisites/output-tree/metadata consistency and internal anchors,
guarded Manta/Strelka runDir cleanup, isofox memory headroom,
per-rule Java scratch dirs, strict shell guards/validations,
shared-reference/target-BED staging, fail-closed CNV guards,
merge/multiallelic/sample-rename guards, STAR/TRUST4 contracts, optional RNA
gates, per-pair read tokens, WGS whole-genome intervals, and single-instance
aggregations) plus **executed** offline suites that exercise real
scripts/rule shells with minimal fixtures and stubbed external-tool
boundaries:

- `test/test_merge_and_rename.py` — deterministic numeric merge fixture
  (multiallelic split, alt-specific AD/DP/VAF/GT, provenance/FILTER, explicit
  and alias sample resolution, failure injection, rerun/stale output) and the
  header-only VCF sample renamer across all four merge rules.
- `test/test_cnv_r.py` — executes the real `ascat.R`, `ascat_pp.R`,
  `sequenza_call.R`, `exomedepth.R` and CNV rule shells through `scripts/smk.R`
  with stubbed package functions: success numerics, zero-call outputs,
  fixture fallback notes, failure injection, stale-note cleanup, invalid
  ASCAT gender/chroms, and missing-provenance rejection.
- `test/test_cnv_shell.py` — executes the `freec_call_paired`/`plot_freec`
  and `freec_call_unpaired`/`plot_freec_unpaired` shells: real-failure
  fail-closed, explicit fixture fallback, zero-call success, rerun/stale
  outputs and plot fallback/real paths (unpaired outputs asserted under
  `cnv/unpaired/freec`).
- `test/test_shared_rules.py` — fresh-reference index staging (no writes beside
  inputs), staged BWA index + mapping/patch, staged `.fai` VarDict norm, target
  BED index once + read-only target use across concurrent pairs, executed
  success/failure/runWorkflow-failure/silent-empty-log/masking-mutation checks
  for all 10 Manta/Strelka config rules, executed `..`-component runDir
  refusals (fail-closed with no deletion or tool invocation) and
  `..`-substring `output_dir` acceptance, and MuSE WES target filtering/WGS
  no-filter branches.
- `test/test_rna_rules.py` — one-time STAR index, per-pair STAR mapping with
  all-contig SJ output, `STAR_arriba_map` real STAR/samtools log capture
  (scratch temp, atomic non-empty publish, failure and silent-empty-log
  branches), concurrent read-only index use, and TRUST4 setup/pair rules
  (pre-staged, pinned clone, offline failure, existing non-git/wrong-HEAD
  branches, no pair git).
- `test/test_optional_wgs.py` — 21 tests for executed gated WGS/SV/CaVEMan branches:
  CaVEMan `CM_call`/`CM_flag` staged `.fai`, stale cleanup and empty-log
  fail-closed branch; `CM_cnv` empty-bed stale cleanup and `CM_germ_flag`
  filter, non-empty-headerless, zero-byte-empty, stale and failure branches;
  `SV_delly`, `SV_delly_germ`,
  `SV_delly_sample_tsv`, `SV_delly_filter_somatic`, `SV_delly_to_vcf`,
  `delly_filter`, `delly2bnd` (real script with a minimal cyvcf2 boundary
  stub and breakpoint-base assertions), `SV_svaba`, default-off
  `SV_sansa_anno_svaba`/`SV_sansa_annodelly` and `SV_svanno_svaba` (exact
  tool flags, temp/atomic outputs, input preflight, stale cleanup, failure
  injection and malformed/empty/headerless-output fail-closed branches);
  WGS callers
  (`mutect2_wgs` PON/no-PON, HaplotypeCaller, `M2_ST`/`M2_SNC`/`M2_filter`,
  `varscan2_mpileup_wgs`, `vardict_wgs_bed_wgs`, `vardict_paired_mode_wgs`),
  WGS Picard stats, and WGS Manta/Strelka rules — all assert staged-reference
  arguments and failure/stale cleanup.
- `test/test_pon_contract.py` — executed Mutect2 PoN contract for all four
  Mutect2 rules (`mutect2`, `unpaired_mutect2_call`, `mutect2_wgs`,
  `mutect2_call`): no-PoN omits `-pon` while retaining
  `--germline-resource`, global `pon` fallback and per-run override
  precedence, `.tbi`/`.csi` acceptance, missing/empty/unindexed PoN
  fail-fast without invoking GATK, stale-output cleanup, and tool failure /
  empty / headerless VCF fail-closed branches.
- `test/test_lumpy.py` — executed WGS paired LUMPY+SVTyper chain:
  `extract_lumpy_evidence_{tumor,normal}` (1294/paired-read discordant filter,
  `extractSplitReads_BwaMem`, scratch sort/index, numeric content, failure and
  missing-index fail-closed), `lumpy_call_paired` (exact `-B/-S/-D` paired
  arguments, isolated `-T`/`-o` scratch, VCF numeric/PASS assertions,
  failure/empty/headerless fail-closed, rerun) and `lumpy_svtyper_paired`
  (recal BAM pair arguments, genotype numeric assertions, isolated `TMPDIR`,
  zero-variant header-only publish, failure/empty/headerless fail-closed, rerun).
- `test/test_optional_rna.py` — executed non-STAR/TRUST4 RNA branches:
  `arriba_fusion`, `isofox_call`, `SplitNCigarReads`, RNA
  HaplotypeCaller/Mutect2/FilterMutectCalls, `norm_filter_*`, LoFreq,
  VarDict/FreeBayes/VarScan single-mode callers, and all 20 `vcf2maf_*`
  rules (WES paired/germline/unpaired plus RNA), with staged-reference,
  numeric/output, failure and stale-output assertions.
- `test/test_optional_shells.py` — executed opt-in `apply_base_quality_
  recalibration_*` (tumor/normal/unpaired, scratch-dir cleanup),
  `sequenza_bam2seqz`/`sequenza_seqz_binning`, `freec_config` and
  `unpair_freec_config` (WES forceGC=1, no `[control]`, stale cleanup),
  all five MAF
  merge shells (with failure/stale-output checks), and `run_cancer_report`
  (stub Rscript boundary, argument/numeric-output/failure/empty-output checks,
  including the ngs-bits assay QC parameters).
- `test/test_ngs_bit.py` — executed paired ngs-bits QC rule shells:
  SampleGender (normal-BAM-only input, exact args, header/data-row and numeric
  ratio assertions) and MappingQC tumor/normal (exact args, TMPDIR/scratch
  cleanup, numeric metric assertions), with rerun/stale replacement,
  preflight missing BAM index/reference index/BED failures, tool-failure
  diagnostics, malformed-output rejection, and read-only input checks.
- `test/test_merge_maf.py` — executes all five MAF merge rules with real
  Rscript through `scripts/smk.R`: `#version` comment-prefixed header-only
  inputs (validated union header-only output, deterministic rerun, downstream
  split), all five rules' numeric duplicate/filter/sample assertions
  (including the upstream-WES-baseline pure-`Intron` exclusion), and
  malformed/comment-only/empty/missing-input fail-closed stale cleanup.
- `test/test_split_maf.py` — executes the real `split_maf_snp_indel` shell
  and upstream `scripts/split_maf.R` with local Rscript (plus stub-Rscript
  missing/empty-output cases): comment-preserving SNP/indel split numeric
  assertions, DNP exclusion, rerun/stale replacement, zero-category
  header-only success, and missing-column/missing-input/missing-or-empty-
  output fail-closed cleanup.
- `test/test_static_guards.py` — mutation tests for every guard family in
  the static guard checker (each representative mutation must make the guard
  checker fail with the expected diagnostic).
- `test/test_audit_g1.py` — executed regression + mutation suite:
  default WES CaVEMan-on vs `skip_caveman=true` and `vep_cache_ready=true`
  companion gates; absolute `output_dir` shell-safety plans across
  WES/WGS/RNA; default RNA plan skips optional empty-index stages and enables them with
  indexes/targets; per-pair read plans and executed fastp shells use distinct
  reads; WGS `M2_ST_wgs`/`M2_SNC_wgs` use the whole-genome `.fai` intervals BED
  (never the exome target BED) and fail closed when it is missing; multi-pair
  aggregations are single-instance (no race) and tumor-only-only cohorts get a
  combined MultiQC filelist/report (executed shells); old ungated/exome/global-read/
  paired-only aggregator logic mutations fail the guards; pair-level CNV
  gates (`wildcard.control == ''` WES unpaired vs `!= ''` paired) and
  tumor-only Control-FREEC config/script mutations fail the static guards.
- `test/test_rna_rules.py` / `test/test_optional_rna.py` also exercise the
  default and optional RNA rule shells with stubs.
- `test/env_pin_check.py` — offline check of every `envs/*.yaml`: exact
  `channel::name=version=build` pins for the full closure, allowed channels,
  no ranges/unpinned entries, immutable git pins where present; compares
  against the recorded solve closure `test/env_pin_snapshot.json`.

These suites require `pysam`, `Rscript`, and an oxo-flow binary (>= 0.38.0 on
PATH or `OXO=...`); CI installs `r-base-core`, `pysam`, and oxo-flow v0.38.0.
The R suite stubs only external package functions at the tool boundary — no
heavy bioconda env is installed in CI. The same suite also includes a real-package flag-mutation check when data.table/GenomicRanges are installed
(skipped otherwise; the stub profile still exercises the explicit empty-BED
output in CI).

## Verified scope and limitations

**Engine/toolchain in CI:** oxo-flow v0.38.0 (pinned release asset + SHA-256),
Python 3, pysam, Rscript and the pinned conda env specs. `test/run.sh` runs
offline static checks and executed rule-shell/script suites with boundary
stubs; `test/run_rna.sh` checks the default RNA plan and optional-stage
dry-runs. A full end-to-end cohort run is not performed in CI.

| Scope | Verification status | Notes |
|---|---|---|
| Default WES paired + tumor-only with CaVEMan skipped (`skip_caveman=true`, `vep_cache_ready=false`) | Previously validated end-to-end on the mini fixture (67 rules, exit 0) with an earlier engine; current CI runs validate/lint/dry-run plus executed offline suites | Covers BAM processing, callers, normalization, VCF merge, MultiQC. Historical record: [docs/verification.md](docs/verification.md). |
| CaVEMan (`CM_*`) | Default-on; executed `CM_call`/`CM_flag`/`CM_germ_flag` rule shells, `CM_cnv` empty-bed output, and dry-run gate branches (default-on and `skip_caveman=true`) offline; requires `envs/caveman.post-deploy.sh` for an end-to-end run | On by default; opt out with `skip_caveman=true` |
| VEP / vcf2maf / MAF / case report | Executed all 20 `vcf2maf_*` shells, all five MAF merge shells (`merge_paired_maf`, `merge_paired_germ_maf`, `merge_paired_germ_maf_no_caveman`, `merge_unpaired_maf`, `merge_rna_maf`), `split_maf_snp_indel` (real Rscript) and `run_cancer_report` with stubs; dry-run gates executed for `vep_cache_ready=true` with/without `skip_caveman=true`; gated off at default | Enable with a real VEP cache and `vep_cache_ready=true` |
| ngs-bits assay QC (`ngs_bit_sample_gender`, `ngs_bit_mapping_tumor`/`_normal`) | Executed offline rule shells (stub tool boundary) with numeric, rerun/failure and cleanup assertions; real SampleGender/MappingQC entry points probed in a temp ngs-bits 2025_12 conda env | Paired WES/WGS; wired as report inputs; envs/ngs_bit.yaml exact closure |
| BQSR (`recal_bqsr=true`) | Rule shells executed offline (tumor/normal/unpaired) | Off by default; needs known-sites references |
| CNV (`cnv_enabled=true`) | Executed fail-closed R/shell suites offline (paired subset + tumor-only WES Control-FREEC config/call/plot); fail-closed fallback only with explicit provenance for the mini fixture | Off by default; pair-level gates: paired subset vs tumor-only Control-FREEC; unpaired purple excluded |
| Mutect2 PoN contract | Executed `test/test_pon_contract.py` across all four Mutect2 rules with stubs (no-PoN, `pon` fallback/precedence, `.tbi`/`.csi`, missing/empty/unindexed fail-fast, failure/headerless output) | PoN is user-supplied; the upstream PoN build chain is D-class excluded |
| WGS (`run_type=wgs`) | Dry-run + executed WGS/SV rule-shell branches offline, including paired LUMPY+SVTyper extraction/call/genotyping with stale/failure/rerun and header/content assertions and the default-off delly/svaba/sansa/SVAnnotate SV branches with rerun/fail-closed checks (`envs/lumpy.yaml` pinned from a linux-64 conda solve; see [docs/gated_branch_audit.md](docs/gated_branch_audit.md)) | Not part of the default WES path; LUMPY is wired into paired WGS `all_sv` |
| RNA (`run_type=rna`) | Dry-run default/optional stages + executed RNA rule-shell branches offline | RNA remains a draft; splicing excluded |
| TRUST4 optional stage | Setup/pair rule shells executed offline with pinned commit checks; disabled by default | Enable with `trust4_enabled=true` and references |

**Honest limits:** the repo's fixture is tiny (900 bp chr21 + 20 kb chrX), so
real references, VEP cache, CNV reference data and full-size BAMs must be
supplied by the user. The CaVEMan post-deploy requires x86_64 with 32-bit ELF
support. Full-scale production runs are outside this repository's automated CI.
Detailed historical verification notes and the earlier evidence record are in
[docs/verification.md](docs/verification.md).

## License

Apache-2.0. Copyright (c) 2026 oxo-flow-community.

## Community

https://oxo-flow-community.github.io/

See [docs/excluded_rules.md](docs/excluded_rules.md) for the remaining upstream rule names by file.
