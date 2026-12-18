# Ported from upstream zyllifeworld/clindet @ 582a9131
# workflow/WES/scripts/ASCAT.R, with documented port adaptations:
#   1. chrom_names and gender are explicit validated params (config
#      ascat_chroms / ascat_gender; upstream hardcodes c(1:22) and 'XX').
#   2. Empty GCcontentfile / replictimingfile config values become NULL.
#   3. Fail closed: any ASCAT error exits nonzero unless the user explicitly
#      enables cnv_fixture_fallback=TRUE AND the error matches a documented
#      degenerate-mini-fixture signature. Fallback outputs carry a sidecar
#      note so they are distinguishable from real zero-variant/empty results.
source("scripts/cnv_utils.R")

library(R.utils)
library(glue)

genome_version <- snakemake@wildcards[['genome_version']]

input_tumor_bam <- getAbsolutePath(snakemake@input[['Tum']])
input_normal_bam <- getAbsolutePath(snakemake@input[['NC']])
output_rdata <- getAbsolutePath(snakemake@output[['rdata']])

threads <- as.numeric(snakemake@threads)

## ASCAT config
alleles.prefix <- snakemake@params[['allelesprefix']]
loci.prefix <- snakemake@params[['lociprefix']]
GCcontentfile <- snakemake@params[['GCcontentfile']]
rp_file <- snakemake@params[['replictimingfile']]

alleles.prefix <- paste0(getAbsolutePath(alleles.prefix), "/")
loci.prefix <- paste0(getAbsolutePath(loci.prefix), "/")
if (length(GCcontentfile) == 0 || is.null(GCcontentfile) ||
    !nzchar(as.character(GCcontentfile)[1])) {
  GCcontentfile <- NULL
} else {
  GCcontentfile <- getAbsolutePath(as.character(GCcontentfile)[1])
  if (!file.exists(GCcontentfile)) {
    stop("ASCAT GCcontentfile does not exist: ", GCcontentfile, call. = FALSE)
  }
}
if (length(rp_file) == 0 || is.null(rp_file) ||
    !nzchar(as.character(rp_file)[1])) {
  rp_file <- NULL
} else {
  rp_file <- getAbsolutePath(as.character(rp_file)[1])
  if (!file.exists(rp_file)) {
    stop("ASCAT replictimingfile does not exist: ", rp_file, call. = FALSE)
  }
}

if (!dir.exists(loci.prefix)) {
  stop("ASCAT loci prefix directory does not exist: ", loci.prefix, call. = FALSE)
}
if (!dir.exists(alleles.prefix)) {
  stop("ASCAT alleles prefix directory does not exist: ", alleles.prefix, call. = FALSE)
}

# Explicit gender/chroms config with validation (no hardcoded XX / c(1:22)).
gender_raw <- snakemake@params[['gender']]
if (is.null(gender_raw) || !nzchar(as.character(gender_raw))) {
  stop("ASCAT param gender is required and must be XX or XY", call. = FALSE)
}
gender <- as.character(gender_raw)
if (!gender %in% c("XX", "XY")) {
  stop("ASCAT param gender must be XX or XY, got: ", gender, call. = FALSE)
}

chroms_param <- snakemake@params[['chroms']]
chroms_text <- paste(as.character(chroms_param), collapse = ",")
chrom_parts <- trimws(strsplit(chroms_text, ",", fixed = TRUE)[[1]])
chrom_parts <- chrom_parts[nzchar(chrom_parts)]
if (!length(chrom_parts)) {
  stop("ASCAT param chroms must be a non-empty comma-separated list", call. = FALSE)
}
chrom_names <- suppressWarnings(as.numeric(chrom_parts))
if (any(is.na(chrom_names)) || any(chrom_names <= 0) ||
    any(chrom_names != floor(chrom_names))) {
  stop("ASCAT param chroms must contain positive integers, got: ",
       chroms_text, call. = FALSE)
}
if (anyDuplicated(chrom_names)) {
  stop("ASCAT param chroms contains duplicates: ", chroms_text, call. = FALSE)
}

fixture_fallback <- if ("fixture_fallback" %in% names(snakemake@params)) {
  snakemake@params[['fixture_fallback']]
} else {
  FALSE
}

work_dir <- snakemake@params[['wd']]
if (!dir.exists(work_dir)) dir.create(work_dir, recursive = TRUE)
setwd(work_dir)

if (genome_version == 'T2T') {
  rp_file <- NULL
  f_gv <- 'hg38'
} else if (genome_version == 'b37') {
  genome_version <- 'hg19'
  f_gv <- 'hg19'
} else if (genome_version == 'hg38_chr21') {
  # mini fixture: hg38 chr21 — ASCAT only accepts hg19/hg38/CHM13 in
  # getBAFsAndLogRs; the reference is a fragment of GRCh38, so hg38 is
  # the correct genome-version value
  f_gv <- 'hg38'
} else {
  f_gv <- genome_version
}

library(ASCAT)

# Documented degenerate-mini-fixture signatures. A fallback is only allowed
# when cnv_fixture_fallback=TRUE AND the error matches one of these; real
# crashes (OOM, missing tools, disk errors, etc.) always fail closed.
ASCAT_FIXTURE_PATTERNS <- c(
  "mini.?fixture|degenerate|synthetic",
  "aspcf",
  "convergence",
  "position.*count|count.*position|consisten",
  "non-numeric argument",
  "subscript out of bounds",
  "no rows|empty (data|table)|zero (rows|loci|positions|bins)",
  "missing value where TRUE/FALSE needed"
)

fallback_note <- paste0(output_rdata, ".fixture_fallback")
clear_files(c(output_rdata, fallback_note))

prepare <- function() {
  ascat.prepareHTS(
    tumourseqfile = input_tumor_bam,
    normalseqfile = input_normal_bam,
    tumourname = "Tumor",
    normalname = "Germline",
    allelecounter_exe = 'alleleCounter',
    loci.prefix = loci.prefix,
    alleles.prefix = alleles.prefix,
    gender = gender,
    genomeVersion = f_gv,
    nthreads = threads,
    chrom_names = chrom_names,
    tumourLogR_file = "Tumor_LogR.txt",
    tumourBAF_file = "Tumor_BAF.txt",
    normalLogR_file = "Germline_LogR.txt",
    normalBAF_file = "Germline_BAF.txt")
}

result <- tryCatch({
  prepare()
  ascat.bc <- ascat.loadData(
    Tumor_LogR_file = "Tumor_LogR.txt",
    Tumor_BAF_file = "Tumor_BAF.txt",
    Germline_LogR_file = "Germline_LogR.txt",
    Germline_BAF_file = "Germline_BAF.txt",
    gender = gender, genomeVersion = f_gv, isTargetedSeq = F)

  ascat.plotRawData(ascat.bc, img.prefix = "Before_correction_")

  ascat.bc <- ascat.correctLogR(
    ascat.bc,
    GCcontentfile = GCcontentfile,
    replictimingfile = rp_file
  )

  ascat.plotRawData(ascat.bc, img.prefix = "After_correction_")
  ascat.bc <- ascat.aspcf(ascat.bc, penalty = 25)
  ascat.plotSegmentedData(ascat.bc)
  ascat.output <- ascat.runAscat(ascat.bc, gamma = 1, write_segments = T)
  QC <- ascat.metrics(ascat.bc, ascat.output)
  list(ascat.bc = ascat.bc, ascat.output = ascat.output, QC = QC)
}, error = function(err) err)

if (inherits(result, "error")) {
  msg <- conditionMessage(result)
  if (fixture_fallback_allowed(fixture_fallback, result, ASCAT_FIXTURE_PATTERNS)) {
    warning("ASCAT mini-fixture fallback (explicit cnv_fixture_fallback=TRUE): ", msg)
    ascat.bc <- NULL
    ascat.output <- list(ploidy = NA_real_, purity = NA_real_,
                         goodnessOfFit = NA_real_)
    attr(ascat.output, "mini_fallback_error") <- msg
    QC <- NULL
    atomic_save_rdata(environment(), c("ascat.bc", "ascat.output", "QC"),
                      output_rdata)
    write_fixture_note(fallback_note, "ASCAT", msg)
  } else {
    stop("ASCAT failed (set cnv_fixture_fallback=true only for the documented ",
         "degenerate mini fixture): ", msg, call. = FALSE)
  }
} else {
  ascat.bc <- result$ascat.bc
  ascat.output <- result$ascat.output
  QC <- result$QC
  if (is.null(ascat.bc)) {
    stop("ASCAT returned a NULL ascat.bc object", call. = FALSE)
  }
  if (!is.list(ascat.output)) {
    stop("ASCAT returned a non-list ascat.output", call. = FALSE)
  }
  for (key in c("ploidy", "purity", "goodnessOfFit")) {
    if (is.null(ascat.output[[key]])) {
      stop("ASCAT output lacks ", key, call. = FALSE)
    }
    validate_finite_scalar(ascat.output[[key]], paste0("ASCAT ", key))
  }
  atomic_save_rdata(environment(), c("ascat.bc", "ascat.output", "QC"),
                    output_rdata)
  remove_fixture_note(fallback_note)
}
validate_nonempty_file(output_rdata, "ASCAT rdata")
