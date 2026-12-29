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
alleles.prefix_param <- snakemake@params[['allelesprefix']]
loci.prefix_param <- snakemake@params[['lociprefix']]
GCcontentfile <- snakemake@params[['GCcontentfile']]
rp_file <- snakemake@params[['replictimingfile']]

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

# Explicit gender/chroms config with validation (no hardcoded XX / c(1:22)).
gender_raw <- snakemake@params[['gender']]
if (is.null(gender_raw) || !nzchar(as.character(gender_raw))) {
  stop("ASCAT param gender is required and must be XX or XY", call. = FALSE)
}
gender <- as.character(gender_raw)
if (!gender %in% c("XX", "XY")) {
  stop("ASCAT param gender must be XX or XY, got: ", gender, call. = FALSE)
}

# ASCAT chrom_names is a mixed numeric/character vector upstream
# (default c(1:22, "X")); accept positive integers and X/Y without coercing
# sex chromosomes to NA.
chroms_param <- snakemake@params[['chroms']]
chroms_text <- paste(as.character(chroms_param), collapse = ",")
chrom_parts <- trimws(strsplit(chroms_text, ",", fixed = TRUE)[[1]])
chrom_parts <- chrom_parts[nzchar(chrom_parts)]
if (!length(chrom_parts)) {
  stop("ASCAT param chroms must be a non-empty comma-separated list", call. = FALSE)
}
chrom_values <- vector("list", length(chrom_parts))
chrom_keys <- character(length(chrom_parts))
for (i in seq_along(chrom_parts)) {
  token <- chrom_parts[i]
  if (grepl("^[1-9][0-9]*$", token)) {
    value <- suppressWarnings(as.integer(token))
    if (is.na(value)) {
      stop("ASCAT param chroms has an out-of-range integer: ", token,
           call. = FALSE)
    }
    chrom_values[[i]] <- value
    chrom_keys[i] <- as.character(value)
  } else if (token %in% c("X", "Y")) {
    chrom_values[[i]] <- token
    chrom_keys[i] <- token
  } else {
    stop("ASCAT param chroms must contain positive integers or X/Y, got: ",
         chroms_text, call. = FALSE)
  }
}
if (anyDuplicated(chrom_keys)) {
  stop("ASCAT param chroms contains duplicates: ", chroms_text, call. = FALSE)
}
chrom_names <- unlist(chrom_values, use.names = FALSE)

# Prefix layouts: the mini fixture passes directories ending in "/" whose
# files are <dir>/<chrom>.txt; upstream clindet passes file prefixes such as
# .../G1000_loci_hg19_chr where ASCAT itself forms <prefix><chrom>.txt.
# Support both without unconditionally appending "/".
resolve_ascat_prefix <- function(value, label, first_chrom) {
  if (is.null(value) || length(value) == 0 || !nzchar(as.character(value)[1])) {
    stop(label, " prefix is required", call. = FALSE)
  }
  raw <- getAbsolutePath(as.character(value)[1])
  if (dir.exists(raw)) {
    return(paste0(sub("/+$", "", raw), "/"))
  }
  probe <- paste0(raw, as.character(first_chrom), ".txt")
  if (file.exists(probe)) {
    return(raw)
  }
  stop(label, " prefix is invalid: expected a directory prefix (fixture ",
       "layout) or an upstream file prefix where ", probe, " exists",
       call. = FALSE)
}
loci.prefix <- resolve_ascat_prefix(loci.prefix_param, "ASCAT loci",
                                    chrom_names[1])
alleles.prefix <- resolve_ascat_prefix(alleles.prefix_param, "ASCAT alleles",
                                       chrom_names[1])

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
  "all\\.equal\\(allele_data",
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
