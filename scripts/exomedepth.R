# Ported from upstream zyllifeworld/clindet @ 582a9131
# workflow/WES/scripts/ExomeDepth.R, with documented port adaptations:
#   - use_target_bed=TRUE counts over the configured target BED on the mini
#     fixture (upstream counts over hardcoded exons.hg19; dead target.file).
#   - Fail closed: somatic.CNV.call / AnnotateExtra / CNV.calls extraction
#     errors exit nonzero unless cnv_fixture_fallback=TRUE AND the error
#     matches a documented degenerate-fixture signature. Sidecar notes
#     distinguish fixture fallbacks, annotation-only fallbacks and legitimate
#     zero-call results; stale outputs/notes are cleared before each run.
source("scripts/cnv_utils.R")

library(ExomeDepth)
library(R.utils)
library(GenomicRanges)
library(IRanges)
data(exons.hg19)

genome_version <- snakemake@wildcards[['genome_version']]

input_tumor_bam <- getAbsolutePath(snakemake@input[['Tum']])
input_normal_bam <- getAbsolutePath(snakemake@input[['NC']])
target.file <- snakemake@input[['bed']]
bam.files <- c(input_tumor_bam, input_normal_bam)

out_exom_rds <- getAbsolutePath(snakemake@output[['rds']])
out_exom_depth <- getAbsolutePath(snakemake@output[['tsv']])
reference.file <- snakemake@input[['ref']]

use_target_bed <- if ("use_target_bed" %in% names(snakemake@params)) {
  parse_cnv_bool(snakemake@params[['use_target_bed']], "use_target_bed")
} else {
  FALSE
}
fixture_fallback <- if ("fixture_fallback" %in% names(snakemake@params)) {
  snakemake@params[['fixture_fallback']]
} else {
  FALSE
}

call_note <- paste0(out_exom_rds, ".fixture_fallback")
tsv_call_note <- paste0(out_exom_depth, ".fixture_fallback")
anno_note <- paste0(out_exom_depth, ".annotation_fixture_fallback")
zero_note <- paste0(out_exom_depth, ".zero_calls")
clear_files(c(out_exom_rds, out_exom_depth, call_note, tsv_call_note,
              anno_note, zero_note))

CNV_COLS <- c("id", "chromosome", "start", "end", "type", "nexons",
              "reads.ratio", "BF", "reads.expected", "reads.observed",
              "reads.min", "reads.max", "p.value")
empty_calls <- function() {
  data.frame(
    id = character(), chromosome = character(), start = integer(),
    end = integer(), type = character(), nexons = integer(),
    reads.ratio = numeric(), BF = numeric(), reads.expected = integer(),
    reads.observed = integer(), reads.min = integer(),
    reads.max = integer(), p.value = numeric(),
    stringsAsFactors = FALSE
  )
}

target.df <- read.delim(target.file, header = FALSE, stringsAsFactors = FALSE)
if (ncol(target.df) < 3 || nrow(target.df) == 0) {
  stop("ExomeDepth target BED must have at least 3 columns and 1 row: ",
       target.file, call. = FALSE)
}
target.df <- target.df[, 1:3, drop = FALSE]
colnames(target.df) <- c("chromosome", "start", "end")
if (!is.numeric(target.df$start) || !is.numeric(target.df$end) ||
    any(is.na(target.df$start)) || any(is.na(target.df$end)) ||
    any(target.df$start >= target.df$end)) {
  stop("ExomeDepth target BED has invalid start/end coordinates: ",
       target.file, call. = FALSE)
}

if (use_target_bed) {
  # strip the chr prefix and let include.chr=TRUE re-add it — the upstream
  # hg38 branch (exons.hg19 + include.chr=T) expects that 7-column shape
  # (colnames<- below); include.chr=FALSE returns a 6-column frame that
  # breaks the upstream colnames assignment
  target.df$chromosome <- sub('^chr', '', target.df$chromosome)
  my.counts <- getBamCounts(bed.frame = target.df,
          bam.files = bam.files,
          include.chr = TRUE,
          referenceFasta = reference.file)
} else if (genome_version == 'b37') {
  my.counts <- getBamCounts(bed.frame = exons.hg19,
          bam.files = bam.files,
          include.chr = F,
          referenceFasta = reference.file)
} else {
  my.counts <- getBamCounts(bed.frame = exons.hg19,
          bam.files = bam.files,
          include.chr = T,
          referenceFasta = reference.file)
}

my.counts.df <- as.data.frame(my.counts)
if (ncol(my.counts.df) == 7) {
  colnames(my.counts.df) <- c('chromosome','start','end','exon','GC','tumor','normal')
} else if (ncol(my.counts.df) == 6) {
  colnames(my.counts.df) <- c('chromosome','start','end','GC','tumor','normal')
  my.counts.df$exon <- paste0('exon_', seq_len(nrow(my.counts.df)))
} else {
  stop('unexpected getBamCounts column count: ', ncol(my.counts.df), call. = FALSE)
}
if (nrow(my.counts.df) == 0) {
  stop("getBamCounts returned zero target rows; refusing empty call set",
       call. = FALSE)
}
if (!is.numeric(my.counts.df$tumor) || !is.numeric(my.counts.df$normal)) {
  stop("getBamCounts returned non-numeric read counts", call. = FALSE)
}

EXOMEDEPTH_CALL_FIXTURE_PATTERNS <- c(
  "mini.?fixture|degenerate|synthetic",
  "seqlevels|seqinfo",
  "colnames|column names",
  "number of rows|length mismatch|not equal|different number",
  "subscript out of bounds",
  "missing value where TRUE/FALSE needed",
  "non-numeric argument",
  "no overlapping|overlap.*zero|too few|insufficient",
  "not all.*(chromosome|seqlevel)|must be.*(same|equal).*chromosome"
)
EXOMEDEPTH_ANNO_FIXTURE_PATTERNS <- c(
  "mini.?fixture|degenerate|synthetic",
  "seqlevels|seqinfo",
  "chromosome.*(mismatch|not present|different)|different.*chromosome",
  "no overlaps|none of the ranges|found 0|empty"
)

myTest <- tryCatch(
  somatic.CNV.call(normal  = my.counts.df$normal,
                   tumor = my.counts.df$tumor,
                   prop.tumor = 0.1,
                   chromosome = my.counts.df$chromosome,
                   start = my.counts.df$start,
                   end = my.counts.df$end,
                   names = my.counts.df$exon),
  error = function(err) err
)

if (inherits(myTest, "error")) {
  msg <- conditionMessage(myTest)
  if (fixture_fallback_allowed(fixture_fallback, myTest,
                               EXOMEDEPTH_CALL_FIXTURE_PATTERNS)) {
    warning("ExomeDepth mini-fixture fallback (explicit cnv_fixture_fallback=TRUE): ",
            msg)
    empty <- empty_calls()
    atomic_save_rds(empty, out_exom_rds)
    atomic_write_table(empty, out_exom_depth)
    write_fixture_note(call_note, "ExomeDepth somatic.CNV.call", msg)
    write_fixture_note(tsv_call_note, "ExomeDepth somatic.CNV.call", msg)
    validate_nonempty_file(out_exom_rds, "ExomeDepth rds")
    validate_nonempty_file(out_exom_depth, "ExomeDepth tsv")
    quit(save = "no", status = 0)
  }
  stop("ExomeDepth somatic.CNV.call failed (set cnv_fixture_fallback=true ",
       "only for the documented degenerate mini fixture): ", msg, call. = FALSE)
}

# Legitimate zero-call success: nothing to annotate. Emit the documented
# empty schema plus an explicit zero_calls note (distinct from fallback).
pre_calls <- myTest@CNV.calls
if (!is.data.frame(pre_calls)) {
  stop("ExomeDepth somatic.CNV.call returned non-data.frame CNV.calls", call. = FALSE)
}
if (nrow(pre_calls) == 0) {
  cnv_calls <- empty_calls()
  atomic_save_rds(myTest, out_exom_rds)
  atomic_write_table(cnv_calls, out_exom_depth)
  atomic_write_lines(c("status=zero_calls", "tool=ExomeDepth"), zero_note)
  clear_files(anno_note)
  validate_nonempty_file(out_exom_rds, "ExomeDepth rds")
  validate_nonempty_file(out_exom_depth, "ExomeDepth tsv")
  quit(save = "no", status = 0)
}

if (genome_version == 'b37') {
  exons.hg19.GRanges <- GRanges(
    seqnames = exons.hg19$chromosome,
    IRanges(start = exons.hg19$start, end = exons.hg19$end),
    names = exons.hg19$name
  )
} else {
  exons.hg19.GRanges <- GRanges(
    seqnames = paste0('chr', exons.hg19$chromosome),
    IRanges(start = exons.hg19$start, end = exons.hg19$end),
    names = exons.hg19$name
  )
}

annotation_fallback <- FALSE
all.exons <- tryCatch(
  AnnotateExtra(x = myTest,
                reference.annotation = exons.hg19.GRanges,
                min.overlap = 0.001,
                column.name = 'exons.hg19'),
  error = function(err) err
)
if (inherits(all.exons, "error")) {
  msg <- conditionMessage(all.exons)
  if (fixture_fallback_allowed(fixture_fallback, all.exons,
                               EXOMEDEPTH_ANNO_FIXTURE_PATTERNS)) {
    warning("ExomeDepth annotation mini-fixture fallback (explicit ",
            "cnv_fixture_fallback=TRUE): ", msg)
    annotation_fallback <- TRUE
    all.exons <- myTest
    write_fixture_note(anno_note, "ExomeDepth AnnotateExtra", msg)
  } else {
    stop("ExomeDepth AnnotateExtra failed (set cnv_fixture_fallback=true ",
         "only for the documented degenerate mini fixture): ", msg,
         call. = FALSE)
  }
}

cnv_calls <- tryCatch(
  all.exons@CNV.calls,
  error = function(err) err
)
if (inherits(cnv_calls, "error")) {
  stop("ExomeDepth could not extract CNV.calls: ",
       conditionMessage(cnv_calls), call. = FALSE)
}
if (!is.data.frame(cnv_calls)) {
  stop("ExomeDepth CNV.calls is not a data.frame", call. = FALSE)
}
if (nrow(cnv_calls) == 0) {
  # Legitimate zero-call result: normalize to the documented schema and
  # mark it explicitly (distinct from a fixture fallback/failure).
  cnv_calls <- empty_calls()
  atomic_write_lines(c("status=zero_calls", "tool=ExomeDepth"), zero_note)
} else {
  # Columns actually produced by ExomeDepth 1.1.18 CallCNVs/viterbi.hmm
  # (after CallCNVs adds start/end/chromosome/id/BF/reads.ratio; AnnotateExtra
  # adds the annotation column). Do not demand non-existent columns.
  missing_cols <- setdiff(
    c("chromosome", "start", "end", "type", "nexons", "reads.ratio"),
    colnames(cnv_calls)
  )
  if (length(missing_cols)) {
    stop("ExomeDepth CNV.calls missing columns: ",
         paste(missing_cols, collapse = ","), call. = FALSE)
  }
  if (!is.numeric(cnv_calls$start) || !is.numeric(cnv_calls$end) ||
      any(is.na(cnv_calls$start)) || any(is.na(cnv_calls$end))) {
    stop("ExomeDepth CNV.calls has invalid start/end coordinates", call. = FALSE)
  }
}

atomic_save_rds(all.exons, out_exom_rds)
atomic_write_table(cnv_calls, out_exom_depth)
if (!annotation_fallback) clear_files(anno_note)
validate_nonempty_file(out_exom_rds, "ExomeDepth rds")
validate_nonempty_file(out_exom_depth, "ExomeDepth tsv")
