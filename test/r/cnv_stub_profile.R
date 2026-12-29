# R_PROFILE_USER stub for executing the CNV R wrappers end-to-end without the
# heavy ASCAT/Sequenza/ExomeDepth/Bioconductor conda envs. The real scripts
# run under scripts/smk.R; only external package functions are stubbed here.
# Behaviour is selected through environment variables:
#   CNV_STUB_MODE: success | fail_fixture | fail_unknown | ... (per tool)
#   CNV_STUB_CAPTURE: optional file recording ASCAT call arguments

library <- function(package, ...) invisible(NULL)

getAbsolutePath <- function(path) {
  if (!nzchar(path)) return(path)
  if (substr(path, 1, 1) == "/") return(path)
  file.path(getwd(), path)
}

getExportedValue <- function(pkg, name) {
  if (name == "chunk.apply") {
    return(function(input, FUN, ..., parallel = NULL) NULL)
  }
  stop("stub getExportedValue: unexpected ", pkg, "::", name)
}
assignInNamespace <- function(...) invisible(NULL)

exons.hg19 <- data.frame(
  chromosome = rep("21", 10),
  start = seq(1, 91, 10),
  end = seq(10, 100, 10),
  name = paste0("exon", seq_len(10)),
  stringsAsFactors = FALSE
)
data <- function(...) invisible(NULL)

IRanges <- function(start, end) data.frame(start = start, end = end)
GRanges <- function(seqnames, ranges, names = NULL) {
  data.frame(
    seqnames = as.character(seqnames),
    start = ranges$start,
    end = ranges$end,
    name = names,
    stringsAsFactors = FALSE
  )
}

stub_mode <- function() Sys.getenv("CNV_STUB_MODE", "success")
capture <- function(...) {
  path <- Sys.getenv("CNV_STUB_CAPTURE", "")
  if (nzchar(path)) {
    cat(paste(list(...), collapse = " "), "\n", file = path, append = TRUE)
  }
}

# ------------------------------------------------------------------ ASCAT ---
ascat.prepareHTS <- function(...) {
  a <- list(...)
  capture("ascat_prepare",
          paste0("gender=", a$gender),
          paste0("genome=", a$genomeVersion),
          paste0("chroms=", paste(a$chrom_names, collapse = ",")),
          paste0("lociprefix=", a$loci.prefix),
          paste0("allelesprefix=", a$alleles.prefix),
          paste0("threads=", a$nthreads))
  if (stub_mode() == "fail_prepare") stop("ASCAT prepareHTS failed: out of memory")
  invisible(NULL)
}
ascat.loadData <- function(...) list(stub = TRUE)
ascat.plotRawData <- function(...) invisible(NULL)
ascat.correctLogR <- function(x, ...) x
ascat.aspcf <- function(x, ...) {
  mode <- stub_mode()
  if (mode == "fail_fixture") {
    stop("aspcf did not converge on degenerate mini fixture")
  }
  if (mode == "fail_fixture_allele_positions") {
    stop("not all isTRUE(all.equal(allele_data[, 2], tumour_input_data[, 2])) && isTRUE(...) are TRUE")
  }
  if (mode %in% c("fail_unknown", "fail_prepare")) {
    stop("Segmentation fault (core dumped) in ASCAT")
  }
  x
}
ascat.plotSegmentedData <- function(...) invisible(NULL)
ascat.runAscat <- function(...) {
  if (stub_mode() == "fail_runascat") stop("runAscat returned no solution")
  list(ploidy = 2.1, purity = 0.75, goodnessOfFit = 0.91)
}
ascat.metrics <- function(...) list(metric = 1)

# --------------------------------------------------------------- Sequenza ---
sequenza.extract <- function(bin_seqz, verbose = FALSE) {
  if (stub_mode() == "seq_extract_fail") stop("sequenza.extract failed: corrupt seqz")
  list(bin_seqz = bin_seqz)
}
sequenza.fit <- function(seqz_data) {
  mode <- stub_mode()
  if (mode == "seq_fail_fixture") {
    stop("result$LPP - max.lik : non-numeric argument to binary operator (degenerate mini fixture)")
  }
  if (mode == "seq_fail_unknown") stop("out of memory during sequenza.fit")
  list(fit = TRUE)
}
empty_segments <- function() {
  data.frame(
    chromosome = character(), start.pos = integer(), end.pos = integer(),
    N.BAF = numeric(), sd.BAF = numeric(), depth.ratio = numeric(),
    sd.ratio = numeric(), CNt = integer(), L = numeric(), CNvalue = character(),
    p.value = numeric(), stringsAsFactors = FALSE
  )
}
sequenza.results <- function(sequenza.extract, cp.table = NULL, sample.id = NULL,
                             out.dir = getwd(), ...) {
  mode <- stub_mode()
  if (mode == "seq_results_fail") stop("sequenza.results failed writing files")
  if (mode == "seq_bad_cols") segments <- data.frame(x = 1)
  else if (mode == "seq_empty") segments <- empty_segments()
  else {
    segments <- data.frame(
      chromosome = c("chr21", "chr21"),
      start.pos = c(100L, 300L),
      end.pos = c(199L, 399L),
      N.BAF = c(1.25, 1.5),
      sd.BAF = c(0.1, 0.2),
      depth.ratio = c(0.98, 1.45),
      sd.ratio = c(0.05, 0.08),
      CNt = c(2L, 3L),
      L = c(10.5, 20.25),
      CNvalue = c("2", "3"),
      p.value = c(0.01, 0.02),
      stringsAsFactors = FALSE
    )
  }
  dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)
  write.table(segments,
              file = file.path(out.dir, paste0(sample.id, "_segments.txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  invisible(NULL)
}

# -------------------------------------------------------------- ExomeDepth ---
setClass("StubExomeDepth", slots = c(CNV.calls = "data.frame"))
getBamCounts <- function(bed.frame, bam.files, include.chr, referenceFasta) {
  if (stub_mode() == "ed_counts_fail") stop("getBamCounts failed: samtools missing")
  capture("ed_counts",
          paste0("include_chr=", include.chr),
          paste0("chrom1=", bed.frame$chromosome[1]),
          paste0("rows=", nrow(bed.frame)))
  n <- nrow(bed.frame)
  prefix <- if (isTRUE(include.chr)) "chr" else ""
  data.frame(
    chromosome = paste0(prefix, bed.frame$chromosome),
    start = bed.frame$start,
    end = bed.frame$end,
    GC = rep(0.5, n),
    tumor = seq(10, by = 10, length.out = n),
    normal = seq(12, by = 10, length.out = n),
    stringsAsFactors = FALSE
  )
}
empty_calls <- function() {
  data.frame(
    id = character(), chromosome = character(), start = integer(),
    end = integer(), type = character(), nexons = integer(),
    reads.ratio = numeric(), BF = numeric(), reads.expected = integer(),
    reads.observed = integer(), reads.min = integer(),
    reads.max = integer(), p.value = numeric(), stringsAsFactors = FALSE
  )
}
somatic.CNV.call <- function(...) {
  mode <- stub_mode()
  if (mode == "ed_fail_fixture") {
    stop("seqlevels mismatch on degenerate mini fixture")
  }
  if (mode == "ed_fail_unknown") stop("out of memory in somatic.CNV.call")
  if (mode == "ed_empty") {
    return(new("StubExomeDepth", CNV.calls = empty_calls()))
  }
  calls <- data.frame(
    id = c("exon_1", "exon_2"),
    chromosome = c("chr21", "chr21"),
    start = c(50L, 130L),
    end = c(99L, 179L),
    type = c("duplication", "deletion"),
    nexons = c(1L, 1L),
    reads.ratio = c(1.63, 0.59),
    BF = c(7.77, 3.26),
    reads.expected = c(150L, 110L),
    reads.observed = c(245L, 65L),
    reads.min = c(40L, 30L),
    reads.max = c(80L, 75L),
    p.value = c(0.001, 0.02),
    stringsAsFactors = FALSE
  )
  new("StubExomeDepth", CNV.calls = calls)
}
AnnotateExtra <- function(x, reference.annotation, min.overlap, column.name) {
  mode <- stub_mode()
  if (mode == "ed_anno_fixture") {
    stop("seqlevels mismatch in AnnotateExtra on degenerate mini fixture")
  }
  if (mode == "ed_anno_unknown") stop("out of memory in AnnotateExtra")
  calls <- x@CNV.calls
  calls[[column.name]] <- "exon"
  new("StubExomeDepth", CNV.calls = calls)
}
