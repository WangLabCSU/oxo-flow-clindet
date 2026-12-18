# Port note: upstream sequenza_call references "../../../../scripts/sequenza.R"
# (workflow/WES/rules/rtm/paired/CNV/sequenza.smk) — that file does NOT exist
# anywhere in zyllifeworld/clindet @ 582a9131 (verified by tree enumeration),
# so the upstream rule is broken at runtime. This script implements the
# standard sequenza call step (sequenza.extract -> fit -> results, the same
# three-step API the upstream intended), writing the same
# {sample}_segments.txt output the upstream wrapper targets.
# Version-compat shim (live-verified on tx-ubuntu, r-sequenza 3.0.0 +
# iotools 0.3.5): sequenza's gc.sample.stats calls
#   chunk.apply(input=..., FUN=..., CH.MAX.SIZE=..., parallel = <n>)
# but the chunk.apply it resolves is iotools::chunk.apply, whose parallelism
# argument is named CH.PARALLEL. The stray `parallel` therefore lands in
# iotools' `...` and is forwarded into the chunk FUN, killing the run with
# "unused argument (parallel = N)". No fixed r-sequenza exists (CRAN latest
# is 3.0.0), so the shim replaces chunk.apply inside namespace:iotools —
# installed here, BEFORE library(sequenza), so sequenza's
# importFrom(iotools, chunk.apply) binding resolves to the shim under both
# lazy and copy import semantics. Real-data runs take this identical path —
# it is a version bug, not a mini-fixture accommodation.
# Fail-closed audit fix: fit/result failures exit nonzero unless
# cnv_fixture_fallback=TRUE and the error matches a documented degenerate
# mini-fixture signature; stale outputs and notes are cleared first.
source("scripts/cnv_utils.R")

original_chunk_apply <- getExportedValue("iotools", "chunk.apply")
assignInNamespace(
    "chunk.apply",
    function(input, FUN, ..., parallel = NULL) {
        args <- c(list(input = input, FUN = FUN), list(...))
        if (!is.null(parallel)) {
            nms <- names(formals(original_chunk_apply))
            if ("parallel" %in% nms) {
                args$parallel <- parallel
            } else if ("CH.PARALLEL" %in% nms) {
                args$CH.PARALLEL <- parallel
            } else {
                stop("iotools::chunk.apply supports neither `parallel` nor ",
                     "`CH.PARALLEL`; cannot forward the parallelism argument")
            }
        }
        do.call(original_chunk_apply, args)
    },
    ns = "iotools"
)

library(sequenza)

bin_seqz <- snakemake@input[['bin_seqz']]
out_segment <- snakemake@output[['segment']]
wd <- snakemake@params[['wd']]
sample_id <- if ("sample_id" %in% names(snakemake@params)) {
  as.character(snakemake@params[['sample_id']])[1]
} else {
  sub("_segments\\.txt$", "", basename(out_segment))
}
if (!nzchar(sample_id)) {
  stop("sequenza_call: empty sample_id", call. = FALSE)
}
fixture_fallback <- if ("fixture_fallback" %in% names(snakemake@params)) {
  snakemake@params[['fixture_fallback']]
} else {
  FALSE
}

SEQ_COLS <- c("chromosome", "start.pos", "end.pos", "N.BAF", "sd.BAF",
              "depth.ratio", "sd.ratio", "CNt", "L", "CNvalue", "p.value")
empty_segments <- function() {
  data.frame(
    chromosome = character(), start.pos = integer(), end.pos = integer(),
    N.BAF = numeric(), sd.BAF = numeric(), depth.ratio = numeric(),
    sd.ratio = numeric(), CNt = integer(), L = numeric(), CNvalue = character(),
    p.value = numeric(), stringsAsFactors = FALSE
  )
}

fallback_note <- paste0(out_segment, ".fixture_fallback")
legacy_note <- paste0(out_segment, ".mini_fallback_note")
clear_files(c(out_segment, fallback_note, legacy_note))

if (!dir.exists(wd)) dir.create(wd, recursive = TRUE)

seqz_data <- sequenza.extract(bin_seqz, verbose = FALSE)

SEQ_FIXTURE_PATTERNS <- c(
  "mini.?fixture|degenerate|synthetic",
  "non-numeric argument",
  "LPP|max\\.lik",
  "baf\\.model\\.fit",
  "empty likelihood|no (informative )?(baf|likelihood)",
  "NA/NaN/Inf|missing value",
  "subscript out of bounds"
)

fit <- tryCatch(
  sequenza.fit(seqz_data),
  error = function(err) err
)

if (inherits(fit, "error")) {
  msg <- conditionMessage(fit)
  if (fixture_fallback_allowed(fixture_fallback, fit, SEQ_FIXTURE_PATTERNS)) {
    warning("sequenza mini-fixture fallback (explicit cnv_fixture_fallback=TRUE): ",
            msg)
    out_df <- empty_segments()
    atomic_write_table(out_df, out_segment)
    write_fixture_note(fallback_note, "sequenza", msg)
  } else {
    stop("sequenza.fit failed (set cnv_fixture_fallback=true only for the ",
         "documented degenerate mini fixture): ", msg, call. = FALSE)
  }
} else {
  # r-sequenza 3.0.0's sequenza.results() signature is
  # (sequenza.extract, cp.table, sample.id, out.dir, ...) and it writes the
  # segment table + plots rather than returning it. Pass the fitted cp.table
  # and sample.id explicitly, then validate and atomically publish the
  # produced segments table.
  res_dir <- wd
  dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
  sequenza.results(seqz_data, cp.table = fit, sample.id = sample_id,
                   out.dir = res_dir)
  seg_file <- file.path(res_dir, paste0(sample_id, "_segments.txt"))
  if (!file.exists(seg_file) || file.info(seg_file)$size <= 0) {
    stop("sequenza.results did not produce a non-empty segments table: ",
         seg_file, call. = FALSE)
  }
  out_df <- utils::read.delim(seg_file, check.names = FALSE,
                              stringsAsFactors = FALSE)
  if (!is.data.frame(out_df)) {
    stop("sequenza.results segments output is not a table", call. = FALSE)
  }
  required_cols <- c("chromosome", "start.pos", "end.pos", "depth.ratio")
  missing_cols <- setdiff(required_cols, colnames(out_df))
  if (length(missing_cols)) {
    stop("sequenza.results segments missing columns: ",
         paste(missing_cols, collapse = ","), call. = FALSE)
  }
  if (nrow(out_df) > 0) {
    for (col in c("start.pos", "end.pos")) {
      if (!is.numeric(out_df[[col]]) || any(is.na(out_df[[col]]))) {
        stop("sequenza.results segments have invalid ", col, call. = FALSE)
      }
    }
    if (any(out_df$start.pos > out_df$end.pos)) {
      stop("sequenza.results segments have start.pos > end.pos", call. = FALSE)
    }
  }
  atomic_write_table(out_df, out_segment)
  clear_files(c(fallback_note, legacy_note))
}
validate_nonempty_file(out_segment, "sequenza segments")
