source("scripts/cnv_utils.R")

library(R.utils)

input_rdata <- getAbsolutePath(snakemake@input[['rdata']])
output_tsv <- getAbsolutePath(snakemake@output[['tsv']])

fallback_note <- paste0(input_rdata, ".fixture_fallback")
output_note <- paste0(output_tsv, ".fixture_fallback")
clear_files(c(output_tsv, output_note))

env <- new.env(parent = emptyenv())
load(input_rdata, envir = env)
if (!exists("ascat.bc", envir = env, inherits = FALSE)) {
  stop("ASCAT rdata lacks ascat.bc object: ", input_rdata, call. = FALSE)
}
ascat.bc <- get("ascat.bc", envir = env, inherits = FALSE)
if (is.null(ascat.bc)) {
  # Only an explicitly documented fixture fallback may carry a NULL result.
  if (!file.exists(fallback_note)) {
    stop("ASCAT rdata has NULL ascat.bc without a fixture-fallback provenance note: ",
         input_rdata, call. = FALSE)
  }
  note_lines <- readLines(fallback_note, warn = FALSE)
  if (!any(grepl("^status=fixture_fallback$", note_lines))) {
    stop("ASCAT rdata fixture-fallback note lacks status marker: ",
         fallback_note, call. = FALSE)
  }
  warning("ASCAT output is an explicit fixture fallback (NULL result)")
  pp_df <- data.frame(ploidy = NA_real_, purity = NA_real_,
                      goodnessOfFit = NA_real_)
  atomic_write_table(pp_df, output_tsv)
  atomic_write_lines(note_lines, output_note)
  validate_nonempty_file(output_tsv, "ASCAT purity/ploidy tsv")
  quit(save = "no", status = 0)
}

if (!exists("ascat.output", envir = env, inherits = FALSE)) {
  stop("ASCAT rdata lacks ascat.output object: ", input_rdata, call. = FALSE)
}
ascat.output <- get("ascat.output", envir = env, inherits = FALSE)
if (!is.list(ascat.output)) {
  stop("ASCAT rdata has non-list ascat.output: ", input_rdata, call. = FALSE)
}
for (key in c("ploidy", "purity", "goodnessOfFit")) {
  if (is.null(ascat.output[[key]])) {
    stop("ASCAT output lacks ", key, ": ", input_rdata, call. = FALSE)
  }
  validate_finite_scalar(ascat.output[[key]], paste0("ASCAT ", key))
}
pp_df <- data.frame(
  ploidy = ascat.output[['ploidy']],
  purity = ascat.output[['purity']],
  goodnessOfFit = ascat.output[['goodnessOfFit']]
)
atomic_write_table(pp_df, output_tsv)
validate_nonempty_file(output_tsv, "ASCAT purity/ploidy tsv")
