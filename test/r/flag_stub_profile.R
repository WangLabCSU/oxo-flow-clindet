# Minimal R profile for exercising scripts/flag_mutation_maf.R's empty-bed
# branch in CI without the heavy Bioconductor/data.table environment.
library <- function(...) invisible(NULL)

fread <- function(input, ...) {
  read.delim(input, header = TRUE, check.names = FALSE,
             stringsAsFactors = FALSE, quote = "", comment.char = "")
}

fwrite <- function(x, file, sep = "\t", quote = FALSE, na = "") {
  write.table(x, file, sep = sep, quote = quote, row.names = FALSE, na = na)
}
