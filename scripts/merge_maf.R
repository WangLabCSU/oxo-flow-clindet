library(stringr)
library(data.table)
library(tools)
input_maf_dir <- snakemake@params[['dir']]
output_merge_maf <- snakemake@output[['maf']]
output_filter_merge_maf <- snakemake@output[['filter_maf']]

sample_name <- paste0(file_path_sans_ext(basename(output_merge_maf)),'_T')

callers_vcf <- snakemake@input[['maf1']]
callers_vcf <- callers_vcf[!str_detect(callers_vcf,'strelkasomatic.vcf.maf')]

final <- NULL
input_columns <- character(0)
index_name <- c("Chromosome", "Start_Position", "End_Position", "Reference_Allele", "Tumor_Seq_Allele2")
# Columns the merge implementation reads (including the secondary/supporting
# ones used by the annotation filters). Validate every input header before
# filtering so an incomplete non-empty MAF cannot silently become a "zero
# variant" file (str_detect/filter on a missing column returns length 0 and
# sum(fil1 | fil2) == 0 used to skip the caller).
required_merge_columns <- c(
  "Chromosome", "Start_Position", "End_Position", "Reference_Allele",
  "Tumor_Seq_Allele2", "Variant_Type", "Variant_Classification",
  "all_effects", "FILTER", "AF", "t_depth", "t_alt_count", "n_depth",
  "n_alt_count"
)
final.tmp <- NULL
for(caller_file in callers_vcf) {
  caller <- file_path_sans_ext(file_path_sans_ext(basename(caller_file)))
  # vcf2maf writes a leading "#version 2.4" metadata line before the column
  # header. The headerless-parsed file otherwise yields a one-column frame and
  # silently drops every caller (live VEP failure). Skip only leading comment
  # lines so the real header is read; empty/headerless inputs fail closed.
  leading_lines <- readLines(caller_file, n = 1000L, warn = FALSE)
  if (length(leading_lines) == 0L) {
    stop("merge_maf.R: input MAF is empty: ", caller_file)
  }
  is_comment <- grepl("^#", leading_lines)
  first_data_line <- which(!is_comment)[1L]
  if (is.na(first_data_line)) {
    stop("merge_maf.R: input MAF has no column header: ", caller_file)
  }
  skip_lines <- first_data_line - 1L
  dat <- data.table::fread(caller_file, data.table = FALSE, skip = skip_lines)
  input_columns <- union(input_columns, colnames(dat))
  if ("Fusion" %in% colnames(dat)) {
    dat <- dat[,-which(colnames(dat) %in% c("Fusion", "Method", "Frame", "CONSENSUS"))]
  }
  if (caller == "Lofreq") {
    i <- ncol(dat) - 1
    i2 <- ncol(dat)
    dat$t_depth <- dat[,i]
    dat$t_ref_count <- round(dat[,i] * (1 - dat[,i2]))
    dat$t_alt_count <- round(dat[,i] * dat[,i2], 0)
    dat <- dat[,-c(i, i2)]
  }
  
  missing_columns <- setdiff(required_merge_columns, colnames(dat))
  if (!any(c("gnomAD_AF", "gnomADe_AF") %in% colnames(dat))) {
    missing_columns <- c(missing_columns, "gnomAD_AF|gnomADe_AF")
  }
  if (length(missing_columns) > 0) {
    stop("merge_maf.R: input MAF is missing required columns (", caller_file, "): ",
         paste(missing_columns, collapse = ", "))
  }
  if (nrow(dat) == 0) next
  dat$caller <- caller
  dat$t_vaf <- as.numeric(dat$t_alt_count) / as.numeric(dat$t_depth)
  dat$n_vaf <- as.numeric(dat$n_alt_count) / as.numeric(dat$n_depth)
  
  # fil1 <- !dat$Variant_Classification %in% c("3'UTR", "3'Flank", "5'Flank", "Intron",
  #                                            "Silent", "5'UTR", "RNA", "IGR",
  #                                            "Splice_Region", "Translation_Start_Site", "Targeted_Region")
  # fil2 <- str_detect(dat$all_effects, "missense_variant|stop|splice|inframe|frameshift")
  # "3'UTR", "3'Flank", "5'Flank", "Intron",
  #                                            "5'UTR", "RNA", "IGR", 
  fil1 <- !dat$Variant_Classification %in% c("Targeted_Region","Intron")
  fil2 <- str_detect(dat$all_effects, "missense_variant|stop|splice|inframe|frameshift|synonymous")
  fil2[is.na(fil2)] <- FALSE
  if (sum(fil1 | fil2) == 0) next ## PASS when did not call any exome variants
  dat <- dat[fil1 | fil2,]
  # dat <- dat[is.na(dat$gnomAD_AF) | dat$gnomAD_AF <= 0.1,]
  if (is.null(dat$gnomAD_AF) & !(is.null(dat$gnomADe_AF))){
    # VEP version 114 change gnomAD_AF to gnomADe_AF
    dat <- dat[is.na(dat$gnomADe_AF) | dat$gnomADe_AF <= 0.1,]
  } else {
    dat <- dat[is.na(dat$gnomAD_AF) | dat$gnomAD_AF <= 0.1,]
  }
  dat <- dat[is.na(dat$AF) | dat$AF <= 0.1,]
  dat$FILTER <- paste0(caller,":",dat$FILTER,"|")
  final.tmp <- rbind(final.tmp, dat)
  final.tmp <- final.tmp[order(final.tmp[, index_name[1]], final.tmp[, index_name[2]], final.tmp[, index_name[3]],
                               final.tmp[, index_name[4]], final.tmp[, index_name[5]]),]
  idx <- which(duplicated(final.tmp[,index_name]))
  for (i in idx) {
    if (!str_detect(final.tmp[i, "caller"], final.tmp[i - 1, "caller"]))
      final.tmp[i - 1, "caller"] <- paste0(c(final.tmp[i - 1, "caller"], final.tmp[i, "caller"]), collapse = ",")
      final.tmp[i - 1, "FILTER"] <- paste0(c(final.tmp[i - 1, "FILTER"], final.tmp[i, "FILTER"]), collapse = "")
    if (is.na(final.tmp[i, "t_vaf"]) || final.tmp[i, "t_vaf"] == "") {
      next
    }
    if (is.na(final.tmp[i-1,"t_vaf"]) || final.tmp[i-1,"t_vaf"] == "" || final.tmp[i,"t_vaf"] > final.tmp[i - 1, "t_vaf"])  {
      final.tmp[i, "caller"] <- final.tmp[i - 1, "caller"]
      final.tmp[i, "FILTER"] <- final.tmp[i - 1, "FILTER"]
      final.tmp[i -1,] <- final.tmp[i, ] 
    }
  }
  final.tmp <- final.tmp[!duplicated(final.tmp[,index_name]),]
  final.tmp$Tumor_Sample_Barcode <- sample_name
}
if (is.null(final.tmp) || nrow(final.tmp) == 0L) {
  # Legitimate zero-variant cohort: every caller MAF was header-only (or all
  # rows were filtered out). Publish a header-only merged MAF using the union
  # of the input headers plus the derived merge columns, instead of crashing
  # on NULL/invalid fwrite input. Downstream flag/split/report rules handle a
  # zero-row MAF explicitly.
  missing_columns <- setdiff(required_merge_columns, input_columns)
  if (!any(c("gnomAD_AF", "gnomADe_AF") %in% input_columns)) {
    missing_columns <- c(missing_columns, "gnomAD_AF|gnomADe_AF")
  }
  if (length(missing_columns) > 0) {
    stop("merge_maf.R: zero-variant input MAFs are missing required columns: ",
         paste(missing_columns, collapse = ", "))
  }
  cols <- unique(c(input_columns, "caller", "FILTER", "t_vaf", "n_vaf",
                   "Tumor_Sample_Barcode"))
  final.tmp <- as.data.frame(
    setNames(lapply(cols, function(x) character(0)), cols),
    stringsAsFactors = FALSE, check.names = FALSE
  )
  dir.create(dirname(output_merge_maf), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(final.tmp, output_merge_maf, sep = "\t",
                     row.names = FALSE, quote = FALSE)
  quit(save = "no", status = 0)
}
vaf <- final.tmp$t_vaf
vaf2 <- final.tmp$n_vaf
fil1 <- vaf >= 0.01 | is.na(vaf)
final.tmp <- final.tmp[fil1,]
final.tmp <- final.tmp[!is.na(final.tmp$Chromosome),]
chr <- final.tmp$Chromosome
start <- final.tmp$Start_Position
end <- final.tmp$End_Position
ref <- final.tmp$Reference_Allele
alt <- final.tmp$Tumor_Seq_Allele2

data.table::fwrite(final.tmp,output_merge_maf, sep = "\t", row.names = FALSE, quote = FALSE)

