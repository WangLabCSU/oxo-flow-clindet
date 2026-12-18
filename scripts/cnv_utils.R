# Shared fail-closed helpers for the CNV R wrappers (ASCAT, Sequenza,
# ExomeDepth). Base R only so the helpers can be unit-tested without the
# heavy Bioconductor/ASCAT packages.

parse_cnv_bool <- function(value, name) {
  if (is.logical(value) && length(value) == 1 && !is.na(value)) {
    return(value)
  }
  if (is.character(value) && length(value) == 1) {
    v <- tolower(trimws(value))
    if (v %in% c("true", "t", "1", "yes")) return(TRUE)
    if (v %in% c("false", "f", "0", "no")) return(FALSE)
  }
  if (is.numeric(value) && length(value) == 1 && !is.na(value) &&
      value %in% c(0, 1)) {
    return(as.logical(value))
  }
  stop("invalid boolean for ", name, ": ", paste(value, collapse = ","),
       call. = FALSE)
}

clear_files <- function(paths) {
  for (p in paths) {
    if (!is.null(p) && nzchar(p) && file.exists(p)) {
      unlink(p, force = TRUE)
    }
  }
  invisible(TRUE)
}

matches_fixture_error <- function(message, patterns) {
  if (is.null(message) || !length(message)) return(FALSE)
  msg <- paste(message, collapse = " ")
  any(vapply(patterns, function(p) grepl(p, msg, ignore.case = TRUE, perl = TRUE),
             logical(1)))
}

# Decide whether an error may take the explicit fixture-fallback path.
# Returns TRUE only when the user opted in (fixture_fallback=TRUE) AND the
# message matches one of the documented degenerate-fixture signatures.
fixture_fallback_allowed <- function(flag, err, patterns) {
  allowed <- parse_cnv_bool(flag, "fixture_fallback")
  if (!isTRUE(allowed)) return(FALSE)
  msg <- if (inherits(err, "error")) conditionMessage(err) else as.character(err)
  matches_fixture_error(msg, patterns)
}

fixture_error_message <- function(err) {
  if (inherits(err, "error")) conditionMessage(err) else as.character(err)
}

atomic_write_lines <- function(lines, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = paste0(".", basename(path), "."),
                  tmpdir = dirname(path))
  on.exit(unlink(tmp, force = TRUE), add = TRUE)
  writeLines(lines, con = tmp, useBytes = TRUE)
  if (!file.exists(tmp) || file.info(tmp)$size <= 0) {
    stop("failed to write non-empty file: ", path, call. = FALSE)
  }
  if (!file.rename(tmp, path)) {
    stop("failed to atomically publish: ", path, call. = FALSE)
  }
  invisible(TRUE)
}

write_fixture_note <- function(note_path, tool, message, extra = character()) {
  lines <- c(
    paste0("tool=", tool),
    "status=fixture_fallback",
    paste0("error=", gsub("[\r\n]+", " ", fixture_error_message(message)))
  )
  if (length(extra)) lines <- c(lines, extra)
  atomic_write_lines(lines, note_path)
}

remove_fixture_note <- function(note_path) {
  clear_files(note_path)
}

atomic_write_table <- function(df, path, sep = "\t", quote = FALSE) {
  if (!is.data.frame(df)) {
    stop("refusing to write non-data.frame output: ", path, call. = FALSE)
  }
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = paste0(".", basename(path), "."),
                  tmpdir = dirname(path))
  on.exit(unlink(tmp, force = TRUE), add = TRUE)
  utils::write.table(df, file = tmp, sep = sep, quote = quote,
                     row.names = FALSE, col.names = TRUE, na = "NA")
  if (!file.exists(tmp) || file.info(tmp)$size <= 0) {
    stop("failed to write non-empty table: ", path, call. = FALSE)
  }
  if (!file.rename(tmp, path)) {
    stop("failed to atomically publish table: ", path, call. = FALSE)
  }
  invisible(TRUE)
}

atomic_save_rds <- function(object, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = paste0(".", basename(path), "."),
                  tmpdir = dirname(path))
  on.exit(unlink(tmp, force = TRUE), add = TRUE)
  saveRDS(object, file = tmp)
  if (!file.exists(tmp) || file.info(tmp)$size <= 0) {
    stop("failed to write non-empty RDS: ", path, call. = FALSE)
  }
  if (!file.rename(tmp, path)) {
    stop("failed to atomically publish RDS: ", path, call. = FALSE)
  }
  invisible(TRUE)
}

atomic_save_rdata <- function(env, names, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = paste0(".", basename(path), "."),
                  tmpdir = dirname(path))
  on.exit(unlink(tmp, force = TRUE), add = TRUE)
  save(list = names, envir = env, file = tmp)
  if (!file.exists(tmp) || file.info(tmp)$size <= 0) {
    stop("failed to write non-empty rdata: ", path, call. = FALSE)
  }
  if (!file.rename(tmp, path)) {
    stop("failed to atomically publish rdata: ", path, call. = FALSE)
  }
  invisible(TRUE)
}

validate_nonempty_file <- function(path, label) {
  if (!file.exists(path) || file.info(path)$size <= 0) {
    stop(label, " is missing or empty: ", path, call. = FALSE)
  }
  invisible(TRUE)
}

validate_finite_scalar <- function(value, label) {
  if (length(value) != 1 || !is.numeric(value) || !is.finite(value)) {
    stop("invalid ", label, ": expected one finite numeric value, got ",
         paste(value, collapse = ","), call. = FALSE)
  }
  invisible(TRUE)
}
