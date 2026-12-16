# Older cell splits can have the same labels as the new pair groups.
read_batch_results <- function(output) {
  saved <- readRDS(output)
  if (identical(saved, list())) return(saved)
  valid <- function(x) inherits(x, "scLRcomm") && is.null(x$prep$cells$group)
  ids <- names(saved)
  if (!is.list(saved) || inherits(saved, "scLRcomm") || is.null(ids) || anyNA(ids) ||
      any(!nzchar(ids)) || anyDuplicated(ids) || !all(vapply(saved, valid, logical(1)))) {
    stop("Existing output must be a flat named list of scLRcomm pair fits. ",
         "Use a new output path for legacy cell-group or nested results: ", output, call. = FALSE)
  }
  saved
}

# Stage both files in the destination directory. The CSV is a view of the
# merged RDS, so a replacement also replaces its diagnostics.
save_batch_results <- function(fits, output, csv = NULL) {
  pending <- tempfile(".scLRcomm-", tmpdir = dirname(output))
  table <- paste0(pending, ".csv")
  on.exit(unlink(c(pending, table)), add = TRUE)
  saveRDS(fits, pending)
  if (!is.null(csv)) {
    utils::write.csv(mcmc_convergence(fits), table, row.names = TRUE, fileEncoding = "UTF-8")
  }
  if (!file.rename(pending, output)) stop("Cannot save batch RDS to ", output, call. = FALSE)
  if (!is.null(csv) && !file.rename(table, csv)) {
    stop("RDS saved, but the convergence CSV could not be updated: ", csv, call. = FALSE)
  }
  invisible(NULL)
}
