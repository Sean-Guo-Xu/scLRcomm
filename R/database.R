# FlyPhoneDB2's Version 2 All table, pinned so analyses can reproduce the pair list.
download_fly_lr <- function(url = paste0(
    "https://raw.githubusercontent.com/FullStackGoogler/FlyPhoneDB2/",
    "49649b64a8351ecdf4ec0aa3947eb078927619cc/data/V2A.rda")) {
  archive <- tempfile(fileext = ".rda")
  on.exit(unlink(archive), add = TRUE)
  status <- utils::download.file(url, archive, mode = "wb", quiet = TRUE)
  if (status != 0L) stop("Could not download the FlyPhoneDB2 archive.", call. = FALSE)
  if (unname(tools::md5sum(archive)) != "be6b6ed522dcffc95a57ddb088d494df") {
    stop("Downloaded file does not match the expected FlyPhoneDB2 snapshot.", call. = FALSE)
  }
  db <- new.env(parent = emptyenv())
  load(archive, envir = db)
  pairs <- flyphone_pairs(db$V2A)
  utils::data("fly_lr_pairs", package = "scLRcomm", envir = db)
  annotation <- db$fly_lr_pairs
  pair_key <- function(x) paste(x$ligand, x$receptor, sep = "\t")
  index <- match(pair_key(pairs), pair_key(annotation))
  if (nrow(pairs) != nrow(annotation) || anyNA(index) || anyDuplicated(index)) {
    stop("The downloaded pairs do not match the bundled scLRcomm annotation.", call. = FALSE)
  }
  pairs$group <- annotation$group[index]
  pairs
}

flyphone_pairs <- function(records) {
  if (!is.data.frame(records) ||
      !all(c("Gene_secreted", "Gene_receptor") %in% names(records))) {
    stop("FlyPhoneDB2 must contain the Gene_secreted and Gene_receptor columns.", call. = FALSE)
  }
  pairs <- data.frame(ligand = trimws(as.character(records[["Gene_secreted"]])),
                      receptor = trimws(as.character(records[["Gene_receptor"]])),
                      stringsAsFactors = FALSE)
  keep <- !is.na(pairs$ligand) & nzchar(pairs$ligand) &
          !is.na(pairs$receptor) & nzchar(pairs$receptor) &
          pairs$ligand != pairs$receptor
  pairs <- unique(pairs[keep, , drop = FALSE])
  if (!nrow(pairs)) {
    stop("FlyPhoneDB2 contains no complete pairs with distinct ligand and receptor genes.", call. = FALSE)
  }
  rownames(pairs) <- NULL
  pairs
}
