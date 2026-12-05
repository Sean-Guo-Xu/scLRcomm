# Rscript data-raw/build_fly_groups.R V2A.rda receptor_families.tsv data/fly_lr_pairs.R [audit.tsv]
# Uses only the public FlyPhoneDB2 snapshot and a receptor/family/source table.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(3L, 4L)) {
  stop("Supply the archive, family TSV, output .R dataset, and optionally an audit TSV.", call. = FALSE)
}
expected_md5 <- "be6b6ed522dcffc95a57ddb088d494df"
if (!identical(unname(tools::md5sum(args[1L])), expected_md5)) stop("Unexpected FlyPhoneDB2 archive.")
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script)), "..", "R", "database.R"), local = TRUE)
snapshot <- new.env(parent = emptyenv())
load(args[1L], envir = snapshot)
records <- snapshot$V2A
pairs <- flyphone_pairs(records)
families <- utils::read.delim(args[2L], colClasses = "character", check.names = FALSE,
                             na.strings = "", stringsAsFactors = FALSE)
stopifnot(all(c("receptor", "family", "source") %in% names(families)),
          !anyNA(families[c("receptor", "family", "source")]),
          !anyDuplicated(families$receptor), all(nzchar(families$source)),
          all(grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$", families$family)),
          !any(grepl("__part[0-9]+$", families$family)))

ordered_unique <- function(x) sort(unique(x), method = "radix")
consensus <- function(x) {
  values <- unique(x)
  if (length(values) == 1L) values[[1L]] else NA_character_
}

# Receptors with the exact same non-self ligand set form one indivisible block.
# Radix order of the first receptor fixes baseline IDs across locales and runs.
eligible <- which(pairs$ligand != pairs$receptor)
receptors <- ordered_unique(pairs$receptor[eligible])
ligand_sets <- split(pairs$ligand[eligible], factor(pairs$receptor[eligible], levels = receptors))
stopifnot(!any(grepl("|", pairs$ligand, fixed = TRUE)))
keys <- vapply(ligand_sets, function(x) paste(ordered_unique(x), collapse = "|"), character(1))
base_ids <- sprintf("set_%03d", seq_along(unique(keys)))
receptor_block <- setNames(base_ids[match(keys, unique(keys))], receptors)
blocks <- split(eligible, factor(receptor_block[pairs$receptor[eligible]], levels = base_ids))
block_ligands <- lapply(blocks, function(i) ordered_unique(pairs$ligand[i]))
block_receptors <- lapply(blocks, function(i) ordered_unique(pairs$receptor[i]))
stopifnot(nrow(pairs) == 1798L, length(eligible) == 1754L, length(blocks) == 358L)

# Preserve every named annotation on duplicate records before taking a consensus.
# An absent or multiply annotated receptor cannot establish a shared pathway.
path <- tolower(trimws(as.character(records$Pathway_receptor)))
path <- sub(" signaling pathway$", "", path)
path <- gsub("[^a-z0-9]+", "_", path)
named <- !is.na(path) & nzchar(path) & path != "other"
receptor_names <- trimws(as.character(records$Gene_receptor))
path_by_receptor <- vapply(split(path[named], receptor_names[named]), consensus, character(1))
family_by_receptor <- setNames(families$family, families$receptor)
source_by_receptor <- setNames(families$source, families$receptor)
family <- vapply(block_receptors, function(x) consensus(unname(family_by_receptor[x])), character(1))
pathway <- vapply(block_receptors, function(x) consensus(unname(path_by_receptor[x])), character(1))
basis <- ifelse(!is.na(family), "receptor_family",
                ifelse(!is.na(pathway), "receptor_pathway", "ligand_neighborhood"))
annotation <- ifelse(!is.na(family), family, pathway)
candidate <- ifelse(basis == "receptor_family", paste0("family_", family),
                    ifelse(basis == "receptor_pathway", paste0("pathway_", pathway), base_ids))

# First-fit packing of intact blocks within a single annotation. No gene in a
# bin can be used in both roles, even when it has two roles elsewhere in the DB.
group <- candidate
for (label in unique(candidate[duplicated(candidate)])) {
  members <- which(candidate == label)
  bins <- list()
  assigned <- integer(length(members))
  for (j in seq_along(members)) {
    i <- members[j]
    left <- block_ligands[[i]]
    right <- block_receptors[[i]]
    fits <- vapply(bins, function(bin) {
      !any(left %in% bin$right) && !any(right %in% bin$left)
    }, logical(1))
    if (any(fits)) {
      slot <- which(fits)[1L]
      bins[[slot]] <- list(left = union(bins[[slot]]$left, left),
                           right = union(bins[[slot]]$right, right))
    } else {
      slot <- length(bins) + 1L
      bins[[slot]] <- list(left = left, right = right)
    }
    assigned[j] <- slot
  }
  if (length(bins) > 1L) group[members] <- sprintf("%s__part%02d", label, assigned)
}

pairs$group <- rep(NA_character_, nrow(pairs))
pairs$group[eligible] <- unname(setNames(group, base_ids)[receptor_block[pairs$receptor[eligible]]])
by_group <- split(eligible, pairs$group[eligible])
stopifnot(!anyDuplicated(pairs[c("ligand", "receptor")]),
          identical(which(!is.na(pairs$group)), eligible),
          all(vapply(by_group, function(i) !any(pairs$ligand[i] %in% pairs$receptor[i]), logical(1))))

write_dataset <- function(tab, path) {
  # A plain package data/*.tab file is automatically imported by R with
  # factor columns. Embed the public TSV in a data script to keep symbols
  # and group IDs character, including when called via data().
  values <- unlist(tab, use.names = FALSE)
  values <- values[!is.na(values)]
  stopifnot(!any(values %in% c("", "NA")),
            !any(grepl('[\t\r\n"]', values)), !any(grepl("\\", values, fixed = TRUE)))
  rows <- paste(tab$ligand, tab$receptor, tab$group, sep = "\t")
  lines <- c("# Generated from public FlyPhoneDB2 records by data-raw/build_fly_groups.R.",
             'fly_lr_pairs <- utils::read.delim(text = "ligand\treceptor\tgroup', rows)
  lines[length(lines)] <- paste0(lines[length(lines)],
                                 '", quote = "", colClasses = "character", stringsAsFactors = FALSE)')
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  con <- file(path, open = "wb")
  on.exit(close(con))
  writeLines(lines, con, useBytes = TRUE)
}
write_dataset(pairs, args[3L])
roundtrip <- new.env(parent = baseenv())
sys.source(args[3L], envir = roundtrip)
stopifnot(identical(roundtrip$fly_lr_pairs, pairs))

if (length(args) == 4L) {
  pathway_source <- paste0("https://github.com/FullStackGoogler/FlyPhoneDB2/blob/",
                           "49649b64a8351ecdf4ec0aa3947eb078927619cc/data/V2A.rda")
  evidence <- vapply(seq_along(blocks), function(i) {
    if (basis[i] == "receptor_family") {
      return(paste(ordered_unique(unname(source_by_receptor[block_receptors[[i]]])), collapse = ";"))
    }
    if (basis[i] == "receptor_pathway") pathway_source else NA_character_
  }, character(1))
  audit <- data.frame(base_group = base_ids, group = unname(group), basis = unname(basis),
                      annotation = unname(annotation), source = evidence,
                      receptors = vapply(block_receptors, paste, character(1), collapse = "|"),
                      n_receptors = lengths(block_receptors), n_pairs = lengths(blocks),
                      stringsAsFactors = FALSE)
  audit$n_blocks_in_group <- as.integer(table(group)[audit$group])
  dir.create(dirname(args[4L]), showWarnings = FALSE, recursive = TRUE)
  con <- file(args[4L], open = "wb")
  tryCatch(utils::write.table(audit, con, sep = "\t", eol = "\n", quote = TRUE,
                             qmethod = "double", row.names = FALSE, na = "NA"),
           finally = close(con))
}
message(sprintf("%d directed pairs, %d baseline groups, %d final groups, %d self-pairs with group NA.",
                nrow(pairs), length(blocks), length(by_group), sum(is.na(pairs$group))))
message("Output MD5: ", unname(tools::md5sum(args[3L])))
