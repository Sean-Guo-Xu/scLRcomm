library(scLRcomm)

# Preserve distinct directed pairs in source order after trimming gene names.
records <- data.frame(Gene_secreted = c(" L1 ", "L1", "L1", "A", "B", "A", NA, " "),
                      Gene_receptor = c("R1", "R1", "R2 ", "B", "A", " A ", "X", "X"))
expected <- data.frame(ligand = c("L1", "L1", "A", "B"),
                       receptor = c("R1", "R2", "B", "A"),
                       stringsAsFactors = FALSE)
stopifnot(identical(scLRcomm:::flyphone_pairs(records), expected))
self_only <- data.frame(Gene_secreted = "X", Gene_receptor = " X")
stopifnot(inherits(try(scLRcomm:::flyphone_pairs(self_only), silent = TRUE), "try-error"))

pairs <- scLRcomm::fly_lr_pairs
stopifnot(identical(names(pairs), c("ligand", "receptor", "group")),
          all(vapply(pairs, is.character, logical(1))), nrow(pairs) == 1754L,
          !anyDuplicated(pairs[c("ligand", "receptor")]), all(pairs$ligand != pairs$receptor),
          !anyNA(pairs$group), all(nzchar(pairs$group)))
groups <- split(pairs, pairs$group)
stopifnot(length(groups) == 289L, sum(vapply(groups, nrow, integer(1))) == nrow(pairs),
          all(vapply(groups, function(x) !length(intersect(x$ligand, x$receptor)), logical(1))))

dpr <- groups[["family_dpr"]]
dh44 <- groups[["family_dh44_receptors"]]
stopifnot(nrow(dpr) == 45L, length(unique(dpr$receptor)) == 21L,
          nrow(dh44) == 4L, setequal(dh44$receptor, c("Dh44-R1", "Dh44-R2")),
          setequal(dh44$ligand, c("Dh44", "Galphas")))
