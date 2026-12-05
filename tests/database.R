library(scLRcomm)

# Repeated evidence for one directed pair should leave a single row. A gene
# shared across pairs, self-binding, and the reverse direction remain valid.
records <- data.frame(Gene_secreted = c(" L1 ", "L1", "L1", "A", "B", "A", NA, " "),
                      Gene_receptor = c("R1", "R1", "R2 ", "B", "A", "A", "X", "X"))
expected <- data.frame(ligand = c("L1", "L1", "A", "B", "A"),
                       receptor = c("R1", "R2", "B", "A", "A"),
                       stringsAsFactors = FALSE)
stopifnot(identical(scLRcomm:::flyphone_pairs(records), expected))

pairs <- scLRcomm::fly_lr_pairs
self <- pairs$ligand == pairs$receptor
stopifnot(identical(names(pairs), c("ligand", "receptor", "group")),
          all(vapply(pairs, is.character, logical(1))), nrow(pairs) == 1798L,
          !anyDuplicated(pairs[c("ligand", "receptor")]), sum(self) == 44L,
          identical(is.na(pairs$group), self), all(nzchar(pairs$group[!self])))
groups <- split(pairs, pairs$group)
stopifnot(length(groups) == 289L, sum(vapply(groups, nrow, integer(1))) == sum(!self),
          all(vapply(groups, function(x) !length(intersect(x$ligand, x$receptor)), logical(1))))

dpr <- groups[["family_dpr"]]
dh44 <- groups[["family_dh44_receptors"]]
stopifnot(nrow(dpr) == 45L, length(unique(dpr$receptor)) == 21L,
          nrow(dh44) == 4L, setequal(dh44$receptor, c("Dh44-R1", "Dh44-R2")),
          setequal(dh44$ligand, c("Dh44", "Galphas")))
