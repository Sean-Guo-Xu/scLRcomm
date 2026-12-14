library(scLRcomm)

# R1 and L2 each occur twice across the three ligand-receptor pairs.
counts <- matrix(c(2L, 0L, 1L, 0L, 7L,
                   0L, 1L, 2L, 1L, 16L,
                   0L, 0L, 0L, 0L, 30L), nrow = 5L,
                 dimnames = list(c("L1", "L2", "R1", "R2", "other"), c("a", "b", "c")))
pairs <- data.frame(ligand = c("L1", "L2", "L2"), receptor = c("R1", "R1", "R2"))
info <- data.frame(cell_type = c("B", "A", "B"), row.names = c("c", "a", "b"))
expect_error <- function(expr, pattern) {
  err <- tryCatch(expr, error = identity)
  stopifnot(inherits(err, "error"), grepl(pattern, conditionMessage(err), fixed = TRUE))
}
expect_error(fit_communication(pairs, counts, info), "library_size")
info$library_size <- c(30L, 10L, 20L)
full <- scLRcomm:::prepare_data(pairs, counts, info)
panel <- Matrix::Matrix(counts[1:4, , drop = FALSE], sparse = TRUE)
prepared <- scLRcomm:::prepare_data(pairs, panel, info)
p <- prepared$prep
stopifnot(inherits(prepared, "scLRcomm"), identical(p$y, t(counts[1:4, ])),
          identical(p$size_factor, c(0.5, 1, 1.5)), identical(p$component, rep(1L, 4L)),
          isTRUE(all.equal(full$prep, p)), identical(p$type_levels, c("A", "B")),
          identical(names(formals(fit_communication))[1:3], c("pairs", "counts", "cell_info")),
          !any(c("cell_pairs", "min_cells") %in% names(formals(fit_communication))),
          !"min_cells" %in% names(formals(fit_communication_batch)))

# Both spellings carry the same unfiltered depth, even for an all-zero cell.
alias <- info
names(alias)[2L] <- "libsize"
both <- transform(info, libsize = as.numeric(library_size))
stopifnot(identical(scLRcomm:::prepare_data(pairs, panel, alias), prepared),
          identical(scLRcomm:::prepare_data(pairs, panel, both), prepared),
          identical(p$cells$nCount_RNA, c(10, 20, 30)))
expect_error(fit_communication(pairs, panel, info["cell_type"]), "library_size")
expect_error(fit_communication(pairs, panel, transform(both, libsize = libsize + 1)), "disagree")
for (bad in list(0, -1, NA, Inf, 31.5, "30")) {
  invalid <- alias
  invalid$libsize[1L] <- bad
  expect_error(fit_communication(pairs, panel, invalid), "libsize")
}
expect_error(fit_communication(pairs, counts, transform(info, library_size = library_size - 1)),
             "column sum")

# Match both endpoints first, retaining a zero row and a one-cell gene.
# A missing partner cannot introduce a false role conflict.
edges <- data.frame(ligand = c("absent", "L1", "R2", "L2"),
                    receptor = c("R1", "R2", "absent", "R1"))
counts["R2", ] <- 0L
matched <- scLRcomm:::prepare_data(edges, counts, info)$prep
stopifnot(matched$P == 2L, matched$G == 4L, matched$N == 3L, matched$C == 2L,
          identical(matched$genes, c("L1", "L2", "R2", "R1")),
          identical(matched$size_factor, p$size_factor),
          identical(matched$y, t(counts[matched$genes, ])))
expect_error(fit_communication(edges[c(1, 3), ], counts, info), "No complete")
expect_error(fit_communication(data.frame(ligand = "L1", receptor = "L1"), counts, info), "both")
