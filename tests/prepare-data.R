library(scLRcomm)

# R1 and L2 each occur twice across the three ligand-receptor pairs.
counts <- matrix(c(2L, 0L, 1L, 0L, 7L,
                   0L, 1L, 2L, 1L, 16L,
                   0L, 0L, 0L, 0L, 30L), nrow = 5L,
                 dimnames = list(c("L1", "L2", "R1", "R2", "other"), c("a", "b", "c")))
pairs <- data.frame(ligand = c("L1", "L2", "L2"), receptor = c("R1", "R1", "R2"))
info <- data.frame(cell_type = c("B", "A", "B"), row.names = c("c", "a", "b"))
full <- scLRcomm:::prepare_data(pairs, counts, info)
info$library_size <- c(30L, 10L, 20L)
panel <- Matrix::Matrix(counts[1:4, , drop = FALSE], sparse = TRUE)
prepared <- scLRcomm:::prepare_data(pairs, panel, info)
p <- prepared$prep
stopifnot(inherits(prepared, "scLRcomm"), identical(p$y, t(counts[1:4, ])),
          identical(p$size_factor, c(0.5, 1, 1.5)), identical(p$component, rep(1L, 4L)),
          isTRUE(all.equal(full$prep, p)), identical(p$type_levels, c("A", "B")),
          identical(names(formals(fit_communication))[1:3], c("pairs", "counts", "cell_info")),
          !"cell_pairs" %in% names(formals(fit_communication)))
