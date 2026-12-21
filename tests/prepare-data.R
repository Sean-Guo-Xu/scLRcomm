library(scLRcomm)

# R1 and L2 each occur twice across the three ligand-receptor pairs.
counts <- matrix(c(2L, 0L, 1L, 0L, 7L,
                   0L, 1L, 2L, 1L, 16L,
                   0L, 0L, 0L, 0L, 30L), nrow = 5L,
                 dimnames = list(c("L1", "L2", "R1", "R2", "other"), c("a", "b", "c")))
pairs <- data.frame(sendor = c("L1", "L2", "L2"), receptor = c("R1", "R1", "R2"))
libsize <- c(10L, 20L, 30L)
celltype <- c("A", "B", "B")
batch <- c("X", "Y", "X")
group <- c(8L, 8L, 2L)
expect_error <- function(expr, pattern) {
  err <- tryCatch(expr, error = identity)
  stopifnot(inherits(err, "error"), grepl(pattern, conditionMessage(err), fixed = TRUE))
}
joint <- rep("joint", nrow(pairs))
full <- scLRcomm:::prepare_data(pairs, counts, libsize, celltype, group = joint)[["joint"]]
panel <- Matrix::Matrix(counts[1:4, , drop = FALSE], sparse = TRUE)
prepared <- scLRcomm:::prepare_data(pairs, panel, libsize, celltype, group = joint)[["joint"]]
p <- prepared$prep
stopifnot(inherits(prepared, "scLRcomm"), identical(p$y, t(counts[1:4, ])),
          identical(p$size_factor, c(0.5, 1, 1.5)), identical(p$component, rep(1L, 4L)),
          isTRUE(all.equal(full$prep, p)), identical(p$type_levels, c("A", "B")),
          p$H == 1L, all(p$batch == 1L), is.null(p$cells$group),
          identical(p$cells$nCount_RNA, c(10, 20, 30)),
          identical(p$pairs$ligand, pairs$sendor), identical(p$pairs$receptor, pairs$receptor))

# By default, two pairs sharing a receptor give two independent all-cell fits.
separate <- scLRcomm:::prepare_data(pairs[1:2, ], panel, libsize, celltype)
stopifnot(identical(names(separate), c("L1 -> R1", "L2 -> R1")))
for (i in seq_along(separate)) {
  part <- separate[[i]]$prep
  stopifnot(part$P == 1L, identical(part$genes, c(pairs$sendor[i], pairs$receptor[i])),
            identical(part$y, t(counts[part$genes, ])), identical(part$cells, p$cells))
}
singleton <- scLRcomm:::prepare_data(pairs[2L, , drop = FALSE], panel, libsize, celltype)
stopifnot(identical(names(singleton), "L2 -> R1"), inherits(singleton[[1L]], "scLRcomm"))

# Named cell inputs align independently. Group IDs always follow pair row order.
aligned <- scLRcomm:::prepare_data(pairs, panel, libsize, celltype, batch, group)
# A new ADVI worker receives sparse counts without running prepare_count_input().
jobs <- scLRcomm:::prepare_data(pairs, panel, libsize, celltype, batch, group, FUN = identity)
worker <- parallel::makePSOCKcluster(1L)
remote <- tryCatch({
  parallel::clusterCall(worker, ".libPaths", .libPaths())
  parallel::clusterEvalQ(worker, { loadNamespace("scLRcomm"); NULL })
  parallel::parLapply(worker, jobs, scLRcomm:::prepare_job)
}, finally = parallel::stopCluster(worker))
stopifnot(identical(remote, aligned))
broken <- jobs[[1L]]
broken$pairs$receptor[1L] <- "absent"
expect_error(scLRcomm:::prepare_job(broken), "missing from the group's count matrix")
rownames(broken$counts) <- NULL
expect_error(scLRcomm:::prepare_job(broken), "counts row names")

reordered <- scLRcomm:::prepare_data(pairs, panel, libsize = c(c = 30, a = 10, b = 20),
                                     celltype = c(b = "B", a = "A", c = "B"),
                                     batch = c(c = "X", b = "Y", a = "X"),
                                     group = c(c = 8, a = 8, b = 2))
stopifnot(identical(names(aligned), c("8", "2")), identical(names(aligned), names(reordered)))
for (key in names(aligned)) {
  sel <- group == as.integer(key)
  genes <- unique(c(pairs$sendor[sel], pairs$receptor[sel]))
  part <- aligned[[key]]$prep
  stopifnot(inherits(aligned[[key]], "scLRcomm"),
            identical(part, reordered[[key]]$prep),
            identical(part$pairs$ligand, pairs$sendor[sel]),
            identical(part$pairs$receptor, pairs$receptor[sel]),
            identical(part$genes, genes), identical(part$y, t(counts[genes, ])),
            identical(part$cells$cell_id, colnames(panel)), is.null(part$cells$group),
            identical(part$cells$type, celltype), identical(part$cells$batch, batch),
            part$K == length(unique(celltype)), part$H == length(unique(batch)),
            part$reference_depth == median(libsize),
            identical(part$size_factor, libsize / median(libsize)))
}
labels <- factor(c("netB", "netA", "netB"), levels = c("netA", "netB", "unused"))
by_label <- scLRcomm:::prepare_data(pairs, panel, libsize, celltype, group = labels)
stopifnot(identical(names(by_label), c("netB", "netA")),
          identical(by_label$netB$prep$pairs$receptor, c("R1", "R2")),
          identical(by_label$netA$prep$genes, c("L2", "R1")))
by_string <- scLRcomm:::prepare_data(pairs, panel, libsize, celltype, group = c("007", "\u5bf9\u7167", "007"))
stopifnot(identical(names(by_string), c("007", "\u5bf9\u7167")),
          identical(by_string[["007"]]$prep$y, by_label$netB$prep$y),
          identical(by_string[["\u5bf9\u7167"]]$prep$y, by_label$netA$prep$y))
numeric_labels <- scLRcomm:::prepare_data(pairs, panel, libsize, celltype, group = c("007", "7", "007"))
stopifnot(identical(names(numeric_labels), c("007", "7")))
single <- scLRcomm:::prepare_data(pairs, panel, libsize, celltype, group = rep(4L, 3))
stopifnot(identical(names(single), "4"), identical(single[["4"]]$prep$y, p$y))

args <- formals(fit_communication)
stopifnot(identical(names(args)[1:6], c("pairs", "counts", "libsize", "celltype", "batch", "group")),
          identical(args$libsize, quote(expr = )), identical(args$celltype, quote(expr = )),
          identical(args$batch, NULL), identical(args$group, NULL),
          !any(c("cell_pairs", "min_cells", "cell_info", "pair_group") %in% names(args)))
expect_error(fit_communication(pairs, counts, celltype = celltype), "libsize")
expect_error(fit_communication(pairs, counts, libsize), "celltype")
expect_error(fit_communication(pairs, counts, NULL, celltype), "libsize")
expect_error(fit_communication(pairs, counts, libsize, NULL), "celltype")

# Two pairs, three cells. Even a length-one batch must not be recycled.
inputs <- list(pairs = pairs[1:2, ], counts = panel, libsize = libsize,
               celltype = celltype, batch = batch, group = group[1:2])
for (field in c("libsize", "celltype", "batch")) {
  v <- inputs[[field]]
  for (bad in list(v[0], v[1], v[-1], c(v, v[1]), matrix(v), as.list(v),
                   setNames(v, c("a", "b", "unknown")), setNames(v, c("a", "b", "b")),
                   setNames(v, c("a", "b", "")), replace(v, 1L, NA))) {
    invalid <- inputs
    invalid[[field]] <- bad
    expect_error(do.call(fit_communication, invalid), field)
  }
}
for (bad in list(integer(0), 8L, group, matrix(1:2), list(1, 2), c(1, NA_integer_),
                 c(1, 1.5), c(1, Inf), rep(TRUE, 2L),
                 c("A", NA), c("A", ""), c("A", " \t"), c("A", "\u3000"),
                 factor(c("A", NA)), factor(c("A", " ")))) {
  expect_error(fit_communication(pairs[1:2, ], panel, libsize, celltype, group = bad), "group")
}
expect_error(fit_communication(pairs, panel, libsize, c("A", "", "B")), "celltype")
expect_error(fit_communication(pairs, panel, libsize, celltype, batch = c("X", "Y", " ")), "batch")
for (bad in list(pairs[2:1], pairs[1], transform(pairs, group = 1L), as.matrix(pairs),
                 setNames(pairs, c("ligand", "receptor")), setNames(pairs, c("sender", "receptor")))) {
  expect_error(fit_communication(bad, panel, libsize, celltype), "pairs")
}
for (bad in list(0, -1, NA, Inf, 31.5, "30")) {
  expect_error(fit_communication(pairs, panel, replace(libsize, 1L, bad), celltype), "libsize")
}
expect_error(fit_communication(pairs, counts, libsize - 1L, celltype), "column sum")

# Match both endpoints first, retaining a zero row and a one-cell gene.
# A missing partner cannot introduce a false role conflict.
edges <- data.frame(sendor = c("absent", "L1", "R2", "L2"),
                    receptor = c("R1", "R2", "absent", "R1"))
counts["R2", ] <- 0L
matched <- scLRcomm:::prepare_data(edges, counts, libsize, celltype,
                                   group = rep("joint", nrow(edges)))[["joint"]]$prep
stopifnot(matched$P == 2L, matched$G == 4L, matched$N == 3L, matched$C == 2L,
          identical(matched$genes, c("L1", "L2", "R2", "R1")),
          identical(matched$size_factor, p$size_factor),
          identical(matched$y, t(counts[matched$genes, ])))
# Labels refer to input rows before filtering. A missing group drops out.
rownames(edges) <- c("missing1", "pathA", "missing2", "pathB")
kept <- scLRcomm:::prepare_data(edges, counts, libsize, celltype)
grouped <- scLRcomm:::prepare_data(edges, counts, libsize, celltype, group = c("skip", "A", "A", "B"))
stopifnot(identical(names(kept), c("pathA", "pathB")), identical(names(grouped), c("A", "B")),
          identical(grouped$A$prep$genes, c("L1", "R2")), identical(grouped$B$prep$genes, c("L2", "R1")),
          grouped$A$prep$N == ncol(counts), grouped$B$prep$N == ncol(counts))
expect_error(scLRcomm:::prepare_data(edges, counts, libsize, celltype, group = c("A", "B")), "group")
expect_error(fit_communication(edges[c(1, 3), ], counts, libsize, celltype), "No complete")
expect_error(fit_communication(data.frame(sendor = "L1", receptor = "L1"), counts,
                               libsize, celltype), "both")
