# Align each named vector independently. An unnamed vector follows count columns.
cell_vector <- function(x, ids, field) {
  if (missing(x) || is.null(x) || !is.atomic(x) || !is.null(dim(x)) || length(x) != length(ids)) {
    stop(field, " must be a vector of length ncol(counts) (", length(ids), ").", call. = FALSE)
  }
  if (!is.null(names(x))) {
    check_ids(names(x), paste(field, "names"))
    index <- match(ids, names(x))
    if (anyNA(index)) stop(field, " names must match colnames(counts).", call. = FALSE)
    x <- unname(x[index])
  }
  x
}

prepare_count_input <- function(counts, libsize, celltype, batch = NULL) {
  if (!(is.matrix(counts) || inherits(counts, "Matrix")) || any(dim(counts) == 0L)) {
    stop("counts must be a nonempty gene-by-cell matrix.", call. = FALSE)
  }
  gene_ids <- rownames(counts)
  cell_ids <- colnames(counts)
  check_ids(gene_ids, "counts row names (genes)")
  check_ids(cell_ids, "counts column names (cells)")

  depth <- cell_vector(libsize, cell_ids, "libsize")
  if (!is.numeric(depth) || any(!is.finite(depth)) || any(depth <= 0 | depth != floor(depth))) {
    stop("libsize must contain positive, finite, whole UMI totals.", call. = FALSE)
  }
  type <- label_vector(cell_vector(celltype, cell_ids, "celltype"), "celltype")
  if (is.null(batch)) {
    batch <- rep("1", length(cell_ids))
  } else {
    batch <- label_vector(cell_vector(batch, cell_ids, "batch"), "batch")
  }
  cells <- data.frame(cell_id = cell_ids, type = type, batch = batch, nCount_RNA = as.numeric(depth))

  # Keep sparse matrices sparse. Canonical column storage also combines
  # duplicate coordinates in a triplet matrix before interpreting its counts.
  if (inherits(counts, "sparseMatrix")) {
    counts <- methods::as(counts, "CsparseMatrix")
    if ("x" %in% methods::slotNames(counts)) check_umi_values(counts@x)
    panel_totals <- as.numeric(Matrix::colSums(counts))
  } else {
    counts <- as.matrix(counts)
    check_umi_values(counts)
    panel_totals <- as.numeric(colSums(counts))
  }
  # Column sums are a consistency check only, even for an unfiltered matrix.
  if (any(depth < panel_totals)) {
    stop("Supplied libsize must be at least as large as each count column sum.", call. = FALSE)
  }
  list(counts = counts, cells = cells)
}

# Assign IDs before matching genes so that missing endpoints never shift the
# grouping vector. Each pair is its own fit unless a group is supplied.
batch_pair_groups <- function(pairs, group = NULL) {
  lr <- read_lr_pairs(pairs)
  if (is.null(group)) {
    # Numeric row positions can change on a partial rerun.
    labels <- attr(pairs, "row.names")
    if (!is.character(labels)) labels <- paste(lr$sendor, "->", lr$receptor)
    check_ids(labels, "Pair names")
  } else {
    if (!is.atomic(group) || !is.null(dim(group)) || length(group) != nrow(lr)) {
      stop("group must be a vector of length nrow(pairs) (", nrow(lr), ").", call. = FALSE)
    }
    if (is.factor(group) || is.character(group)) {
      labels <- as.character(group)
      if (anyNA(labels) || any(!nzchar(trimws(labels, whitespace = "[\\h\\v]")))) {
        stop("group labels must be nonmissing and nonblank.", call. = FALSE)
      }
    } else {
      if (!is.numeric(group) || any(!is.finite(group)) || any(group != floor(group)) ||
          any(abs(group) > .Machine$integer.max)) {
        stop("group must be a factor, a character vector or a vector of finite integer IDs.", call. = FALSE)
      }
      labels <- as.character(as.integer(group))
    }
  }
  split(lr, factor(labels, levels = unique(labels)))
}

# Expression filtering belongs to the caller. Match only by gene name.
match_pair_groups <- function(groups, genes) {
  kept <- lapply(groups, function(pairs) {
    ok <- pairs$sendor %in% genes & pairs$receptor %in% genes
    pairs[ok, , drop = FALSE]
  })
  sizes <- vapply(kept, nrow, integer(1))
  kept <- kept[sizes > 0L]
  if (!length(kept)) {
    stop("No complete ligand-receptor pairs match the row names of counts.", call. = FALSE)
  }
  for (i in seq_along(kept)) {
    dual_role <- intersect(kept[[i]]$sendor, kept[[i]]$receptor)
    if (length(dual_role)) {
      prefix <- if (is.null(names(kept))) "" else paste0("Group ", names(kept)[i], ": ")
      stop(prefix, "Genes used as both ligand and receptor: ", toString(dual_role), call. = FALSE)
    }
  }
  total <- sum(vapply(groups, nrow, integer(1)))
  if (sum(sizes) < total) {
    message(sprintf("Matched %d/%d pairs in %d/%d groups by gene name.",
                    sum(sizes), total, length(kept), length(groups)))
  }
  kept
}

# Orthonormal Helmert contrasts make sum_t log(lambda[t,g]) = 0 for each
# gene. Each observed type has equal weight, irrespective of its cell count.
type_contrasts <- function(types) {
  k <- length(types)
  if (k == 1L) return(matrix(numeric(), 1L, 0L, dimnames = list(types, NULL)))
  basis <- stats::contr.helmert(k)
  rownames(basis) <- types
  sweep(basis, 2L, sqrt(colSums(basis^2)), "/")
}

# Each job uses all cells and only the genes present in its pair group.
prepare_data <- function(pairs, counts, libsize, celltype, batch = NULL, group = NULL,
                         seed = 1L, FUN = prepare_job) {
  groups <- batch_pair_groups(pairs, group)
  input <- prepare_count_input(counts, libsize, celltype, batch)
  original_names <- names(groups)
  groups <- match_pair_groups(groups, rownames(input$counts))
  index <- match(names(groups), original_names)
  results <- lapply(seq_along(groups), function(i) {
    p <- groups[[i]]
    genes <- unique(c(p$sendor, p$receptor))
    job <- list(group = names(groups)[i], pairs = p, cells = input$cells,
                counts = input$counts[genes, , drop = FALSE],
                seed = group_seed(seed, index[i]))
    FUN(job)
  })
  stats::setNames(results, names(groups))
}

# Counts already contain exactly one row per distinct gene, in model order.
prepare_job <- function(job) {
  pairs <- job$pairs
  cells <- job$cells
  names(pairs)[1L] <- "ligand"
  type <- cells$type
  batch <- cells$batch
  types <- sort(unique(type), method = "radix")
  batches <- sort(unique(batch), method = "radix")
  depth <- cells$nCount_RNA
  # A fresh PSOCK worker can receive an S4 matrix before its methods are loaded.
  # Read the gene names from the same matrix that supplies Stan's gene columns.
  if (isS4(job$counts)) loadNamespace("Matrix")
  y <- t(as.matrix(job$counts))
  genes <- colnames(y)
  check_ids(genes, "counts row names (genes)")
  if (any(y > .Machine$integer.max)) stop("A target gene count exceeds Stan's integer range.", call. = FALSE)
  storage.mode(y) <- "integer"

  pairs$ligand_idx <- match(pairs$ligand, genes)
  pairs$receptor_idx <- match(pairs$receptor, genes)
  if (anyNA(pairs$ligand_idx) || anyNA(pairs$receptor_idx)) {
    stop("Matched pair genes are missing from the group's count matrix.", call. = FALSE)
  }
  component <- pair_components(pairs, length(genes))
  pi <- stats::setNames(rep(1 / length(types), length(types)), types)
  reference_depth <- stats::median(depth)

  prep <- list(y = y, size_factor = as.numeric(depth / reference_depth),
               type = match(type, types), batch = match(batch, batches),
               type_levels = types, batch_levels = batches, genes = genes, pairs = pairs,
               component = component, role = ifelse(genes %in% pairs$ligand, "L", "R"),
               type_basis = type_contrasts(types), pi_L = pi, pi_R = pi, cells = cells,
               N = nrow(y), G = ncol(y), K = length(types), H = length(batches),
               C = max(component), P = nrow(pairs), reference_depth = reference_depth,
               cell_pairs = all_cell_type_pairs(types))
  structure(list(prep = prep), class = "scLRcomm")
}

print.scLRcomm <- function(x, ...) {
  p <- x$prep
  cat("<scLRcomm>\n",
      sprintf("Cells = %d, cell types = %d, batches = %d\n", p$N, p$K, p$H),
      sprintf("Ligand-receptor pairs = %d, unique genes = %d, connected components = %d\n", p$P, p$G, p$C),
      sprintf("Directed cell-type combinations = %d\n", nrow(p$cell_pairs)), sep = "")
  if (!is.null(x$draws)) {
    if (!is.null(x$config$n_parameters)) {
      cat(sprintf("Free parameters = %d, fixed kappa = %g\n", x$config$n_parameters, x$config$kappa))
    }
    if (identical(x$config$method, "advi")) {
      cat(sprintf("Mean-field ADVI, approximate posterior draws = %d, ELBO converged = %s\n",
                  nrow(x$draws), x$diagnostic_summary$elbo_converged))
    } else {
      cat(sprintf("MCMC, posterior draws = %d, chains = %d\n", nrow(x$draws), x$config$chains))
    }
  }
  invisible(x)
}

check_ids <- function(ids, what) {
  if (is.null(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids)) {
    stop(what, " must be present, nonempty and unique.", call. = FALSE)
  }
}

label_vector <- function(v, field) {
  if (is.null(v) || !is.atomic(v) || !is.null(dim(v))) {
    stop(field, " must be a vector of labels.", call. = FALSE)
  }
  label <- trimws(as.character(v))
  bad <- is.na(v) | is.na(label) | !nzchar(label)
  if (is.numeric(v)) bad <- bad | !is.finite(v)
  if (any(bad)) stop(field, " has missing or invalid labels at position ", which(bad)[1L], ".", call. = FALSE)
  label
}

read_lr_pairs <- function(pairs) {
  if (missing(pairs) || !is.data.frame(pairs) || !identical(names(pairs), c("sendor", "receptor"))) {
    stop("pairs must be a data frame with exactly two columns in order: sendor, receptor.", call. = FALSE)
  }
  pairs <- data.frame(sendor = label_vector(pairs$sendor, "pairs$sendor"),
                      receptor = label_vector(pairs$receptor, "pairs$receptor"))
  if (!nrow(pairs) || anyDuplicated(pairs)) stop("Supply at least one pair and remove duplicate ligand-receptor rows.", call. = FALSE)
  pairs
}

all_cell_type_pairs <- function(types) {
  k <- length(types)
  sender <- rep(seq_len(k), each = k)
  receiver <- rep(seq_len(k), times = k)
  data.frame(sender = types[sender], receiver = types[receiver],
             sender_idx = sender, receiver_idx = receiver)
}

# Validate raw values without allocating full-size temporary copies of a dense matrix.
check_umi_values <- function(x) {
  if (!(typeof(x) %in% c("integer", "double", "logical"))) {
    stop("counts must contain numeric whole UMI counts.", call. = FALSE)
  }
  if (!length(x)) return(invisible(NULL))
  for (first in seq(1, length(x), by = 1000000)) {
    v <- x[seq(first, min(first + 999999, length(x)))]
    if (any(!is.finite(v)) || any(v < 0 | v != floor(v))) {
      stop("counts must contain finite, nonnegative whole UMI counts.", call. = FALSE)
    }
  }
  invisible(NULL)
}

pair_components <- function(pairs, n_gene) {
  labels <- seq_len(n_gene)
  for (i in seq_len(nrow(pairs))) {
    lhs <- labels[pairs$ligand_idx[i]]
    rhs <- labels[pairs$receptor_idx[i]]
    labels[labels == rhs] <- lhs
  }
  match(labels, unique(labels))
}
