# Align the supplied whole-RNA depths to the count columns by cell ID.
prepare_count_input <- function(counts, cell_info) {
  if (!(is.matrix(counts) || inherits(counts, "Matrix")) || any(dim(counts) == 0L)) {
    stop("counts must be a nonempty gene-by-cell matrix.", call. = FALSE)
  }
  gene_ids <- rownames(counts)
  cell_ids <- colnames(counts)
  check_ids(gene_ids, "counts row names (genes)")
  check_ids(cell_ids, "counts column names (cells)")

  check_columns(cell_info, "cell_type", "cell_info")
  cell_info <- as.data.frame(cell_info)
  check_ids(rownames(cell_info), "cell_info row names")
  if (!setequal(cell_ids, rownames(cell_info))) {
    stop("Cell IDs differ. Missing from cell_info: ", toString(setdiff(cell_ids, rownames(cell_info))),
         ". Missing from counts: ", toString(setdiff(rownames(cell_info), cell_ids)), call. = FALSE)
  }
  info <- cell_info[cell_ids, , drop = FALSE]
  info$cell_type <- label_column(info, "cell_type", "cell_info")
  info$batch <- if ("batch" %in% names(info)) label_column(info, "batch", "cell_info") else "1"
  fields <- intersect(c("library_size", "libsize"), names(info))
  if (!length(fields)) {
    stop("Supply whole-RNA UMI totals before gene filtering in cell_info$library_size or cell_info$libsize.",
         call. = FALSE)
  }
  for (field in fields) {
    depth <- info[[field]]
    if (!is.numeric(depth) || !is.null(dim(depth)) || any(!is.finite(depth)) ||
        any(depth <= 0 | depth != floor(depth))) {
      stop("cell_info$", field, " must contain positive, finite, whole UMI totals.", call. = FALSE)
    }
  }
  if (length(fields) == 2L && any(info$library_size != info$libsize)) {
    stop("cell_info$library_size and cell_info$libsize disagree.", call. = FALSE)
  }
  info$library_size <- info[[fields[1L]]]
  info$libsize <- NULL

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
  if (any(info$library_size < panel_totals)) {
    stop("Supplied library_size must be at least as large as each count column sum.", call. = FALSE)
  }
  list(counts = counts, cell_info = info)
}

# Expression filtering belongs to the caller. Match only by gene name.
match_pair_groups <- function(groups, genes) {
  kept <- lapply(groups, function(pairs) {
    ok <- pairs$ligand %in% genes & pairs$receptor %in% genes
    pairs[ok, , drop = FALSE]
  })
  sizes <- vapply(kept, nrow, integer(1))
  kept <- kept[sizes > 0L]
  if (!length(kept)) {
    stop("No complete ligand-receptor pairs match the row names of counts.", call. = FALSE)
  }
  for (i in seq_along(kept)) {
    dual_role <- intersect(kept[[i]]$ligand, kept[[i]]$receptor)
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

# Construct the package's S3 object. The fitting stage can add draws and
# summaries to the same object while retaining the original model inputs.
prepare_data <- function(pairs, counts, cell_info) {
  pairs <- read_lr_pairs(pairs)
  input <- prepare_count_input(counts, cell_info)
  pairs <- match_pair_groups(list(pairs), rownames(input$counts))[[1L]]
  genes <- unique(c(pairs$ligand, pairs$receptor))
  info <- input$cell_info
  cell_ids <- colnames(input$counts)
  type <- info$cell_type
  batch <- info$batch
  types <- sort(unique(type), method = "radix")
  batches <- sort(unique(batch), method = "radix")
  depth <- info$library_size
  y <- t(as.matrix(input$counts[genes, , drop = FALSE]))
  if (any(y > .Machine$integer.max)) stop("A target gene count exceeds Stan's integer range.", call. = FALSE)
  storage.mode(y) <- "integer"

  pairs$ligand_idx <- match(pairs$ligand, genes)
  pairs$receptor_idx <- match(pairs$receptor, genes)
  component <- pair_components(pairs, length(genes))
  pi <- stats::setNames(rep(1 / length(types), length(types)), types)
  reference_depth <- stats::median(depth)
  cells <- data.frame(cell_id = cell_ids, type = type, batch = batch, nCount_RNA = as.numeric(depth))
  extra <- setdiff(names(info), c("cell_type", "library_size", names(cells)))
  cells[extra] <- info[extra]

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

check_columns <- function(x, required, what) {
  if (!is.data.frame(x) || anyDuplicated(names(x)) || !all(required %in% names(x))) {
    stop(what, " must be a data frame with unique column names including ", toString(required), ".", call. = FALSE)
  }
}

label_column <- function(x, field, what) {
  v <- x[[field]]
  if (!is.atomic(v) || !is.null(dim(v))) {
    stop(what, "$", field, " must be a vector of labels.", call. = FALSE)
  }
  label <- trimws(as.character(v))
  bad <- which(is.na(v) | !nzchar(label))
  if (length(bad)) stop(what, "$", field, " has missing or blank labels in row(s) ", toString(bad), ".", call. = FALSE)
  label
}

read_lr_pairs <- function(pairs) {
  check_columns(pairs, c("ligand", "receptor"), "pairs")
  pairs <- data.frame(ligand = label_column(pairs, "ligand", "pairs"),
                      receptor = label_column(pairs, "receptor", "pairs"))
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
