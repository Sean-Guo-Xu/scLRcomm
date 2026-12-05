# Calculate whole-RNA depths before selecting any fitting genes.
prepare_count_input <- function(counts, cell_info, genes) {
  if (!(is.matrix(counts) || inherits(counts, "Matrix")) || any(dim(counts) == 0L)) {
    stop("counts must be a nonempty gene-by-cell matrix.", call. = FALSE)
  }
  gene_ids <- rownames(counts)
  cell_ids <- colnames(counts)
  check_ids(gene_ids, "counts row names (genes)")
  check_ids(cell_ids, "counts column names (cells)")
  absent <- setdiff(genes, gene_ids)
  if (length(absent)) stop("Pair genes missing from counts: ", toString(absent), call. = FALSE)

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

  # Keep sparse matrices sparse. Canonical column storage also combines
  # duplicate coordinates in a triplet matrix before interpreting its counts.
  if (inherits(counts, "sparseMatrix")) {
    counts <- methods::as(counts, "CsparseMatrix")
    if ("x" %in% methods::slotNames(counts)) check_umi_values(counts@x)
    observed_depth <- as.numeric(Matrix::colSums(counts))
  } else {
    counts <- as.matrix(counts)
    check_umi_values(counts)
    observed_depth <- as.numeric(colSums(counts))
  }
  if ("library_size" %in% names(info)) {
    depth <- info[["library_size"]]
    if (!is.numeric(depth) || !is.null(dim(depth)) || any(!is.finite(depth)) ||
        any(depth <= 0 | depth != floor(depth) | depth < observed_depth)) {
      stop("cell_info$library_size must contain positive whole-RNA UMI totals at least as large as each count column sum.",
           call. = FALSE)
    }
  } else {
    if (length(gene_ids) == length(genes)) {
      stop("counts contains only the pair genes. Supply whole-RNA UMI totals in cell_info$library_size.",
           call. = FALSE)
    }
    depth <- observed_depth
    if (any(!is.finite(depth) | depth <= 0)) {
      stop("Each cell must have a positive, finite whole-RNA library size.", call. = FALSE)
    }
  }
  info$library_size <- depth
  list(counts = counts[genes, , drop = FALSE], cell_info = info)
}

# Construct the package's S3 object. The fitting stage can add draws and
# summaries to the same object while retaining the original model inputs.
prepare_data <- function(pairs, counts, cell_info) {
  pairs <- read_lr_pairs(pairs)
  genes <- unique(c(pairs$ligand, pairs$receptor))
  input <- prepare_count_input(counts, cell_info, genes)
  info <- input$cell_info
  cell_ids <- colnames(input$counts)
  type <- info$cell_type
  batch <- info$batch
  types <- sort(unique(type), method = "radix")
  batches <- sort(unique(batch), method = "radix")
  depth <- info$library_size
  y <- t(as.matrix(input$counts))
  if (any(y > .Machine$integer.max)) stop("A target gene count exceeds Stan's integer range.", call. = FALSE)
  storage.mode(y) <- "integer"

  pairs$ligand_idx <- match(pairs$ligand, genes)
  pairs$receptor_idx <- match(pairs$receptor, genes)
  component <- pair_components(pairs, length(genes))
  pi <- stats::setNames(rep(1 / length(types), length(types)), types)
  basis <- type_contrasts(pi)
  rownames(basis) <- types
  reference_depth <- stats::median(depth)
  cells <- data.frame(cell_id = cell_ids, type = type, batch = batch, nCount_RNA = as.numeric(depth))
  extra <- setdiff(names(info), c("cell_type", "library_size", names(cells)))
  cells[extra] <- info[extra]

  prep <- list(y = y, size_factor = as.numeric(depth / reference_depth),
               type = match(type, types), batch = match(batch, batches),
               type_levels = types, batch_levels = batches, genes = genes, pairs = pairs,
               component = component, role = ifelse(genes %in% pairs$ligand, "L", "R"),
               pi_L = pi, pi_R = pi, T_L = basis, T_R = basis, cells = cells,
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
    cat(sprintf("Posterior draws = %d, chains = %d\n", nrow(x$draws), x$config$chains))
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
  dual_role <- intersect(pairs$ligand, pairs$receptor)
  if (length(dual_role)) stop("Genes used as both ligand and receptor: ", toString(dual_role), call. = FALSE)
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

type_contrasts <- function(weights) {
  k <- length(weights)
  if (k < 2L) return(matrix(numeric(), nrow = k, ncol = 0L))
  basis <- qr.Q(qr(stats::contr.helmert(k)))
  sweep(basis, 2L, as.numeric(crossprod(weights, basis)), "-")
}
