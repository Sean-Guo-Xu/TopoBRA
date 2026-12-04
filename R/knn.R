# UMI-aware smoothing ported from ProbScorer's R/smooth.R (Xu Guo).
# Independent post-processing: no model fitting or posterior modification.

#' Smooth pathway scores using embedding neighbours and cell UMI counts
#'
#' For each cell, this function keeps a fraction of its original pathway score
#' determined by its UMI count relative to the mean UMI count of its neighbours.
#' The remaining fraction is borrowed from the neighbours using inverse-distance
#' weights in either a batch-corrected Harmony embedding or a UMAP embedding.
#' The query cell is excluded from its neighbours. Coincident neighbours share
#' the neighbour weight equally, while other neighbours receive zero weight.
#' This smooths point estimates only, not posterior intervals or diagnostics.
#'
#' @param score_matrix A numeric matrix with pathways in rows and cells in
#'   columns.
#' @param harmony_embeddings A numeric matrix or data frame with cells in rows
#'   and batch-corrected Harmony dimensions in columns. If row names are
#'   present, they are matched to the column names of \code{score_matrix};
#'   otherwise, the row order is used.
#' @param umi A positive numeric vector containing one UMI count per cell. A
#'   named vector is matched to the column names of \code{score_matrix}.
#' @param k Number of neighbouring cells used for smoothing. Must be smaller
#'   than the number of cells.
#' @param umap_embeddings A numeric matrix or data frame containing UMAP
#'   coordinates, with cells in rows. This is useful when the data contain no
#'   batch effect that needs correction.
#' @param embedding_method Neighbourhood embedding to use: \code{"harmony"},
#'   \code{"umap"}, or \code{"auto"}. With \code{"auto"}, the supplied
#'   embedding is detected. Exactly one embedding must be supplied.
#'
#' @return A pathway-by-cell numeric matrix with the same dimensions and names
#'   as the input. Both positive Z and log-scale u scores are supported; smoothing
#'   Z and exponentiating smoothed u generally give different results.
#' @export
smooth_pathway_scores_knn <- function(score_matrix,
                                      harmony_embeddings = NULL,
                                      umi,
                                      k = 15,
                                      umap_embeddings = NULL,
                                      embedding_method = c("auto", "harmony", "umap")) {
  if (!is.matrix(score_matrix) || !is.numeric(score_matrix)) {
    stop("score_matrix must be a numeric matrix")
  }
  if (nrow(score_matrix) == 0L || ncol(score_matrix) < 2L) {
    stop("score_matrix must contain at least one pathway and two cells")
  }
  if (anyNA(score_matrix) || any(!is.finite(score_matrix))) {
    stop("score_matrix values must all be finite")
  }

  embedding_method <- match.arg(embedding_method)
  if (!is.null(harmony_embeddings) && !is.null(umap_embeddings)) {
    stop("Supply only one of harmony_embeddings or umap_embeddings")
  }
  if (embedding_method == "auto") {
    if (!is.null(harmony_embeddings)) {
      embedding_method <- "harmony"
    } else if (!is.null(umap_embeddings)) {
      embedding_method <- "umap"
    } else {
      stop("Supply harmony_embeddings or umap_embeddings")
    }
  }
  if (embedding_method == "harmony") {
    if (is.null(harmony_embeddings)) {
      stop("harmony_embeddings must be supplied when embedding_method = 'harmony'")
    }
    neighbour_embeddings <- harmony_embeddings
    embedding_label <- "harmony_embeddings"
  } else {
    if (is.null(umap_embeddings)) {
      stop("umap_embeddings must be supplied when embedding_method = 'umap'")
    }
    neighbour_embeddings <- umap_embeddings
    embedding_label <- "umap_embeddings"
  }

  neighbour_embeddings <- as.matrix(neighbour_embeddings)
  if (!is.numeric(neighbour_embeddings) || ncol(neighbour_embeddings) < 1L) {
    stop(embedding_label, " must contain at least one numeric dimension")
  }
  if (anyNA(neighbour_embeddings) || any(!is.finite(neighbour_embeddings))) {
    stop(embedding_label, " values must all be finite")
  }

  n_cells <- ncol(score_matrix)
  cell_names <- colnames(score_matrix)
  embedding_names <- rownames(neighbour_embeddings)

  if (!is.null(cell_names) &&
      (anyNA(cell_names) || any(!nzchar(cell_names)) || anyDuplicated(cell_names))) {
    stop("score_matrix cell names must be nonempty and unique")
  }

  if (!is.null(cell_names) && !is.null(embedding_names)) {
    if (anyDuplicated(embedding_names)) {
      stop(embedding_label, " row names must be unique")
    }
    missing_cells <- setdiff(cell_names, embedding_names)
    if (length(missing_cells) > 0L) {
      stop(
        "The following score_matrix cells are missing from ", embedding_label, ": ",
        paste(missing_cells, collapse = ", ")
      )
    }
    neighbour_embeddings <- neighbour_embeddings[cell_names, , drop = FALSE]
  } else if (nrow(neighbour_embeddings) != n_cells) {
    stop(embedding_label, " must contain one row per score_matrix cell")
  }

  if (nrow(neighbour_embeddings) != n_cells) {
    stop(embedding_label, " must contain one row per score_matrix cell")
  }

  if (!is.numeric(umi) || !is.null(dim(umi))) {
    stop("umi must be a numeric vector")
  }
  if (!is.null(cell_names) && !is.null(names(umi))) {
    if (anyDuplicated(names(umi))) {
      stop("umi names must be unique")
    }
    missing_umi <- setdiff(cell_names, names(umi))
    if (length(missing_umi) > 0L) {
      stop(
        "The following score_matrix cells are missing from umi: ",
        paste(missing_umi, collapse = ", ")
      )
    }
    umi <- umi[cell_names]
  }
  if (length(umi) != n_cells || anyNA(umi) ||
      any(!is.finite(umi)) || any(umi <= 0)) {
    stop("umi must contain one finite, positive value per cell")
  }

  if (!is.numeric(k) || length(k) != 1L || is.na(k) || !is.finite(k) ||
      k < 1 || k > .Machine$integer.max || k != floor(k)) {
    stop("k must be a positive integer")
  }
  k <- as.integer(k)
  if (k >= n_cells) {
    stop("k must be smaller than the number of cells")
  }

  # Request one extra neighbour because the query cell is generally returned
  # as its own nearest neighbour.
  knn <- RANN::nn2(
    data = neighbour_embeddings,
    query = neighbour_embeddings,
    k = k + 1L,
    searchtype = "standard"
  )

  smoothed <- score_matrix
  zero_tolerance <- sqrt(.Machine$double.eps)

  for (i in seq_len(n_cells)) {
    candidate_positions <- which(knn$nn.idx[i, ] != i)
    if (length(candidate_positions) < k) {
      stop("Unable to identify k neighbours after excluding the cell itself")
    }
    candidate_positions <- candidate_positions[seq_len(k)]
    neighbours <- knn$nn.idx[i, candidate_positions]
    distances <- knn$nn.dists[i, candidate_positions]

    # Coincident embedding points have no meaningful inverse-distance ordering, so
    # share all neighbour weight equally among the coincident points.
    coincident <- distances <= zero_tolerance
    if (any(coincident)) {
      distance_weights <- as.numeric(coincident) / sum(coincident)
    } else {
      distance_weights <- 1 / distances
      distance_weights <- distance_weights / sum(distance_weights)
    }

    neighbour_mean_umi <- mean(umi[neighbours])
    retention <- umi[i] / (umi[i] + neighbour_mean_umi)
    neighbour_score <- drop(
      score_matrix[, neighbours, drop = FALSE] %*% distance_weights
    )

    smoothed[, i] <- retention * score_matrix[, i] +
      (1 - retention) * neighbour_score
  }

  smoothed
}
