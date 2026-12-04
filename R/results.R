# Optional result inspection. This file does not fit models or recover draws,
# and the main workflow does not call these helpers. Call them after fitting,
# or source this file and inspect a saved result.rds in a separate R session.

.pa_assert_fit <- function(object) {
  if (!inherits(object, "topobpa_fit") || !is.list(object) ||
      !is.data.frame(object$activity)) {
    stop("object must be a topobpa_fit returned by fit_pathway_activity().",
         call. = FALSE)
  }
  invisible(object)
}

#' Extract posterior pathway activity
#'
#' Extract point estimates and 95 percent posterior intervals. Matrix output
#' has cells in columns, and pathways (collections) or model versions (one fit)
#' in rows.
#' For weighted models the intervals describe a generalized posterior.
#'
#' @param object A `topobpa_fit` from [fit_pathway_activity()] or a
#'   `topobpa_collection` from [TopoBPA()].
#' @param scale Activity scale: positive `"Z"` or log activity `"u"`.
#' @param summary Posterior `"median"` or `"mean"` point estimate.
#' @param format A `"long"` data frame or a `"matrix"` of point estimates.
#' @param version Optional model versions to select, or `NULL` for all versions.
#' @return A data frame containing cell ID, version, activity, interval, R-hat,
#'   and effective sample size, or a version-by-cell numeric matrix.
#' @export
activity_scores <- function(object, scale = c("Z", "u"),
                            summary = c("median", "mean"),
                            format = c("long", "matrix"), version = NULL) {
  collection <- inherits(object, 'topobpa_collection')
  if (collection) {
    if (!is.data.frame(object$activity_summary) || !'pathway_id' %in% names(object$activity_summary)) {
      stop('The collection has no valid activity_summary.', call. = FALSE)
    }
  } else .pa_assert_fit(object)
  scale <- match.arg(scale)
  summary <- match.arg(summary)
  format <- match.arg(format)
  a <- if (collection) object$activity_summary else object$activity
  required <- c("cell_id", "version", paste0(scale, "_", summary),
                paste0(scale, "_lower"), paste0(scale, "_upper"),
                "rhat_u", "ess_bulk_u")
  if (!all(required %in% names(a))) {
    stop("The fitted activity table is missing required columns.", call. = FALSE)
  }
  available <- unique(as.character(a$version))
  if (!is.null(version)) {
    if (!is.character(version) || !length(version) || anyNA(version) ||
        any(!version %in% available)) {
      stop("version must select one or more available model versions: ",
           paste(available, collapse = ", "), call. = FALSE)
    }
    a <- a[a$version %in% version, , drop = FALSE]
  }
  keys <- c(if (collection) 'pathway_id', 'version', 'cell_id')
  if (anyDuplicated(a[keys])) {
    stop("The fitted activity table has repeated version/cell IDs.", call. = FALSE)
  }
  out <- data.frame(cell_id = a$cell_id, version = a$version,
                    activity = a[[paste0(scale, "_", summary)]],
                    lower95 = a[[paste0(scale, "_lower")]],
                    upper95 = a[[paste0(scale, "_upper")]],
                    rhat_u = a$rhat_u, ess_bulk_u = a$ess_bulk_u,
                    stringsAsFactors = FALSE)
  if (collection) out <- data.frame(pathway_id = a$pathway_id, out, row.names = NULL)
  if (format == "long") return(out)
  versions <- if (collection) unique(as.character(out$pathway_id)) else unique(as.character(out$version))
  cells <- unique(as.character(out$cell_id))
  ans <- matrix(NA_real_, nrow = length(versions), ncol = length(cells),
                dimnames = list(version = versions, cell_id = cells))
  row_ids <- if (collection) out$pathway_id else out$version
  if (collection) {
    if (anyDuplicated(out[c('pathway_id', 'cell_id')])) {
      stop('Collection matrices require one model version per pathway.', call. = FALSE)
    }
    names(dimnames(ans)) <- c('pathway_id', 'cell_id')
  }
  ans[cbind(match(row_ids, versions), match(out$cell_id, cells))] <- out$activity
  ans
}

#' Extract fitted gene weights
#'
#' @param object A `topobpa_fit`, `topobpa_data`, or `topobpa_collection` object.
#' @return A gene-level data frame, or a list of data frames for a collection,
#'   with PageRank, normalized weights, expression counts, and anchor status.
#' @export
pathway_weights <- function(object) {
  if (inherits(object, 'topobpa_collection')) return(object$gene_weights)
  if (!inherits(object, c("topobpa_fit", "topobpa_data")) ||
      !is.data.frame(object$gene_weights)) {
    stop("object must be a topobpa_fit or topobpa_data object.", call. = FALSE)
  }
  object$gene_weights
}

#' Extract sampling diagnostics
#'
#' @param object A `topobpa_fit` or `topobpa_collection` object.
#' @return A data frame with per-version divergences, tree depth, E-BFMI,
#'   R-hat, and effective sample size summaries.
#' @export
fit_diagnostics <- function(object) {
  if (inherits(object, 'topobpa_collection')) return(object$diagnostics)
  .pa_assert_fit(object)
  object$diagnostics
}

#' Print a pathway activity collection
#' @param x A `topobpa_collection` object.
#' @param ... Additional arguments passed to the diagnostics print method.
#' @return The collection, invisibly.
#' @export
print.topobpa_collection <- function(x, ...) {
  cat('TopoBPA pathway activities\n')
  cat('  Pathways:', nrow(x$activity), ' Cells:', ncol(x$activity), '\n')
  cat('  Models: igraph -> weighted; gene vector -> unweighted\n')
  do.call(print, utils::modifyList(list(x = x$diagnostics, row.names = FALSE), list(...)))
  invisible(x)
}

#' Print prepared pathway data
#' @param x A `topobpa_data` object.
#' @param ... Additional arguments, currently unused.
#' @return The object, invisibly.
#' @export
print.topobpa_data <- function(x, ...) {
  cat("TopoBPA prepared pathway data\n")
  cat("  Cells:", length(x$cells), " Genes:", length(x$genes),
      " Batches:", x$stan_data$B, "\n")
  cat("  Anchor:", x$anchor_gene, " PageRank mixing:", x$lambda, "\n")
  invisible(x)
}

#' Print a pathway activity fit
#' @param x A `topobpa_fit` object.
#' @param ... Additional arguments passed to the data frame print method.
#' @return The object, invisibly.
#' @export
print.topobpa_fit <- function(x, ...) {
  .pa_assert_fit(x)
  cat("TopoBPA pathway activity fit\n")
  cat("  Cells:", length(unique(x$activity$cell_id)),
      " Genes:", nrow(x$gene_weights), "\n")
  cat("  Versions:", paste(unique(x$activity$version), collapse = ", "), "\n")
  cat("  Anchor:", x$settings$anchor_gene, "\n")
  do.call(print, utils::modifyList(list(x = fit_diagnostics(x), row.names = FALSE), list(...)))
  invisible(x)
}

#' Summarize a pathway activity fit
#' @param object A `topobpa_fit` object.
#' @param ... Additional arguments, currently unused.
#' @return A `summary_topobpa_fit` list containing settings, diagnostics and a
#'   per-version descriptive activity summary; this is not a group hypothesis test.
#' @export
summary.topobpa_fit <- function(object, ...) {
  .pa_assert_fit(object)
  scores <- activity_scores(object, scale = "Z", summary = "median")
  versions <- unique(scores$version)
  descriptive <- do.call(rbind, lapply(versions, function(v) {
    values <- scores$activity[scores$version == v]
    data.frame(version = v, cells = length(values),
               mean_cell_median_Z = mean(values),
               median_cell_median_Z = stats::median(values),
               min_cell_median_Z = min(values), max_cell_median_Z = max(values),
               stringsAsFactors = FALSE)
  }))
  structure(list(settings = object$settings, diagnostics = object$diagnostics,
                 activity_summary = descriptive), class = "summary_topobpa_fit")
}

#' Print an activity fit summary
#' @param x A `summary_topobpa_fit` object.
#' @param ... Arguments passed to data frame print methods.
#' @return The summary, invisibly.
#' @export
print.summary_topobpa_fit <- function(x, ...) {
  cat("TopoBPA descriptive activity summary\n")
  do.call(print, utils::modifyList(list(x = x$activity_summary, row.names = FALSE), list(...)))
  cat("\nSampling diagnostics\n")
  do.call(print, utils::modifyList(list(x = x$diagnostics, row.names = FALSE), list(...)))
  invisible(x)
}
