#' Plot inferred pathway activity
#'
#' Plot cell-level point estimates and posterior intervals, or grouped
#' distributions of cell-level point estimates. Grouped boxes do not represent
#' posterior group intervals or a test of differences between groups.
#'
#' @param x A `topobpa_fit` object.
#' @param groups Optional cell groups, one per cell. Named vectors are aligned
#'   to cell IDs. Biological conditions should be supplied here, not as batch.
#' @param scale Activity scale, `"u"` for log activity or `"Z"` for positive activity.
#' @param summary Posterior `"median"` or `"mean"` point estimate.
#' @param version Optional model versions to display.
#' @param ... Additional arguments to [graphics::plot.default()] or
#'   [graphics::boxplot()].
#' @return The fitted object, invisibly; called for its graphical side effect.
#' @export
plot.topobpa_fit <- function(x, groups = NULL, scale = c("u", "Z"),
                             summary = c("median", "mean"), version = NULL, ...) {
  scale <- match.arg(scale)
  summary <- match.arg(summary)
  a <- activity_scores(x, scale = scale, summary = summary, version = version)
  cells <- unique(as.character(a$cell_id))
  if (!is.null(groups)) {
    if (length(groups) != length(cells)) {
      stop("groups must have one value per selected cell.", call. = FALSE)
    }
    if (!is.null(names(groups))) {
      if (anyDuplicated(names(groups)) || !all(cells %in% names(groups))) {
        stop("groups names must match the cell IDs.", call. = FALSE)
      }
      groups <- groups[cells]
    }
    if (anyNA(groups)) stop("groups cannot contain missing values.", call. = FALSE)
    groups <- factor(groups)
    names(groups) <- cells
  }
  versions <- unique(as.character(a$version))
  old <- graphics::par(mfrow = c(1L, length(versions)))
  on.exit(graphics::par(old), add = TRUE)
  lim <- range(if (is.null(groups)) c(a$lower95, a$upper95) else a$activity,
               finite = TRUE)
  ylab <- if (scale == "u") "Log pathway activity (u)" else "Pathway activity (Z)"
  dots <- list(...)
  for (v in versions) {
    av <- a[a$version == v, , drop = FALSE]
    if (is.null(groups)) {
      args <- utils::modifyList(list(x = seq_len(nrow(av)), y = av$activity,
        pch = 16, xlab = "Cell index", ylab = ylab, main = v, ylim = lim), dots)
      do.call(graphics::plot.default, args)
      graphics::segments(seq_len(nrow(av)), av$lower95,
                         seq_len(nrow(av)), av$upper95, col = "#7494A780")
      graphics::points(seq_len(nrow(av)), av$activity, pch = 16)
    } else {
      values <- split(av$activity, groups[av$cell_id], drop = TRUE)
      args <- utils::modifyList(list(x = values, ylab = ylab, xlab = "Group",
        main = v, ylim = lim, col = "#BDD9D4"), dots)
      do.call(graphics::boxplot, args)
    }
  }
  invisible(x)
}
