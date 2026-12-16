# Posterior recovery only. No compilation or sampling occurs in this file.
.pa_extract <- function(fit, prepared, version, max_treedepth, keep_draws = TRUE) {
  variables <- c('u', 'Z', 'beta', 'alpha', 'phi', 'beta_scale',
                 'beta_anchor_raw', 'beta_free_raw', 'log_phi')
  if (prepared$stan_data$B > 1L) variables <- c(variables, 'batch_free')
  s <- as.data.frame(fit$summary(variables = variables))
  draws <- as.matrix(fit$draws(variables = variables, format = 'draws_matrix'))
  u_names <- paste0('u[', seq_along(prepared$cells), ']')
  z_names <- paste0('Z[', seq_along(prepared$cells), ']')
  beta_names <- paste0('beta[', seq_along(prepared$genes), ']')
  alpha_names <- paste0('alpha[', seq_along(prepared$genes), ']')
  phi_names <- paste0('phi[', seq_along(prepared$genes), ']')
  expected <- c(u_names, z_names, beta_names, alpha_names, phi_names)
  if (!all(c('variable', 'mean', 'rhat', 'ess_bulk') %in% names(s)) ||
      anyDuplicated(s$variable) || is.null(colnames(draws)) || anyDuplicated(colnames(draws)) ||
      !nrow(draws) || !all(expected %in% s$variable) ||
      !all(expected %in% colnames(draws)) || !all(s$variable %in% colnames(draws))) {
    stop('Posterior draws or summaries do not match prepared cell/gene dimensions.', call. = FALSE)
  }
  if (!is.numeric(draws) || any(!is.finite(draws))) {
    stop('Posterior draws must be finite numeric values.', call. = FALSE)
  }
  if (any(draws[, z_names, drop = FALSE] <= 0)) {
    stop('Recovered Z draws must be strictly positive.', call. = FALSE)
  }
  quantiles <- t(apply(draws, 2L, stats::quantile,
                        probs = c(.025, .5, .975), names = FALSE))
  s$lower95 <- quantiles[s$variable, 1L]
  s$median <- quantiles[s$variable, 2L]
  s$upper95 <- quantiles[s$variable, 3L]
  tables <- .pa_summary_tables(s, prepared$cells, prepared$genes, version)
  diagnostics <- .pa_summary_diagnostics(s, version, max_treedepth, fit$diagnostic_summary())
  list(activity = tables$activity, gene_parameters = tables$gene_parameters, parameter_summary = s,
       diagnostics = diagnostics,
       activity_draws = if (keep_draws) draws[, c(u_names, z_names), drop = FALSE])
}

# Both a freshly sampled fit and a resumed fit use the same row mapping.
.pa_summary_tables <- function(s, cells, genes, version) {
  rows <- function(name, ids) match(paste0(name, '[', seq_along(ids), ']'), s$variable)
  u <- s[rows('u', cells), , drop = FALSE]
  z <- s[rows('Z', cells), , drop = FALSE]
  activity <- data.frame(cell_id = cells, version = version,
    u_mean = u$mean, u_median = u$median, u_lower = u$lower95, u_upper = u$upper95,
    Z_mean = z$mean, Z_median = z$median, Z_lower = z$lower95, Z_upper = z$upper95,
    rhat_u = u$rhat, ess_bulk_u = u$ess_bulk, stringsAsFactors = FALSE)
  if (is.null(genes)) return(list(activity = activity, gene_parameters = NULL))
  b <- s[rows('beta', genes), , drop = FALSE]
  gene_parameters <- data.frame(gene = genes, version = version,
    beta_mean = b$mean, beta_median = b$median, beta_lower = b$lower95, beta_upper = b$upper95,
    beta_rhat = b$rhat, beta_ess_bulk = b$ess_bulk,
    alpha_mean = s$mean[rows('alpha', genes)],
    phi_mean = s$mean[rows('phi', genes)], stringsAsFactors = FALSE)
  list(activity = activity, gene_parameters = gene_parameters)
}

.pa_summary_diagnostics <- function(s, version, max_treedepth, ds) {
  u <- s[startsWith(s$variable, 'u['), , drop = FALSE]
  core <- s[!grepl('^Z\\[', s$variable), , drop = FALSE]
  safe_max <- function(x) if (all(!is.finite(x))) NA_real_ else max(x[is.finite(x)])
  safe_min <- function(x) if (all(!is.finite(x))) NA_real_ else min(x[is.finite(x)])
  diagnostics <- data.frame(version = version, divergences = sum(ds$num_divergent),
    max_treedepth_hits = sum(ds$num_max_treedepth), min_ebfmi = safe_min(ds$ebfmi),
    max_rhat = safe_max(core$rhat), min_ess_bulk = safe_min(core$ess_bulk),
    max_rhat_u = safe_max(u$rhat), min_ess_bulk_u = safe_min(u$ess_bulk),
    max_treedepth_setting = max_treedepth, stringsAsFactors = FALSE)
  diagnostics$strict_diagnostic_pass <-
    is.finite(diagnostics$max_rhat) & diagnostics$max_rhat <= 1.01 &
    is.finite(diagnostics$min_ess_bulk) & diagnostics$min_ess_bulk >= 400 &
    is.finite(diagnostics$min_ebfmi) & diagnostics$min_ebfmi > 0.3 &
    diagnostics$divergences == 0 & diagnostics$max_treedepth_hits == 0
  diagnostics
}

#' Recover single-cell activity from fitted posterior samples
#'
#' Summarizes the existing posterior draws without refitting the model. Positive
#' activity `Z = exp(u)` is summarized from its own per-draw values; its posterior
#' mean is not obtained by exponentiating the posterior mean of `u`.
#'
#' @param model_fit A `topobpa_model_fit` object from [fit_pathway_model()].
#' @param save_activity_draws Whether to save raw per-cell `u` and `Z` draws in
#'   each model version's output directory.
#' @return A `topobpa_fit` list containing single-cell `activity`, gene parameters,
#'   gene weights, diagnostics, settings, output directory and live CmdStanR fits.
#'   CSV summaries and a result RDS without live fits are saved to the fitting
#'   directory. This function performs neither compilation nor MCMC sampling.
#' @export
#' @examples
#' \dontrun{
#' prepared <- prepare_pathway_data(graph, counts, anchor_gene = "STAT1")
#' sampled <- fit_pathway_model(prepared)
#' result <- recover_activity(sampled)
#' activity_scores(result)
#' }
recover_activity <- function(model_fit, save_activity_draws = TRUE) {
  if (!inherits(model_fit, 'topobpa_model_fit') || !is.list(model_fit) ||
      !all(c('fits', 'prepared', 'settings', 'output_dir') %in% names(model_fit))) {
    stop('model_fit must be a topobpa_model_fit from fit_pathway_model().', call. = FALSE)
  }
  if (!is.logical(save_activity_draws) || length(save_activity_draws) != 1L || is.na(save_activity_draws)) {
    stop('save_activity_draws must be TRUE or FALSE.', call. = FALSE)
  }
  fits <- model_fit$fits
  versions <- names(fits)
  if (!is.list(fits) || !length(fits) || is.null(versions) || anyNA(versions) ||
      anyDuplicated(versions) || any(!versions %in% c('weighted', 'unweighted'))) {
    stop('model_fit must contain named weighted and/or unweighted posterior fits.', call. = FALSE)
  }
  prepared <- model_fit$prepared
  if (!inherits(prepared, 'topobpa_data') || !is.list(prepared$stan_data) ||
      !all(c('B', 'C', 'G') %in% names(prepared$stan_data)) ||
      length(prepared$cells) != prepared$stan_data$C ||
      length(prepared$genes) != prepared$stan_data$G) {
    stop('Prepared cell/gene metadata do not match the model dimensions.', call. = FALSE)
  }
  settings <- model_fit$settings
  details <- !isFALSE(settings$save_details)
  if ((!is.null(settings$cells) && !identical(settings$cells, prepared$cells)) ||
      (!is.null(settings$genes) && !identical(settings$genes, prepared$genes))) {
    stop('Prepared cell/gene metadata do not match the fitted settings.', call. = FALSE)
  }
  max_treedepth <- settings$max_treedepth
  if (length(max_treedepth) != 1L || !is.numeric(max_treedepth) ||
      !is.finite(max_treedepth) || max_treedepth < 1) {
    stop('Fitted settings must contain a valid max_treedepth.', call. = FALSE)
  }
  output_dir <- model_fit$output_dir
  if (!is.character(output_dir) || length(output_dir) != 1L || is.na(output_dir) || !nzchar(output_dir)) {
    stop('model_fit must contain one output directory.', call. = FALSE)
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  output_dir <- normalizePath(output_dir, winslash = '/', mustWork = TRUE)
  extracted <- stats::setNames(vector('list', length(versions)), versions)
  for (v in versions) {
    fit <- fits[[v]]
    if (is.null(fit) || !is.function(fit$summary) || !is.function(fit$draws) ||
        !is.function(fit$diagnostic_summary)) {
      stop('Each posterior fit needs summary(), draws() and diagnostic_summary() methods.', call. = FALSE)
    }
    extracted[[v]] <- .pa_extract(fit, prepared, v, max_treedepth,
                                  keep_draws = details && save_activity_draws)
    if (!details) next
    folder <- file.path(output_dir, v)
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(extracted[[v]]$activity, file.path(folder, 'activity.csv'), row.names = FALSE)
    utils::write.csv(extracted[[v]]$gene_parameters, file.path(folder, 'gene_parameters.csv'), row.names = FALSE)
    utils::write.csv(extracted[[v]]$parameter_summary, file.path(folder, 'parameter_summary.csv'), row.names = FALSE)
    utils::write.csv(extracted[[v]]$diagnostics, file.path(folder, 'diagnostics.csv'), row.names = FALSE)
    if (save_activity_draws) saveRDS(extracted[[v]]$activity_draws, file.path(folder, 'activity_draws.rds'))
  }
  activity <- do.call(rbind, lapply(extracted, `[[`, 'activity'))
  genes <- do.call(rbind, lapply(extracted, `[[`, 'gene_parameters'))
  diagnostics <- do.call(rbind, lapply(extracted, `[[`, 'diagnostics'))
  rownames(activity) <- rownames(genes) <- rownames(diagnostics) <- NULL
  result <- structure(list(activity = activity, gene_parameters = genes,
    gene_weights = prepared$gene_weights, diagnostics = diagnostics, settings = settings,
    output_dir = output_dir), class = c('topobpa_fit', 'list'))
  if (!details) {
    # Return the same table formerly written to parameter_summary.csv, at
    # full precision. Drop live CmdStan fits before processing another pathway.
    tables <- lapply(extracted, '[[', 'parameter_summary')
    result$parameter_summary <- if (length(tables) == 1L) tables[[1L]] else tables
    result$output_dir <- NULL
    return(result)
  }
  utils::write.csv(activity, file.path(output_dir, 'activity.csv'), row.names = FALSE)
  utils::write.csv(genes, file.path(output_dir, 'gene_parameters.csv'), row.names = FALSE)
  utils::write.csv(diagnostics, file.path(output_dir, 'diagnostics.csv'), row.names = FALSE)
  saveRDS(result, file.path(output_dir, 'result.rds'))
  result$fits <- fits
  message('Recovered single-cell activity under: ', output_dir)
  result
}
