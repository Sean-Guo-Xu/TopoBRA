#' Infer pathway activities with automatic model selection
#'
#' Main entry point. A pathway igraph selects the PageRank-weighted Stan model;
#' a character gene vector selects the ordinary unweighted model. A mixed KEGG
#' list is processed element by element using the same full count matrix.
#'
#' @param counts Raw nonnegative integer expression counts, genes by cells.
#' @param pathways One igraph, one character gene vector, or a named mixed list
#'   of these objects, such as the result of [download_kegg()].
#' @param iter_sampling Retained posterior iterations per chain, excluding warmup.
#' @param iter_warmup Warmup iterations per chain.
#' @param chains Number of MCMC chains per pathway.
#' @param parallel_chains Concurrent chains when fitting one pathway at a time.
#' @param cores Total sampling budget, default 4. Multi-worker runs dispatch
#'   individual chains in pathway order.
#' @param output_dir Default directory for results.RData.
#' @param output_file Path to a single .rds or .RData dataset file. Read .rds
#'   with readRDS() or load .RData to obtain the named list results. A supplied
#'   path overrides output_dir. A matching _diagnostics.csv is updated after
#'   each completed pathway. Set to NULL for the legacy detailed directory.
#' @param resume Reuse completed pathways from output_file (default TRUE).
#'   Set FALSE without rerun to start a new file. Detailed output is unaffected.
#' @param rerun Refit and replace saved pathways supplied in this call.
#'   By default, existing pathway IDs are skipped. New IDs are always fitted.
#' @param batch Optional technical batch labels, one per cell.
#' @param size_factors Optional positive sequencing-depth factors, one per cell.
#' @param anchor_gene A common sign-anchor gene or a named vector with one anchor
#'   per pathway. NULL selects a variable retained gene separately per pathway.
#' @param lambda PageRank evidence mixing strength for graph inputs.
#' @param min_cells_expressed Minimum nonzero cells per retained gene.
#' @param seed Nonnegative seed for reproducible MCMC and initial values.
#' @param refresh CmdStan iteration interval for per-chain console progress.
#'   Set to zero to hide iteration updates.
#' @param ... Additional named arguments to [fit_pathway_activity()], such as
#'   annotation_db, adapt_delta, cache_dir or save_activity_draws. The automatic
#'   version selection cannot be overridden through this entry point.
#' @return A `topobpa_collection` list with `activity` (pathways by cells,
#'   posterior medians of positive Z), `activity_summary` (long intervals),
#'   `pathways` (individual topobpa_fit objects), gene weights, diagnostics
#'   and `diagnostics_file` (the path of the pathway-level CSV report).
#' @export
#' @examples
#' \dontrun{
#' kegg <- download_kegg('hsa', pathway_ids = c('hsa04630', 'hsa00010'))
#' result <- TopoBPA(counts, kegg, iter_sampling = 1000, iter_warmup = 1000)
#' result$activity
#' }
TopoBPA <- function(counts, pathways, iter_sampling = 500L, iter_warmup = 500L,
                    chains = 4L, parallel_chains = 1L,
                    output_dir = 'topobpa_results', batch = NULL,
                    size_factors = NULL, anchor_gene = NULL, lambda = 0.5,
                    min_cells_expressed = 5L, seed = 20261204L, cores = 4L,
                    refresh = 100L, output_file = file.path(output_dir, 'results.RData'),
                    resume = TRUE, rerun = FALSE, ...) {
  .pa_need('Matrix')
  for (arg in c('iter_sampling', 'iter_warmup', 'chains', 'parallel_chains', 'seed', 'cores', 'refresh')) {
    value <- get(arg)
    minimum <- if (arg %in% c('iter_warmup', 'seed', 'refresh')) 0 else 1
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < minimum || value > .Machine$integer.max || value != as.integer(value)) {
      stop(arg, ' must be an integer of at least ', minimum, '.', call. = FALSE)
    }
  }
  cores <- as.integer(cores)
  parallel_chains <- as.integer(min(chains, parallel_chains, cores))
  if (!is.character(output_dir) || length(output_dir) != 1L || is.na(output_dir) || !nzchar(output_dir)) {
    stop('output_dir must be one directory path.', call. = FALSE)
  }
  is_pathway <- function(x) inherits(x, 'igraph') || is.character(x)
  pathway_id <- function(x, index) {
    id <- if (inherits(x, 'igraph')) igraph::graph_attr(x, 'pathway_id') else attr(x, 'pathway_id')
    if (!is.character(id) || length(id) != 1L || is.na(id) || !nzchar(id)) paste0('pathway_', index) else id
  }
  if (is_pathway(pathways)) {
    pathways <- stats::setNames(list(pathways), pathway_id(pathways, 1L))
  } else if (!is.list(pathways) || !length(pathways) ||
             !all(vapply(pathways, is_pathway, logical(1L)))) {
    stop('pathways must be an igraph, a gene character vector, or a list of these objects.', call. = FALSE)
  }
  if (is.null(names(pathways))) {
    names(pathways) <- vapply(seq_along(pathways), function(i) pathway_id(pathways[[i]], i), character(1L))
  }
  ids <- names(pathways)
  if (anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids)) {
    stop('Pathway names must be unique and nonempty.', call. = FALSE)
  }
  for (i in seq_along(pathways)) if (is.character(pathways[[i]]) &&
      (!length(pathways[[i]]) || anyNA(pathways[[i]]) || any(!nzchar(trimws(pathways[[i]]))))) {
    stop('Pathway ', ids[i], ' has an empty or invalid gene vector.', call. = FALSE)
  }
  if (!is.null(anchor_gene)) {
    if (!is.character(anchor_gene) || !length(anchor_gene) || anyNA(anchor_gene) || any(!nzchar(anchor_gene))) {
      stop('anchor_gene must contain nonempty gene names.', call. = FALSE)
    }
    if (!is.null(names(anchor_gene))) {
      if (anyDuplicated(names(anchor_gene)) || !all(ids %in% names(anchor_gene))) {
        stop('Named anchor_gene values must cover the pathway names.', call. = FALSE)
      }
    } else if (length(anchor_gene) != 1L) {
      stop('Use one common anchor_gene or a named vector of pathway anchors.', call. = FALSE)
    }
  }
  extra <- list(...)
  protected <- c('version', 'pathway_graph', 'counts', 'output_dir', 'batch',
    'size_factors', 'anchor_gene', 'lambda', 'min_cells_expressed', 'seed',
    'chains', 'parallel_chains', 'iter_warmup', 'iter_sampling', 'save_details')
  if (length(extra) && (is.null(names(extra)) || any(!nzchar(names(extra))) || anyDuplicated(names(extra)))) {
    stop('Additional fitting arguments must have unique names.', call. = FALSE)
  }
  if (any(names(extra) %in% protected)) {
    stop('Main-function routing and explicit arguments cannot be overridden through ...; version is automatic.', call. = FALSE)
  }
  unknown <- setdiff(names(extra), names(formals(fit_pathway_activity)))
  if (length(unknown)) stop('Unknown fitting arguments: ', paste(unknown, collapse = ', '), call. = FALSE)
  compact <- !is.null(output_file)
  if (!isTRUE(resume) && !isFALSE(resume)) stop('resume must be TRUE or FALSE.')
  if (!isTRUE(rerun) && !isFALSE(rerun)) stop('rerun must be TRUE or FALSE.')
  if (compact) {
    if (!is.character(output_file) || length(output_file) != 1L || is.na(output_file) ||
        dir.exists(output_file)) {
      stop('output_file must be a single file path or NULL.', call. = FALSE)
    }
    output_format <- tolower(tools::file_ext(output_file))
    if (!output_format %in% c('rds', 'rdata')) {
      stop('output_file must be a file path ending in .rds or .RData, or NULL.', call. = FALSE)
    }
    for (flag in c('save_fit', 'save_activity_draws')) {
      if (flag %in% names(extra) && !isFALSE(extra[[flag]])) {
        stop('Use output_file = NULL for detailed output with ', flag, '.', call. = FALSE)
      }
      extra[[flag]] <- FALSE
    }
    extra$save_details <- FALSE
    output_dir <- dirname(output_file)
  }
  counts <- .pa_counts(counts)
  # Compute default depth once on ALL expression genes, shared across pathways.
  if (is.null(size_factors)) size_factors <- .pa_col_sums(counts)
  if (!dir.exists(output_dir) && !dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)) {
    stop('Could not create output_dir.', call. = FALSE)
  }
  output_dir <- normalizePath(output_dir, winslash = '/', mustWork = TRUE)
  work_dir <- output_dir
  if (compact) {
    output_file <- file.path(output_dir, basename(output_file))
    work_dir <- tempfile('topobpa-')
    if (!dir.create(work_dir)) stop('Could not create a temporary sampling directory.')
    on.exit(unlink(work_dir, recursive = TRUE, expand = FALSE), add = TRUE)
  }
  jobs <- lapply(seq_along(pathways), function(i) {
    id <- ids[i]
    version <- if (inherits(pathways[[i]], 'igraph')) 'weighted' else 'unweighted'
    anchor <- if (is.null(anchor_gene)) NULL else if (is.null(names(anchor_gene))) anchor_gene else unname(anchor_gene[[id]])
    folder <- paste0(sprintf('%03d_', i), gsub('[^[:alnum:]_.-]', '_', id))
    fit_args <- c(list(pathway_graph = pathways[[i]], counts = counts, version = version,
      output_dir = file.path(work_dir, folder), batch = batch, size_factors = size_factors,
      anchor_gene = anchor, lambda = lambda, min_cells_expressed = min_cells_expressed,
      seed = seed, chains = chains, parallel_chains = parallel_chains, refresh = refresh,
      iter_warmup = iter_warmup, iter_sampling = iter_sampling), extra)
    list(id = id, index = i, total = length(pathways), args = fit_args)
  })
  fitted <- stats::setNames(vector('list', length(ids)), ids)
  diagnostics_file <- file.path(output_dir, 'diagnostics.csv')
  pending <- ids
  if (compact) {
    # An explicit rerun choice always merges by ID, even with legacy resume = FALSE.
    merge_existing <- resume || !missing(rerun)
    checkpoint <- .pa_checkpoint(jobs, ids, output_file, output_format, merge_existing, rerun)
    diagnostics_file <- paste0(tools::file_path_sans_ext(output_file), '_diagnostics.csv')
    restored <- checkpoint$restored
    if (length(restored)) {
      fitted[names(restored)] <- restored
      pending <- setdiff(ids, names(restored))
      jobs <- jobs[ids %in% pending]
      message('Restored ', length(restored), '/', length(ids), ' pathways from ', output_file)
    }
  }
  # Recreate a missing or stale report even when all pathways were restored.
  diagnostic_rows <- if (compact) checkpoint$diagnostics else lapply(fitted, `[[`, 'diagnostics')
  if (length(pending) < length(ids)) .pa_write_diagnostics(diagnostic_rows, diagnostics_file)
  on_pathway <- function(id, fit) {
    if (compact) checkpoint$save(id, fit)
    diagnostic_rows[[id]] <<- fit$diagnostics
    .pa_write_diagnostics(diagnostic_rows, diagnostics_file)
  }
  # A multi-pathway run may have just one unfinished pathway. Keep its
  # chains on the same scheduler as the original run.
  workers <- min(length(jobs), cores %/% parallel_chains)
  if (length(jobs)) {
    fitted[pending] <- if (length(ids) == 1L || cores %/% parallel_chains == 1L) {
      lapply(jobs, function(job) {
        fit <- .pa_run_pathway(job)
        on_pathway(job$id, fit)
        fit
      })
    } else {
      .pa_parallel_pathways(jobs, workers, cores, on_pathway)
    }
  }
  activity <- do.call(rbind, lapply(fitted, .pa_scores, cells = colnames(counts)))
  rownames(activity) <- ids
  names(dimnames(activity)) <- c('pathway_id', 'cell_id')
  summaries <- do.call(rbind, lapply(seq_along(fitted), function(i) {
    data.frame(pathway_id = ids[i], fitted[[i]]$activity, row.names = NULL, check.names = FALSE)
  }))
  diagnostics <- .pa_diagnostics_table(lapply(fitted, `[[`, 'diagnostics'))
  rownames(summaries) <- NULL
  result <- structure(list(activity = activity, activity_summary = summaries,
    pathways = fitted, gene_weights = lapply(fitted, `[[`, 'gene_weights'),
    diagnostics = diagnostics, settings = list(iter_sampling = iter_sampling,
      iter_warmup = iter_warmup, chains = chains, parallel_chains = parallel_chains,
      cores = cores, pathway_workers = workers, seed = seed, model_selection = 'input type'),
    output_dir = output_dir, output_file = output_file, diagnostics_file = diagnostics_file),
    class = c('topobpa_collection', 'list'))
  if (compact) return(result)
  utils::write.csv(activity, file.path(output_dir, 'activity.csv'), row.names = TRUE)
  utils::write.csv(summaries, file.path(output_dir, 'activity_summary.csv'), row.names = FALSE)
  saved <- result
  saved$pathways <- lapply(saved$pathways, function(x) {x$fits <- NULL; x})
  saveRDS(saved, file.path(output_dir, 'result.rds'))
  result
}

#' Prepare, fit and recover one pathway's cell activities
#'
#' Convenience entry point composing the three workflow scripts. For explicit
#' control of each stage use [prepare_pathway_data()], [fit_pathway_model()] and
#' [recover_activity()]. Auto selects weighted for networks and unweighted for
#' gene vectors. Version both remains available for direct model comparisons.
#' @inheritParams prepare_pathway_data
#' @inheritParams fit_pathway_model
#' @param counts Raw counts, or NULL when supplying topobpa_data.
#' @param save_activity_draws Whether to save posterior activity draws.
#' @return A topobpa_fit object with per-cell posterior summaries and diagnostics.
#' @export
fit_pathway_activity <- function(pathway_graph, counts = NULL, batch = NULL, size_factors = NULL,
    version = c('auto', 'weighted', 'unweighted', 'both'), gene_id_map = NULL, annotation_db = NULL,
    anchor_gene = NULL, output_dir = 'topobpa_results',
    chains = 4L, parallel_chains = 1L, iter_warmup = 500L, iter_sampling = 500L,
    lambda = 0.5, evidence_temperature = 1, seed = 20261204L,
    adapt_delta = 0.95, max_treedepth = 12L, refresh = 100L,
    min_cells_expressed = 5L, min_genes = 2L, damping = 0.85,
    max_dense_elements = 5e7, alpha_prior_mean = NULL, alpha_prior_sd = 2.5,
    beta_scale_prior = 1, batch_prior_sd = 0.5,
    log_phi_prior_mean = log(5), log_phi_prior_sd = 1.5,
    cmdstan_path = NULL, stan_dir = NULL, save_fit = TRUE,
    save_activity_draws = TRUE, cache_dir = NULL, save_details = TRUE) {
  version <- match.arg(version)
  if (inherits(pathway_graph, 'topobpa_data')) {
    if (!is.null(counts)) stop('Omit counts when supplying prepared topobpa_data.')
    prepared <- pathway_graph
  } else {
    prepared <- prepare_pathway_data(pathway_graph, counts, batch, size_factors,
      gene_id_map, annotation_db, anchor_gene, lambda, damping, min_cells_expressed,
      min_genes, max_dense_elements, alpha_prior_mean, alpha_prior_sd,
      beta_scale_prior, batch_prior_sd, log_phi_prior_mean, log_phi_prior_sd)
  }
  sampled <- fit_pathway_model(prepared, version = version, output_dir = output_dir,
    chains = chains, parallel_chains = parallel_chains, iter_warmup = iter_warmup,
    iter_sampling = iter_sampling, evidence_temperature = evidence_temperature,
    seed = seed, adapt_delta = adapt_delta, max_treedepth = max_treedepth,
    refresh = refresh, cmdstan_path = cmdstan_path, stan_dir = stan_dir,
    save_fit = save_fit, cache_dir = cache_dir, save_details = save_details)
  recover_activity(sampled, save_activity_draws = save_activity_draws)
}
