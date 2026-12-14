# Model fitting only. Input preparation and posterior recovery live separately.
.pa_cmdstan_version <- function() as.character(cmdstanr::cmdstan_version())

.pa_initial_values <- function(prepared, chains, seed) {
  rng_exists <- exists('.Random.seed', envir = .GlobalEnv, inherits = FALSE)
  if (rng_exists) rng_state <- get('.Random.seed', envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (rng_exists) assign('.Random.seed', rng_state, envir = .GlobalEnv)
    else if (exists('.Random.seed', envir = .GlobalEnv, inherits = FALSE)) rm('.Random.seed', envir = .GlobalEnv)
  }, add = TRUE)
  d <- prepared$stan_data
  x <- t(log1p(sweep(prepared$counts, 2L, prepared$size_factors, '/')))
  if (d$B > 1L) for (b in seq_len(d$B)) x[prepared$batch == levels(prepared$batch)[b], ] <-
    sweep(x[prepared$batch == levels(prepared$batch)[b], , drop = FALSE], 2L,
          colMeans(x[prepared$batch == levels(prepared$batch)[b], , drop = FALSE]), '-')
  u0 <- tryCatch(as.numeric(stats::prcomp(x, center = TRUE, rank. = 1L)$x[, 1L]),
                 error = function(e) rep(0, d$C))
  if (!is.finite(stats::sd(u0)) || stats::sd(u0) < 1e-8) {
    u0 <- as.numeric(scale(log1p(prepared$counts[d$anchor_gene, ])))
  }
  if (anyNA(u0) || any(!is.finite(u0))) u0 <- seq(-1, 1, length.out = d$C)
  u0 <- as.numeric(scale(u0))
  if (sum(u0 * (x[, d$anchor_gene] - mean(x[, d$anchor_gene]))) < 0) u0 <- -u0
  loading <- as.numeric(crossprod(u0, sweep(x, 2L, colMeans(x), '-')) / sum(u0^2))
  loading <- pmax(-1, pmin(1, loading))
  loading[d$anchor_gene] <- max(0.1, loading[d$anchor_gene])
  set.seed(seed)
  lapply(seq_len(chains), function(i) {
    init <- list(u = u0 + stats::rnorm(d$C, 0, 0.03),
    alpha = d$alpha_prior_mean - 0.5 * loading^2, beta_scale = 0.5,
    beta_anchor_raw = loading[d$anchor_gene] / 0.5,
    beta_free_raw = loading[-d$anchor_gene] / 0.5,
    log_phi = rep(d$log_phi_prior_mean, d$G))
    # JSON cannot preserve the dimensions of a zero-row matrix. Let Stan
    # initialize the empty parameter when there is only the reference batch.
    if (d$B > 1L) init$batch_free <- matrix(0, d$B - 1L, d$G)
    init
  })
}

#' Fit prepared pathway data using CmdStanR
#'
#' This function only fits the model. Use [prepare_pathway_data()] first and
#' [recover_activity()] afterward, or call the main [TopoBPA()] function.
#' Automatic selection uses the original pathway input type retained during
#' preparation: network inputs use the weighted model and gene vectors use the
#' unweighted model. Explicit versions remain available for method comparison.
#'
#' @param prepared A `topobpa_data` object from [prepare_pathway_data()].
#' @param version Automatic model selection, a weighted or unweighted model,
#'   or both versions for an explicit comparison.
#' @param output_dir Directory for prepared inputs, chain outputs and fit files.
#' @param chains Number of MCMC chains.
#' @param parallel_chains Maximum simultaneous chains. Defaults to one.
#' @param iter_warmup Warmup iterations per chain.
#' @param iter_sampling Retained sampling iterations per chain, excluding warmup.
#' @param evidence_temperature Positive weighted-likelihood multiplier; not used
#'   by the ordinary unweighted model.
#' @param seed Nonnegative random seed for Stan and reproducible initial values.
#' @param adapt_delta NUTS target acceptance rate strictly between zero and one.
#' @param max_treedepth Maximum positive NUTS tree depth.
#' @param refresh Progress interval; zero suppresses iteration progress messages.
#' @param cmdstan_path Optional CmdStan installation directory. The previous
#'   CmdStanR setting is restored on exit.
#' @param stan_dir Optional directory of model sources; installed package sources
#'   are used by default.
#' @param save_fit Whether to save each CmdStanMCMC object in its model directory.
#' @param save_details Write detailed pathway files and retain live fits after
#'   recovery. TopoBPA disables this for single-file output. Low-level calls
#'   still need an output directory for CmdStan's chain files.
#' @param cache_dir Writable compiled-model cache, or `NULL` for the package cache.
#' @return A `topobpa_model_fit` list with raw `fits`, `prepared` data, `settings`,
#'   and `output_dir`. It does not contain recovered posterior activity summaries.
#' @export
#' @examples
#' \dontrun{
#' prepared <- prepare_pathway_data(graph, counts, anchor_gene = "STAT1")
#' sampled <- fit_pathway_model(prepared, iter_sampling = 1000)
#' result <- recover_activity(sampled)
#' }
fit_pathway_model <- function(prepared, version = c('auto', 'weighted', 'unweighted', 'both'),
    output_dir = 'topobpa_results', chains = 4L, parallel_chains = 1L,
    iter_warmup = 500L, iter_sampling = 500L, evidence_temperature = 1,
    seed = 20261204L, adapt_delta = 0.95, max_treedepth = 12L, refresh = 100L,
    cmdstan_path = NULL, stan_dir = NULL, save_fit = TRUE, cache_dir = NULL,
    save_details = TRUE) {
  if (!inherits(prepared, 'topobpa_data') || !is.list(prepared) ||
      !all(c('stan_data', 'counts', 'cells', 'genes', 'gene_weights') %in% names(prepared))) {
    stop('prepared must be a topobpa_data object from prepare_pathway_data().', call. = FALSE)
  }
  requested_version <- match.arg(version)
  version <- requested_version
  if (version == 'auto') {
    version <- prepared$model_version
    if (is.null(version) && !is.null(prepared$input_type)) {
      if (prepared$input_type %in% c('igraph', 'graph', 'network')) version <- 'weighted'
      if (prepared$input_type %in% c('character', 'gene_set', 'genes', 'vector')) version <- 'unweighted'
    }
    if (length(version) != 1L || !version %in% c('weighted', 'unweighted')) {
      stop('Prepared data lack the original pathway type. Re-prepare the data or specify version explicitly.',
           call. = FALSE)
    }
  }
  for (name in c('chains', 'parallel_chains', 'iter_sampling')) {
    value <- get(name)
    if (length(value) != 1L || !is.numeric(value) || !is.finite(value) ||
        value < 1 || value > .Machine$integer.max || value != as.integer(value)) {
      stop(name, ' must be a positive integer.', call. = FALSE)
    }
  }
  if (length(iter_warmup) != 1L || !is.numeric(iter_warmup) || !is.finite(iter_warmup) ||
      iter_warmup < 0 || iter_warmup > .Machine$integer.max || iter_warmup != as.integer(iter_warmup)) {
    stop('iter_warmup must be a nonnegative integer.', call. = FALSE)
  }
  if (length(evidence_temperature) != 1L || !is.numeric(evidence_temperature) ||
      !is.finite(evidence_temperature) || evidence_temperature <= 0) stop('evidence_temperature must be positive.')
  if (length(adapt_delta) != 1L || !is.numeric(adapt_delta) || !is.finite(adapt_delta) ||
      adapt_delta <= 0 || adapt_delta >= 1) stop('adapt_delta must be strictly between zero and one.')
  if (length(max_treedepth) != 1L || !is.numeric(max_treedepth) || !is.finite(max_treedepth) ||
      max_treedepth < 1 || max_treedepth > .Machine$integer.max || max_treedepth != as.integer(max_treedepth)) {
    stop('max_treedepth must be a positive integer.')
  }
  if (length(refresh) != 1L || !is.numeric(refresh) || !is.finite(refresh) ||
      refresh < 0 || refresh > .Machine$integer.max || refresh != as.integer(refresh)) {
    stop('refresh must be a nonnegative integer.')
  }
  if (length(seed) != 1L || !is.numeric(seed) || !is.finite(seed) || seed < 0 ||
      seed > .Machine$integer.max || seed != as.integer(seed)) stop('seed must be a nonnegative R integer.')
  if (!is.character(output_dir) || length(output_dir) != 1L || is.na(output_dir) || !nzchar(output_dir)) {
    stop('output_dir must be one directory path.')
  }
  if (!is.logical(save_fit) || length(save_fit) != 1L || is.na(save_fit)) stop('save_fit must be TRUE or FALSE.')
  if (!isTRUE(save_details) && !isFALSE(save_details)) stop('save_details must be TRUE or FALSE.')
  .pa_need(c('cmdstanr', 'posterior'))
  if (!is.null(cmdstan_path)) {
    previous_cmdstan_path <- tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)
    cmdstanr::set_cmdstan_path(cmdstan_path)
    on.exit(cmdstanr::set_cmdstan_path(previous_cmdstan_path), add = TRUE)
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  output_dir <- normalizePath(output_dir, winslash = '/', mustWork = TRUE)
  if (save_details) {
    utils::write.csv(prepared$gene_weights, file.path(output_dir, 'gene_weights.csv'), row.names = FALSE)
    utils::write.csv(prepared$graph_weights, file.path(output_dir, 'graph_node_pagerank.csv'), row.names = FALSE)
    utils::write.csv(prepared$gene_mapping, file.path(output_dir, 'gene_id_mapping.csv'), row.names = FALSE)
    saveRDS(prepared, file.path(output_dir, 'prepared_inputs.rds'))
  }
  versions <- if (version == 'both') c('unweighted', 'weighted') else version
  fits <- stats::setNames(vector('list', length(versions)), versions)
  inits <- .pa_initial_values(prepared, chains, seed)
  for (v in versions) {
    compiled <- .pa_worker_models[[v]]
    if (is.null(compiled)) {
      compiled <- .pa_compile_model(v, cache_dir = cache_dir, stan_dir = stan_dir)
    }
    data <- prepared$stan_data
    if (v == 'weighted') {
      data$gene_weights <- prepared$gene_weights$weight_weighted
      data$evidence_temperature <- evidence_temperature
    }
    folder <- file.path(output_dir, v)
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    message('Fitting ', v, ': ', data$G, ' genes, ', data$C, ' cells, ', chains, ' chains.')
    fits[[v]] <- .pa_sample_model(compiled, data = data, init = inits, output_dir = folder,
      seed = seed, chains = chains, parallel_chains = parallel_chains,
      iter_warmup = iter_warmup, iter_sampling = iter_sampling, adapt_delta = adapt_delta,
      max_treedepth = max_treedepth, refresh = refresh)
    if (save_details && save_fit) fits[[v]]$save_object(file.path(folder, 'fit.rds'))
  }
  settings <- list(version = version, requested_version = requested_version,
    lambda = prepared$lambda, evidence_temperature = evidence_temperature,
    anchor_gene = prepared$anchor_gene, chains = chains, parallel_chains = min(chains, parallel_chains),
    iter_warmup = iter_warmup, iter_sampling = iter_sampling, seed = seed,
    adapt_delta = adapt_delta, max_treedepth = max_treedepth,
    batch_levels = levels(prepared$batch), gene_count = length(prepared$genes),
    cell_count = length(prepared$cells), cells = prepared$cells, genes = prepared$genes,
    input_type = prepared$input_type, alpha_prior_center = prepared$alpha_center_source,
    cmdstan_version = .pa_cmdstan_version(),
    note = 'Z is relative latent transcriptional activity; weighted intervals are generalized-posterior intervals, not automatically calibrated functional-activity probabilities.')
  settings$save_details <- save_details
  if (save_details) {
    utils::capture.output(utils::sessionInfo(), file = file.path(output_dir, 'sessionInfo.txt'))
  }
  structure(list(fits = fits, prepared = prepared, settings = settings, output_dir = output_dir),
            class = c('topobpa_model_fit', 'list'))
}
