# Source and compilation cache are resolved at fit time, never on package load.
.pa_compile_model <- function(version, cache_dir = NULL, stan_dir = NULL) {
  .pa_need('cmdstanr')
  if (is.null(stan_dir)) stan_dir <- system.file('stan', package = 'TopoBPA', mustWork = TRUE)
  source_file <- file.path(stan_dir, paste0('pathway_', version, '.stan'))
  if (!file.exists(source_file)) stop('Stan source missing: ', source_file, call. = FALSE)
  if (is.null(cache_dir)) {
    cache_dir <- getOption('TopoBPA.cache_dir', file.path(tools::R_user_dir('TopoBPA', 'cache'), 'stan'))
  }
  if (length(cache_dir) != 1L || is.na(cache_dir) || !nzchar(cache_dir)) {
    stop('cache_dir must be one writable directory path.', call. = FALSE)
  }
  # Both the model and CmdStan build identify reusable compiled artifacts.
  source_hash <- unname(tools::md5sum(source_file))
  cmdstan_version <- as.character(cmdstanr::cmdstan_version())
  folder <- file.path(cache_dir, paste0('cmdstan-', cmdstan_version), source_hash)
  if (!dir.exists(folder) && !dir.create(folder, recursive = TRUE, showWarnings = FALSE)) {
    stop('Could not create the writable Stan cache: ', folder, call. = FALSE)
  }
  folder <- normalizePath(folder, winslash = '/', mustWork = TRUE)
  model_file <- file.path(folder, basename(source_file))
  if (!file.exists(model_file) || !identical(unname(tools::md5sum(model_file)), source_hash)) {
    if (!file.copy(source_file, model_file, overwrite = TRUE)) {
      stop('Could not copy Stan source into the writable model cache.', call. = FALSE)
    }
  }
  list(model = cmdstanr::cmdstan_model(model_file, cpp_options = list(O = 1)),
       source = model_file)
}

.pa_sample_model <- function(compiled, data, init, output_dir, seed, chains,
                             parallel_chains, iter_warmup, iter_sampling,
                             adapt_delta, max_treedepth, refresh) {
  compiled$model$sample(data = data, init = init, seed = seed, chains = chains,
    parallel_chains = min(chains, parallel_chains), iter_warmup = iter_warmup,
    iter_sampling = iter_sampling, adapt_delta = adapt_delta,
    max_treedepth = max_treedepth, refresh = refresh, output_dir = output_dir)
}
