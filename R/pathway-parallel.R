# Compiled models live in private PSOCK workers. The coordinator owns
# compilation and uses a temporary planning adapter for multi-chain jobs.
.pa_worker_models <- new.env(parent = emptyenv())

.pa_announce_pathway <- function(job) {
  message('Pathway ', job$index, '/', job$total, ': ', job$id, ' (', job$args$version, ').')
}

.pa_sample_chain <- function(job) {
  model <- .pa_worker_models[[job$version]]$model
  fit <- tryCatch(do.call(model$sample, job$args), error = function(e) {
    # On Windows concurrent grep/fread processes can fail *after* CmdStan
    # has closed its output. Defer reading only a completed file from this
    # exact attempt. Sampling errors and truncated files must still fail.
    if (.Platform$OS.type != 'windows' ||
        !grepl('External command failed.*fread', conditionMessage(e))) stop(e)
    path <- file.path(job$args$output_dir, paste0(job$args$output_basename, '-', job$chain, '.csv'))
    if (!file.exists(path)) stop(e)
    con <- file(path, 'rb')
    on.exit(close(con))
    seek(con, max(0, file.size(path) - 512))
    if (!grepl('seconds (Total)', readChar(con, 512L, useBytes = TRUE), fixed = TRUE)) stop(e)
    message('Deferring CSV read for ', job$id, ' chain ', job$chain)
    path
  })
  if (is.character(fit)) return(fit)
  csv <- fit$output_files()
  if (length(csv) != 1L || !file.exists(csv) || any(fit$return_codes() != 0L)) {
    stop('CmdStan did not return one successful chain.')
  }
  csv
}

.pa_run_pathway <- function(job) {
  # CmdStanR prints iterations with cat(). Keep the normal workers.log and
  # copy stdout to a private stream so concurrent chains cannot mix labels.
  if (!is.null(job$progress_file)) {
    sink(job$progress_file, split = TRUE)
    on.exit(sink(), add = TRUE)
  }
  if (!is.null(job$chain)) {
    message('Worker ', Sys.getpid(), ' started pathway ', job$id, ' chain ', job$chain)
    return(tryCatch(.pa_sample_chain(job), error = function(e) {
      stop('Pathway ', job$id, ', chain ', job$chain, ': ', conditionMessage(e), call. = FALSE)
    }))
  }
  if (inherits(job$args$pathway_graph, 'topobpa_data')) {
    message('Worker ', Sys.getpid(), ' started pathway ', job$id)
  } else .pa_announce_pathway(job)
  tryCatch(do.call(fit_pathway_activity, job$args), error = function(e) {
    stop('Pathway ', job$id, ': ', conditionMessage(e), call. = FALSE)
  })
}

# clusterApplyLB obtains x[[i]] in the coordinator as each worker becomes
# available. Prepare just that pathway, never serializing the full expression
# matrix or holding a dense input for every queued pathway simultaneously.
.pa_prepare_job <- function(job) {
  .pa_announce_pathway(job)
  args <- job$args
  prep <- intersect(names(args), names(formals(prepare_pathway_data)))
  prepared <- tryCatch(do.call(prepare_pathway_data, args[prep]), error = function(e) {
    stop('Pathway ', job$id, ': ', conditionMessage(e), call. = FALSE)
  })
  job$args <- c(list(pathway_graph = prepared), args[!names(args) %in% prep])
  job
}

# Reuse fit_pathway_model's validation, weights, initialization, settings and
# input files. Capture its sample arguments instead of launching all chains.
# The actual CmdStan models are already installed on the worker processes.
.pa_chain_plan <- function(job, slots) {
  args <- job$args
  version <- args$version
  previous <- .pa_worker_models[[version]]
  on.exit({
    if (is.null(previous)) rm(list = version, envir = .pa_worker_models)
    else .pa_worker_models[[version]] <- previous
  }, add = TRUE)
  .pa_worker_models[[version]] <- list(model = list(sample = function(...) list(...)))
  fit_args <- args[intersect(names(args), names(formals(fit_pathway_model)))]
  fit_args$parallel_chains <- min(args$chains, slots)
  fit_args$save_fit <- FALSE
  plan <- do.call(fit_pathway_model, c(list(prepared = args$pathway_graph), fit_args))
  spec <- plan$fits[[version]]
  if (isFALSE(plan$settings$save_details)) {
    # Keep only the fields recovery needs until all chains are available.
    # Counts, graph and dense Stan inputs can be large across many pathways.
    keep <- c('cells', 'genes', 'gene_weights')
    info <- structure(plan$prepared[keep], class = 'topobpa_data')
    info$stan_data <- plan$prepared$stan_data[c('B', 'C', 'G')]
    plan$prepared <- info
  } else {
    plan$prepared <- NULL
  }
  # All chains share this immutable input. Never send a full count matrix
  # once per chain or compute chain 1's initialization repeatedly.
  input <- tempfile('topobpa-data-', fileext = '.json')
  cmdstanr::write_stan_json(spec$data, input)
  spec$data <- input
  spec$chains <- spec$parallel_chains <- 1L
  spec['diagnostics'] <- list(NULL)  # diagnose the complete set of chains
  plan$fits <- NULL
  list(spec = spec, model_fit = plan, save_fit = !isFALSE(args$save_fit),
       save_draws = !isFALSE(args$save_activity_draws))
}

.pa_chain_job <- function(job, state, i) {
  k <- state$chain[i]
  # Queue positions can differ from the original indices after resuming.
  p <- state$pathway[i]
  if (k == 1L) {
    plan <- .pa_chain_plan(.pa_prepare_job(job), state$slots)
    state$inputs[p] <- plan$spec$data
    state$current <- plan$spec
    plan$spec <- NULL
    state$plans[[p]] <- plan
  }
  spec <- state$current
  spec$init <- spec$init[k]
  spec$chain_ids <- k
  spec$output_basename <- basename(tempfile(paste0('chain-', k, '-')))
  list(id = job$id, version = job$args$version, chain = k, args = spec)
}

# clusterApplyLB indexes the queue in dispatch order, irrespective of the
# order in which workers return. Only the current pathway's inits are kept.
`[[.topobpa_job_queue` <- function(x, i, ...) {
  job <- NextMethod()
  state <- attr(x, 'state')
  job <- if (is.null(state)) .pa_prepare_job(job) else .pa_chain_job(job, state, i)
  progress <- attr(x, 'progress')
  if (!is.null(progress)) {
    job$progress_file <- progress$files[i]
    progress$active <- c(progress$active, i)
  }
  job
}

# Read only newly written, complete lines. A poll can land between the
# individual writes of a single cat() call, including on Windows (CRLF).
.pa_chain_updates <- function(progress) {
  active <- progress$active
  sizes <- file.size(progress$files[active])
  for (k in which(sizes > progress$offset[active])) {
    i <- active[k]
    offset <- progress$offset[i]
    con <- file(progress$files[i], open = 'rb')
    bytes <- tryCatch({
      seek(con, offset)
      readBin(con, 'raw', n = sizes[k] - offset)
    }, finally = close(con))
    ends <- which(bytes == as.raw(10L))
    if (!length(ends)) next
    last <- ends[length(ends)]
    progress$offset[i] <- offset + last
    lines <- strsplit(rawToChar(bytes[seq_len(last)]), '\n', fixed = TRUE, useBytes = TRUE)[[1L]]
    lines <- grep('^Chain +[0-9]+ +(Iteration:|finished )', lines, value = TRUE, useBytes = TRUE)
    for (line in lines) {
      # A single-process CmdStanR call can print "Chain 1" for every chain.
      line <- sub('^Chain +[0-9]+ +', paste0('Chain ', progress$chain[i], '/',
                                           progress$chains, ' '), trimws(line))
      message('[', progress$ids[i], '] ', line)
    }
  }
  invisible(NULL)
}

# A receipt can finish at most one pathway. Let clusterApplyLB dispatch the
# next chain to the freed worker before recovering this one in the coordinator.
.pa_finish_ready <- function(progress) {
  p <- progress$ready
  if (is.null(p)) return(invisible(NULL))
  progress$ready <- NULL
  id <- progress$pathways[p]
  if (!is.null(progress$state)) {
    plan <- progress$state$plans[[p]]
    progress$fitted[[p]] <- tryCatch(
      .pa_collect_chains(plan, progress$chain_files[, p]),
      error = function(e) stop('Pathway ', id, ': ', conditionMessage(e), call. = FALSE))
    progress$state$plans[p] <- list(NULL)
  }
  if (!is.null(progress$on_pathway)) progress$on_pathway(id, progress$fitted[[p]])
  invisible(NULL)
}

# Track completions even when the user disables console iteration updates.
#' @importFrom parallel recvOneData
#' @export
recvOneData.topobpa_progress_cluster <- function(cl) {
  progress <- attr(cl, 'progress')
  .pa_finish_ready(progress)
  if (!is.null(progress$files)) {
    sockets <- lapply(cl, function(node) node$con)
    while (!any(socketSelect(sockets, timeout = 0.5))) .pa_chain_updates(progress)
  }
  result <- NextMethod()
  i <- result$value$tag
  if (!is.null(progress$files)) {
    .pa_chain_updates(progress)
    progress$active <- setdiff(progress$active, i)
  }
  if (isTRUE(result$value$success)) {
    p <- (i - 1L) %/% progress$chains + 1L
    if (is.null(progress$state)) {
      progress$fitted[[p]] <- result$value$value
    } else {
      progress$chain_files[progress$chain[i], p] <- result$value$value
    }
    progress$finished[p] <- progress$finished[p] + 1L
    if (progress$finished[p] == progress$chains) progress$ready <- p
    if (!is.null(progress$files)) {
      message('[', progress$ids[i], '] Chain ', progress$chain[i], '/', progress$chains,
              ' complete. Sampled ', sum(progress$finished), '/', length(progress$ids),
              ' chains, ', sum(progress$finished == progress$chains), '/',
              length(progress$finished), ' pathways.')
    }
  }
  result
}

.pa_compile_pathways <- function(jobs) {
  .pa_need(c('cmdstanr', 'posterior'))
  args <- jobs[[1L]]$args
  if (!is.null(args$cmdstan_path)) {
    previous <- tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)
    cmdstanr::set_cmdstan_path(args$cmdstan_path)
    on.exit(cmdstanr::set_cmdstan_path(previous), add = TRUE)
  }
  versions <- unique(vapply(jobs, function(job) job$args$version, character(1L)))
  models <- lapply(versions, .pa_compile_model, cache_dir = args$cache_dir,
                   stan_dir = args$stan_dir)
  list(path = cmdstanr::cmdstan_path(), models = stats::setNames(models, versions))
}

.pa_init_models <- function(compiled) {
  cmdstanr::set_cmdstan_path(compiled$path)
  list2env(compiled$models, envir = .pa_worker_models)
  invisible(NULL)
}

.pa_collect_chains <- function(plan, files) {
  model_fit <- plan$model_fit
  v <- model_fit$settings$version
  if (length(files) != model_fit$settings$chains || anyDuplicated(files) ||
      !all(file.exists(files))) stop('Missing or duplicate chain files.')
  if (is.null(model_fit$prepared)) {
    model_fit$prepared <- readRDS(file.path(model_fit$output_dir, 'prepared_inputs.rds'))
  }
  fit <- cmdstanr::as_cmdstan_fit(files)
  shape <- dim(fit$draws(variables = 'Z', format = 'draws_array'))
  if (shape[1L] != model_fit$settings$iter_sampling || shape[2L] != length(files)) {
    stop('Incomplete CmdStan draws.')
  }
  if (plan$save_fit) {
    fit$save_object(file.path(model_fit$output_dir, v, 'fit.rds'))
  }
  model_fit$fits <- stats::setNames(list(fit), v)
  recover_activity(model_fit, save_activity_draws = plan$save_draws)
}

.pa_parallel_pathways <- function(jobs, workers, cores, on_pathway) {
  args <- jobs[[1L]]$args
  for (flag in intersect(names(args), c('save_fit', 'save_activity_draws'))) {
    if (!isTRUE(args[[flag]]) && !isFALSE(args[[flag]])) stop(flag, ' must be TRUE or FALSE.')
  }
  compiled <- .pa_compile_pathways(jobs)
  chains <- as.integer(args$chains)
  # Single-chain pathways and backends without CmdStan models already
  # represent one indivisible task per job.
  split_chains <- chains > 1L && length(compiled$models) > 0L
  queue <- structure(jobs, class = 'topobpa_job_queue')
  state <- NULL
  if (split_chains) {
    workers <- min(cores, length(jobs) * chains)
    state <- new.env(parent = emptyenv())
    state$slots <- workers
    state$chain <- rep(seq_len(chains), times = length(jobs))
    state$pathway <- rep(seq_along(jobs), each = chains)
    state$plans <- vector('list', length(jobs))
    state$inputs <- character(length(jobs))
    on.exit(unlink(state$inputs[nzchar(state$inputs)]), add = TRUE)
    queue <- structure(rep(jobs, each = chains), class = 'topobpa_job_queue', state = state)
  }
  message('Scheduling ', length(jobs), ' pathways (', length(jobs) * chains,
          ' chains) on ', workers, ' workers in pathway order.')
  log_file <- file.path(dirname(jobs[[1L]]$args$output_dir), 'workers.log')
  cl <- parallel::makePSOCKcluster(workers, outfile = log_file)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  # Bootstrap with base::eval before serializing any TopoBPA namespace
  # functions. This also handles library(..., lib.loc = ...) and load_all().
  pkg_dir <- getNamespaceInfo(asNamespace('TopoBPA'), 'path')
  parallel::clusterCall(cl, eval, bquote({
    .libPaths(.(.libPaths()))
    Sys.setenv(OMP_NUM_THREADS = '1', OPENBLAS_NUM_THREADS = '1',
               MKL_NUM_THREADS = '1', VECLIB_MAXIMUM_THREADS = '1')
    if (file.exists(file.path(.(pkg_dir), 'Meta', 'package.rds'))) {
      loadNamespace('TopoBPA', lib.loc = dirname(.(pkg_dir)))
    } else {
      pkgload::load_all(.(pkg_dir), quiet = TRUE, helpers = FALSE)
    }
    NULL
  }))
  parallel::clusterCall(cl, .pa_init_models, compiled)
  progress <- new.env(parent = emptyenv())
  progress$state <- state
  progress$on_pathway <- on_pathway
  progress$pathways <- vapply(jobs, function(job) job$id, character(1L))
  progress$chains <- if (split_chains) chains else 1L
  progress$chain <- if (split_chains) state$chain else rep(1L, length(queue))
  progress$finished <- integer(length(jobs))
  progress$fitted <- vector('list', length(jobs))
  if (split_chains) progress$chain_files <- matrix(NA_character_, chains, length(jobs))
  if (args$refresh > 0L) {
    progress$ids <- rep(progress$pathways, each = progress$chains)
    progress$files <- tempfile(paste0('topobpa-', seq_along(queue), '-'))
    progress$offset <- numeric(length(queue))
    progress$active <- integer()
    on.exit(unlink(progress$files), add = TRUE)
    attr(queue, 'progress') <- progress
  }
  attr(cl, 'progress') <- progress
  class(cl) <- c('topobpa_progress_cluster', class(cl))
  # The last receipt has no subsequent wait. Flush it even if another
  # worker failed and clusterApplyLB reports the error after collecting jobs.
  tryCatch(parallel::clusterApplyLB(cl, queue, .pa_run_pathway),
           finally = .pa_finish_ready(progress))
  progress$fitted
}
