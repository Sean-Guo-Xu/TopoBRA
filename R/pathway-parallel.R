# Populated only inside this call's private PSOCK workers. The coordinator
# owns compilation so workers never build or write the same cache entry.
.pa_worker_models <- new.env(parent = emptyenv())

.pa_announce_pathway <- function(job) {
  message('Pathway ', job$index, '/', job$total, ': ', job$id, ' (', job$args$version, ').')
}

.pa_run_pathway <- function(job) {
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
`[[.topobpa_job_queue` <- function(x, i, ...) {
  job <- NextMethod()
  .pa_announce_pathway(job)
  args <- job$args
  prep <- intersect(names(args), names(formals(prepare_pathway_data)))
  prepared <- tryCatch(do.call(prepare_pathway_data, args[prep]), error = function(e) {
    stop('Pathway ', job$id, ': ', conditionMessage(e), call. = FALSE)
  })
  job$args <- c(list(pathway_graph = prepared), args[!names(args) %in% prep])
  job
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

.pa_parallel_pathways <- function(jobs, workers) {
  compiled <- .pa_compile_pathways(jobs)
  message('Scheduling ', length(jobs), ' pathways on ', workers, ' workers (',
          jobs[[1L]]$args$parallel_chains, ' concurrent chain(s) per worker).')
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
  # One job per dispatch, in input order. The next free worker takes the
  # next job. clusterApplyLB reorders results by job index before returning.
  parallel::clusterApplyLB(cl, structure(jobs, class = 'topobpa_job_queue'),
                           .pa_run_pathway)
}
