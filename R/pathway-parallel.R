# Populated only inside this call's private PSOCK workers. The coordinator
# owns compilation so workers never build or write the same cache entry.
.pa_worker_models <- new.env(parent = emptyenv())

.pa_announce_pathway <- function(job) {
  message('Pathway ', job$index, '/', job$total, ': ', job$id, ' (', job$args$version, ').')
}

.pa_run_pathway <- function(job) {
  # CmdStanR prints iterations with cat(). Keep the normal workers.log and
  # copy stdout to a private stream so concurrent chains cannot mix labels.
  if (!is.null(job$progress_file)) {
    sink(job$progress_file, split = TRUE)
    on.exit(sink(), add = TRUE)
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
`[[.topobpa_job_queue` <- function(x, i, ...) {
  job <- NextMethod()
  .pa_announce_pathway(job)
  args <- job$args
  prep <- intersect(names(args), names(formals(prepare_pathway_data)))
  prepared <- tryCatch(do.call(prepare_pathway_data, args[prep]), error = function(e) {
    stop('Pathway ', job$id, ': ', conditionMessage(e), call. = FALSE)
  })
  job$args <- c(list(pathway_graph = prepared), args[!names(args) %in% prep])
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
      line <- sub('^Chain +([0-9]+) +', paste0('Chain \\1/', progress$chains, ' '), trimws(line))
      message('[', progress$ids[i], '] ', line)
    }
  }
  invisible(NULL)
}

# clusterApplyLB normally blocks until a whole pathway returns. Poll while
# waiting, then let parallel receive the result and dispatch the next job.
#' @importFrom parallel recvOneData
#' @export
recvOneData.topobpa_progress_cluster <- function(cl) {
  progress <- attr(cl, 'progress')
  sockets <- lapply(cl, function(node) node$con)
  while (!any(socketSelect(sockets, timeout = 0.5))) .pa_chain_updates(progress)
  result <- NextMethod()
  .pa_chain_updates(progress)
  progress$active <- setdiff(progress$active, result$value$tag)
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
  queue <- structure(jobs, class = 'topobpa_job_queue')
  if (jobs[[1L]]$args$refresh > 0L) {
    progress <- new.env(parent = emptyenv())
    progress$ids <- vapply(jobs, function(job) job$id, character(1L))
    progress$chains <- jobs[[1L]]$args$chains
    progress$files <- tempfile(paste0('topobpa-', seq_along(jobs), '-'))
    progress$offset <- numeric(length(jobs))
    progress$active <- integer()
    on.exit(unlink(progress$files), add = TRUE)
    attr(queue, 'progress') <- progress
    attr(cl, 'progress') <- progress
    class(cl) <- c('topobpa_progress_cluster', class(cl))
  }
  # One job per dispatch, in input order. The next free worker takes the
  # next job. clusterApplyLB reorders results by job index before returning.
  parallel::clusterApplyLB(cl, queue, .pa_run_pathway)
}
