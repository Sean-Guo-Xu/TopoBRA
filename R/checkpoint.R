# Only the coordinator writes the dataset and its diagnostics report.
.pa_scores <- function(fit, cells) {
  tab <- fit$activity
  if (!is.data.frame(tab) || !all(c('cell_id', 'version', 'Z_median') %in% names(tab)) ||
      length(unique(tab$version)) != 1L) {
    stop('Automatic routing must produce exactly one recovered model per pathway.')
  }
  if (anyDuplicated(tab$cell_id) || !setequal(tab$cell_id, cells)) {
    stop('Recovered cell IDs do not match the expression matrix.')
  }
  scores <- tab$Z_median[match(cells, tab$cell_id)]
  if (!is.numeric(scores) || any(!is.finite(scores))) stop('Invalid pathway scores.')
  stats::setNames(as.numeric(scores), cells)
}

.pa_publish <- function(results, path, format) {
  # Stage on the same filesystem so an interrupted write leaves the last
  # successfully published set of pathways readable.
  staged <- tempfile('.topobpa-', tmpdir = dirname(path))
  on.exit(unlink(staged, expand = FALSE), add = TRUE)
  if (format == 'csv') {
    utils::write.csv(results, staged, row.names = FALSE, fileEncoding = 'UTF-8')
  } else if (format == 'rds') {
    saveRDS(results, staged, compress = FALSE)
  } else {
    save(results, file = staged, compress = FALSE)
  }
  if (!file.rename(staged, path)) stop('Could not publish ', path, '.')
}

.pa_diagnostics_table <- function(rows) {
  # Keep input order even when a later pathway finishes first.
  rows <- rows[!vapply(rows, is.null, logical(1L))]
  if (!length(rows) || !all(vapply(rows, function(x) is.data.frame(x) && nrow(x) == 1L,
                                   logical(1L)))) {
    stop('Expected one diagnostic row per completed pathway.')
  }
  data.frame(pathway_id = names(rows), do.call(rbind, unname(rows)),
             row.names = NULL, check.names = FALSE)
}

.pa_write_diagnostics <- function(rows, path) {
  report <- .pa_diagnostics_table(rows)
  # A locked CSV must not interrupt sampling. The next update or resume
  # rebuilds the whole report from the completed pathways.
  tryCatch(.pa_publish(report, path, 'csv'), error = function(e) {
    warning('Could not update diagnostics file ', path, ': ', conditionMessage(e),
            call. = FALSE)
  })
}

.pa_read_checkpoint <- function(path, format) {
  results <- if (format == 'rds') {
    readRDS(path)
  } else {
    env <- new.env(parent = emptyenv())
    load(path, envir = env)
    env$results
  }
  if (!is.list(results) || is.data.frame(results) || !length(results) ||
      is.null(names(results)) || anyNA(names(results)) ||
      any(!nzchar(trimws(names(results)))) || anyDuplicated(names(results))) {
    stop('Invalid or unrelated pathway results in ', path,
         '. Use another output_file or resume = FALSE to restart.', call. = FALSE)
  }
  results
}

# Hash shared expression data once. Changing worker count or progress frequency
# does not change the fit. Use graph data rather than igraph session pointers.
.pa_signatures <- function(jobs) {
  shared <- c('counts', 'size_factors', 'batch')
  data_key <- digest::digest(jobs[[1L]]$args[shared], algo = 'xxhash64')
  skip <- c(shared, 'output_dir', 'parallel_chains', 'refresh', 'cache_dir', 'cmdstan_path')
  lapply(jobs, function(job) {
    args <- job$args[setdiff(names(job$args), skip)]
    graph <- args$pathway_graph
    if (inherits(graph, 'igraph')) {
      args$pathway_graph <- list(igraph::is_directed(graph), igraph::vertex_attr(graph, 'name'),
        igraph::as_edgelist(graph, names = FALSE), igraph::edge_attr(graph, 'weight'),
        igraph::graph_attr(graph, 'gene_mapping'))
    }
    # Keep the old signature for earlier readers. Check data and pathway
    # separately so that changing sampler settings never blocks a subset run.
    list(signature = digest::digest(list(data_key, job$id, args[sort(names(args))]), algo = 'xxhash64'),
         data_key = data_key, pathway_key = digest::digest(args$pathway_graph, algo = 'xxhash64'))
  })
}

.pa_restore_pathway <- function(item, id, cells, version) {
  meta <- attr(item, 'topobpa', exact = TRUE)
  invalid <- function() stop('Incomplete or incompatible checkpoint for ', id,
    '. Use the original inputs and settings, another output_file or resume = FALSE.', call. = FALSE)
  if (!is.list(item) || !is.numeric(item$scores) || !identical(names(item$scores), cells) ||
      any(!is.finite(item$scores)) || !is.data.frame(item$summary)) invalid()
  s <- item$summary
  if (!all(c('variable', 'mean', 'median', 'lower95', 'upper95', 'rhat', 'ess_bulk') %in% names(s)) ||
      anyDuplicated(s$variable)) invalid()
  if (is.null(meta)) {
    # Older compact files have scores and summaries, but no sampler metadata.
    meta <- list(settings = list(version = version),
      diagnostics = .pa_summary_diagnostics(s, version, NA_integer_,
        list(num_divergent = NA_integer_, num_max_treedepth = NA_integer_, ebfmi = NA_real_)))
    meta$diagnostics$strict_diagnostic_pass <- NA
  }
  meta$settings$cells <- cells
  tables <- .pa_summary_tables(s, cells, meta$settings$genes, version)
  if (!identical(as.numeric(tables$activity$Z_median), as.numeric(item$scores)) ||
      anyNA(tables$activity$u_median)) invalid()
  structure(list(activity = tables$activity, gene_parameters = tables$gene_parameters,
    gene_weights = meta$gene_weights, diagnostics = meta$diagnostics, settings = meta$settings,
    parameter_summary = s), class = c('topobpa_fit', 'list'))
}

.pa_checkpoint <- function(jobs, ids, path, format, resume, rerun) {
  cells <- colnames(jobs[[1L]]$args$counts)
  signatures <- stats::setNames(.pa_signatures(jobs), ids)
  results <- if (resume && file.exists(path)) .pa_read_checkpoint(path, format) else list()
  # Reassemble a partial panel in input order. For a subset update, keep
  # the previous panel in place and append any newly requested pathways.
  panel <- if (all(names(results) %in% ids)) ids else union(names(results), ids)
  rows <- stats::setNames(vector('list', length(panel)), panel)
  restored <- list()
  if (length(results)) {
    if (any(vapply(results, function(x) is.null(attr(x, 'topobpa', exact = TRUE)), logical(1L)))) {
      warning('Older results lack input checksums, gene metadata and sampler diagnostics. ',
              'Confirm the original inputs and settings or use resume = FALSE.', call. = FALSE)
    }
    for (id in names(results)) {
      item <- results[[id]]
      meta <- attr(item, 'topobpa', exact = TRUE)
      i <- match(id, ids)
      reuse <- !rerun && !is.na(i)
      if (!is.list(item) || !identical(names(item$scores), cells) ||
          (!is.null(meta$data_key) && !identical(meta$data_key, signatures[[1L]]$data_key)) ||
          (reuse && !is.null(meta$pathway_key) &&
           !identical(meta$pathway_key, signatures[[id]]$pathway_key))) {
        stop('Incomplete or incompatible checkpoint for ', id, '. Check the dataset and pathway IDs.',
             call. = FALSE)
      }
      if (reuse || is.null(meta$diagnostics)) {
        version <- if (is.na(i)) NA_character_ else jobs[[i]]$args$version
        fit <- .pa_restore_pathway(item, id, cells, version)
        if (reuse) restored[[id]] <- fit
        rows[[id]] <- fit$diagnostics
      } else {
        rows[[id]] <- meta$diagnostics
      }
    }
  }
  save_pathway <- function(id, fit) {
    tab <- fit$parameter_summary
    if (!is.data.frame(tab) || !nrow(tab)) stop('Missing parameter summary for ', id, '.')
    item <- list(scores = .pa_scores(fit, cells), summary = tab)
    # Preserve the two public fields. Rebuild activity and gene tables from
    # summary on resume, retaining only metadata that cannot be inferred.
    settings <- fit$settings
    settings['cells'] <- list(NULL)
    attr(item, 'topobpa') <- c(signatures[[id]], list(settings = settings,
      diagnostics = fit$diagnostics, gene_weights = fit$gene_weights))
    replacing <- id %in% names(results)
    results[[id]] <<- item
    .pa_publish(results[panel[panel %in% names(results)]], path, format)
    message('[', id, '] ', if (replacing) 'Replaced' else 'Saved', ' in ', path,
            ' (', length(results), '/', length(panel), ' pathways).')
  }
  list(restored = restored, diagnostics = rows, save = save_pathway)
}
