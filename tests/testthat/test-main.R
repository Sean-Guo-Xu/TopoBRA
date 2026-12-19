# Main tests replace the expensive fit call and forbid optional result helpers.
main_fit_fixture <- function(counts, version) {
  cells <- colnames(counts)
  values <- seq_along(cells) / 10
  activity <- data.frame(cell_id = cells, version = version,
    u_mean = values + 0.05, u_median = values,
    u_lower = values - 0.1, u_upper = values + 0.1,
    Z_mean = exp(values + 0.1), Z_median = exp(values),
    Z_lower = exp(values - 0.1), Z_upper = exp(values + 0.1),
    rhat_u = 1.001, ess_bulk_u = 800, stringsAsFactors = FALSE)
  weights <- data.frame(gene = c("A", "B"), weight_weighted = c(0.8, 1.2),
                        weight_unweighted = 1, stringsAsFactors = FALSE)
  diagnostic <- data.frame(version = version, divergences = 0,
    max_treedepth_hits = 0, min_ebfmi = 0.5, max_rhat = 1.001,
    min_ess_bulk = 800, max_rhat_u = 1.001, min_ess_bulk_u = 800,
    max_treedepth_setting = 12, strict_diagnostic_pass = TRUE, stringsAsFactors = FALSE)
  tab <- data.frame(variable = c(paste0("u[", seq_along(cells), "]"),
    paste0("Z[", seq_along(cells), "]"), "beta[1]", "beta[2]", "alpha[1]", "alpha[2]", "phi[1]", "phi[2]"),
    mean = c(activity$u_mean, activity$Z_mean, rep(0.4, 6)),
    median = c(activity$u_median, activity$Z_median, rep(0.4, 6)),
    lower95 = c(activity$u_lower, activity$Z_lower, rep(0.2, 6)),
    upper95 = c(activity$u_upper, activity$Z_upper, rep(0.6, 6)),
    rhat = 1.001, ess_bulk = 800)
  structure(list(activity = activity, gene_weights = weights,
    parameter_summary = tab,
    gene_parameters = data.frame(gene = c("A", "B"), version = version),
    diagnostics = diagnostic,
    settings = list(gene_count = 2L, cell_count = ncol(counts), genes = weights$gene, cells = cells,
                    anchor_gene = "A", version = version),
    output_dir = tempdir()), class = "topobpa_fit")
}

mock_main_fit <- function(.env = parent.frame()) {
  calls <- new.env(parent = emptyenv())
  calls$values <- list()
  testthat::local_mocked_bindings(
    fit_pathway_activity = function(pathway_graph, counts, version, ...) {
      args <- list(...)
      calls$values[[length(calls$values) + 1L]] <- c(
        list(pathway_graph = pathway_graph, counts = counts, version = version), args)
      main_fit_fixture(counts, version)
    },
    activity_scores = function(...) stop("The main workflow must not call optional results.R helpers."),
    pathway_weights = function(...) stop("The main workflow must not call optional results.R helpers."),
    fit_diagnostics = function(...) stop("The main workflow must not call optional results.R helpers."),
    .package = "TopoBPA", .env = .env)
  calls
}

test_that("main routes a mixed KEGG list by original object type", {
  x <- preparation_fixture()
  calls <- mock_main_fit()
  out <- tempfile("topobpa-main-")
  result <- TopoBPA(x$counts, list(network = x$graph, genes = c("A", "B")),
                   iter_sampling = 73L, iter_warmup = 41L, chains = 2L, cores = 1L,
                   output_dir = out, min_cells_expressed = 2L)
  expect_s3_class(result, "topobpa_collection")
  expect_length(calls$values, 2L)
  expect_identical(vapply(calls$values, `[[`, character(1L), "version"),
                   c("weighted", "unweighted"))
  expect_s3_class(calls$values[[1L]]$pathway_graph, "igraph")
  expect_type(calls$values[[2L]]$pathway_graph, "character")
  expect_equal(calls$values[[1L]]$iter_sampling, 73L)
  expect_equal(calls$values[[2L]]$iter_warmup, 41L)
  expect_equal(calls$values[[1L]]$chains, 2L)
  expect_identical(dim(result$activity), c(2L, ncol(x$counts)))
  expect_identical(rownames(result$activity), c("network", "genes"))
  expect_identical(colnames(result$activity), colnames(x$counts))
  expect_true(all(result$activity > 0))
  expect_equal(unname(result$activity["network", ]),
               main_fit_fixture(x$counts, "weighted")$activity$Z_median)
  expect_true("pathway_id" %in% names(result$activity_summary))
  expect_setequal(result$activity_summary$pathway_id, c("network", "genes"))
  expect_identical(names(result$pathways), c("network", "genes"))
})

test_that("one dataset file contains only per-pathway scores and parameter summaries", {
  x <- preparation_fixture()
  calls <- mock_main_fit()
  dest <- file.path(tempfile("topobpa-output-"), "GSE-test.RData")
  paths <- list(net = x$graph, genes = c("A", "B"))
  fit <- TopoBPA(x$counts, paths, output_file = dest, cores = 1L)
  expect_setequal(list.files(dirname(dest), all.files = TRUE, no.. = TRUE),
                  c(basename(dest), "GSE-test_diagnostics.csv"))
  expect_identical(fit$diagnostics_file, file.path(fit$output_dir, "GSE-test_diagnostics.csv"))
  expect_equal(read.csv(fit$diagnostics_file), fit$diagnostics)
  expect_identical(fit$output_file, normalizePath(dest, winslash = "/"))
  env <- new.env(parent = emptyenv())
  expect_identical(load(dest, envir = env), "results")
  expect_identical(names(env$results), names(paths))
  for (id in names(paths)) {
    item <- env$results[[id]]
    expect_identical(names(item), c("scores", "summary"))
    expect_identical(item$scores, fit$activity[id, ])
    expect_identical(names(item$scores), colnames(x$counts))
    expect_identical(item$summary, fit$pathways[[id]]$parameter_summary)
  }
  for (args in calls$values) {
    expect_false(args$save_fit)
    expect_false(args$save_activity_draws)
    expect_false(args$save_details)
    expect_false(dir.exists(dirname(args$output_dir)))
  }
})

test_that("readRDS returns the same named pathway list as load for each dataset", {
  x <- preparation_fixture()
  mock_main_fit()
  paths <- list(net = x$graph, genes = c("A", "B"))
  out <- tempfile("topobpa-formats-")
  TopoBPA(x$counts, paths, cores = 1L, output_dir = out)
  old <- new.env(parent = emptyenv())
  expect_identical(load(file.path(out, "results.RData"), envir = old), "results")
  for (ext in c("rds", "RDS")) {
    dest <- file.path(out, if (ext == "rds") "lower" else "upper", "sample.v1", paste0("GSE-test.", ext))
    fit <- TopoBPA(x$counts, paths, cores = 1L, output_file = dest)
    expect_setequal(list.files(dirname(dest), all.files = TRUE, no.. = TRUE),
                    c(basename(dest), "GSE-test_diagnostics.csv"))
    expect_equal(read.csv(fit$diagnostics_file), fit$diagnostics)
    expect_identical(fit$output_file, normalizePath(dest, winslash = "/"))
    results <- readRDS(dest)
    expect_identical(results, old$results)
    expect_identical(names(results), names(paths))
    expect_identical(names(results$net), c("scores", "summary"))
    expect_identical(results$net$scores, fit$activity["net", ])
    expect_identical(results$genes$summary, fit$pathways$genes$parameter_summary)
  }
  expect_error(TopoBPA(x$counts, paths, output_file = "sample.rds.tmp"), "rds")
})

test_that("interrupted datasets resume by pathway and keep output in input order", {
  x <- preparation_fixture()
  paths <- list(first = x$graph, second = c("A", "B"), third = c("B", "C"))
  calls <- character()
  fail <- TRUE
  testthat::local_mocked_bindings(
    fit_pathway_activity = function(pathway_graph, counts, version, ...) {
      id <- if (version == "weighted") "first" else if (pathway_graph[1] == "A") "second" else "third"
      calls <<- c(calls, id)
      if (fail && id == "second") stop("interrupted")
      main_fit_fixture(counts, version)
    }, .package = "TopoBPA")
  for (ext in c(".rds", ".RData")) {
    dest <- tempfile(fileext = ext)
    csv <- paste0(tools::file_path_sans_ext(dest), "_diagnostics.csv")
    run <- function(...) TopoBPA(x$counts, paths, output_file = dest, cores = 1L, ...)
    saved <- function() {
      if (ext == ".rds") return(readRDS(dest))
      env <- new.env(parent = emptyenv())
      load(dest, envir = env)
      env$results
    }
    fail <- TRUE
    calls <- character()
    expect_error(run(), "interrupted")
    expect_identical(names(saved()), "first")
    expect_identical(read.csv(csv)$pathway_id, "first")
    first <- saved()$first
    fail <- FALSE
    calls <- character()
    completed <- run(refresh = 0)
    expect_identical(calls, c("second", "third"))
    expect_identical(read.csv(csv)$pathway_id, names(paths))
    expect_equal(read.csv(csv), completed$diagnostics)
    expect_identical(names(saved()), names(paths))
    expect_identical(saved()$first, first)
    expect_identical(completed$activity["first", ], first$scores)
    calls <- character()
    before <- tools::md5sum(dest)
    unlink(csv)
    cached <- run()
    expect_length(calls, 0L)
    expect_equal(read.csv(csv), completed$diagnostics)
    writeLines(c("pathway_id", "stale", "stale"), csv)
    run()
    expect_equal(read.csv(csv), completed$diagnostics)
    expect_length(calls, 0L)
    expect_identical(cached$activity, completed$activity)
    expect_identical(cached$activity_summary, completed$activity_summary)
    expect_identical(cached$diagnostics, completed$diagnostics)
    expect_identical(run(seed = 44L, iter_warmup = 1500L, iter_sampling = 1500L)$activity,
                     completed$activity)
    expect_length(calls, 0L)
    expect_identical(tools::md5sum(dest), before)
    fail <- TRUE
    expect_error(run(resume = FALSE), "interrupted")
    expect_identical(read.csv(csv)$pathway_id, "first")
    fail <- FALSE
    calls <- character()
    run(resume = FALSE)
    expect_identical(calls, names(paths))
    expect_identical(read.csv(csv)$pathway_id, names(paths))
  }
})

test_that("a failed CSV update preserves scores and the next update restores all rows", {
  x <- preparation_fixture()
  calls <- mock_main_fit()
  dest <- file.path(tempfile("topobpa-report-"), "sample.v1.rds")
  paths <- list("first, pathway" = x$graph, second = c("A", "B"))
  publish <- get(".pa_publish", asNamespace("TopoBPA"))
  testthat::local_mocked_bindings(.pa_publish = function(results, path, format) {
    if (format == "csv" && nrow(results) == 1L) stop("CSV locked")
    publish(results, path, format)
  }, .package = "TopoBPA")
  expect_warning(fit <- TopoBPA(x$counts, paths, cores = 1L, output_file = dest), "CSV locked")
  expect_length(calls$values, 2L)
  expect_identical(names(readRDS(dest)), names(paths))
  expect_identical(basename(fit$diagnostics_file), "sample.v1_diagnostics.csv")
  expect_equal(read.csv(fit$diagnostics_file), fit$diagnostics)
})

test_that("a parallel pathway is published before a slower chain fails with refresh off", {
  x <- preparation_fixture()
  dest <- tempfile(fileext = ".rds")
  paths <- list(slow = c("A", "B"), fast = c("B", "C"))
  worker <- function(job) {
    if (job$id == "slow" && job$chain == 1L) {
      deadline <- Sys.time() + 20
      csv <- paste0(tools::file_path_sans_ext(job$args$dest), "_diagnostics.csv")
      while (!file.exists(csv) && Sys.time() < deadline) Sys.sleep(0.05)
      stopifnot(identical(utils::read.csv(csv)$pathway_id, "fast"))
      stopifnot(identical(names(readRDS(job$args$dest)), "fast"))
      stop("slow chain interrupted")
    }
    paste0(job$id, "-", job$chain)
  }
  init <- function(compiled) NULL
  environment(worker) <- environment(init) <- baseenv()
  testthat::local_mocked_bindings(
    .pa_compile_pathways = function(jobs) list(models = list(unweighted = TRUE)),
    .pa_init_models = init, .pa_run_pathway = worker,
    .pa_chain_plan = function(job, slots) {
      list(id = job$id, spec = list(data = tempfile(), init = list(1, 2), dest = dest))
    },
    .pa_collect_chains = function(plan, files) {
      stopifnot(identical(files, paste0(plan$id, "-", 1:2)))
      main_fit_fixture(x$counts, "unweighted")
    }, .package = "TopoBPA")
  expect_error(TopoBPA(x$counts, paths, chains = 2L, cores = 2L, min_cells_expressed = 2L,
                       refresh = 0L, output_file = dest), "slow chain interrupted")
  expect_identical(names(readRDS(dest)), "fast")
  csv <- paste0(tools::file_path_sans_ext(dest), "_diagnostics.csv")
  expect_identical(read.csv(csv)$pathway_id, "fast")
  previous <- readRDS(dest)$fast
  calls <- character()
  testthat::local_mocked_bindings(.pa_run_pathway = function(job) {
    calls <<- c(calls, job$id)
    main_fit_fixture(job$args$counts, job$args$version)
  }, .package = "TopoBPA")
  result <- TopoBPA(x$counts, paths, chains = 2L, cores = 1L, min_cells_expressed = 2L,
                    refresh = 50L, output_file = dest)
  expect_identical(calls, "slow")
  expect_identical(rownames(result$activity), names(paths))
  expect_identical(names(readRDS(dest)), names(paths))
  expect_identical(read.csv(csv)$pathway_id, names(paths))
  expect_equal(read.csv(csv), result$diagnostics)
  expect_identical(readRDS(dest)$fast, previous)
})

test_that("rerun replaces only selected pathways and preserves the full dataset on disk", {
  x <- preparation_fixture()
  paths <- list(a = x$graph, b = c("A", "B"), c = c("B", "C"))
  dest <- tempfile(fileext = ".rds")
  calls <- character()
  fail <- FALSE
  testthat::local_mocked_bindings(.pa_run_pathway = function(job) {
    calls <<- c(calls, job$id)
    if (fail) stop("replacement failed")
    fit <- main_fit_fixture(job$args$counts, job$args$version)
    fit$activity$Z_median <- fit$activity$Z_median + job$args$iter_sampling / 1000
    z <- startsWith(fit$parameter_summary$variable, "Z[")
    fit$parameter_summary$median[z] <- fit$activity$Z_median
    fit$diagnostics$strict_diagnostic_pass <- job$args$iter_sampling == 500L
    fit
  }, .package = "TopoBPA")
  run <- function(ids, ...) TopoBPA(x$counts, paths[ids], output_file = dest, cores = 1L, ...)
  csv <- run("a")$diagnostics_file
  run("b")
  old <- readRDS(dest)
  expect_identical(names(old), c("a", "b"))
  calls <- character()
  fit <- run("b", rerun = TRUE, iter_sampling = 1500L, seed = 123L)
  updated <- readRDS(dest)
  expect_identical(calls, "b")
  expect_identical(rownames(fit$activity), "b")
  expect_identical(updated$a, old$a)
  expect_false(identical(updated$b$scores, old$b$scores))
  expect_false(identical(updated$b$summary, old$b$summary))
  expect_identical(updated$b$scores, fit$activity["b", ])
  expect_identical(updated$b$summary, fit$pathways$b$parameter_summary)
  expect_identical(read.csv(csv)$pathway_id, c("a", "b"))
  expect_identical(read.csv(csv)$strict_diagnostic_pass, c(TRUE, FALSE))

  calls <- character()
  subset <- run(c("b", "c"), rerun = FALSE)
  expect_identical(calls, "c")
  expect_identical(names(subset$pathways), c("b", "c"))
  expect_identical(subset$activity["b", ], updated$b$scores)
  expect_identical(readRDS(dest)[c("a", "b")], updated)
  expect_identical(names(readRDS(dest)), names(paths))
  expect_identical(read.csv(csv)$pathway_id, names(paths))
  expect_identical(read.csv(csv)$strict_diagnostic_pass, c(TRUE, FALSE, TRUE))
  calls <- character()
  run("b", resume = FALSE, rerun = FALSE)
  expect_length(calls, 0L)
  expect_identical(names(readRDS(dest)), names(paths))
  fail <- TRUE
  before <- tools::md5sum(c(dest, csv))
  expect_error(run("a", rerun = TRUE), "replacement failed")
  expect_identical(tools::md5sum(c(dest, csv)), before)
})

test_that("named subsets work with pre-rerun RData and require no CSV input", {
  x <- preparation_fixture()
  calls <- mock_main_fit()
  dest <- tempfile(fileext = ".RData")
  paths <- list(net = x$graph, genes = c("A", "B"))
  first <- TopoBPA(x$counts, paths, output_file = dest, cores = 1L)
  csv <- first$diagnostics_file
  saved <- new.env(parent = emptyenv())
  load(dest, envir = saved)
  results <- lapply(saved$results, function(item) {
    attr(item, "topobpa")$data_key <- NULL
    attr(item, "topobpa")$pathway_key <- NULL
    item
  })
  save(results, file = dest)
  unlink(csv)
  subset <- TopoBPA(x$counts, paths["net"], output_file = dest, iter_sampling = 1500L,
                     rerun = TRUE, resume = FALSE)
  expect_identical(names(subset$pathways), "net")
  expect_length(calls$values, 3L)
  load(dest, envir = saved)
  expect_identical(saved$results$genes, results$genes)
  expect_identical(read.csv(csv)$pathway_id, names(paths))
  expect_identical(TopoBPA(x$counts, paths, output_file = dest, seed = 2L)$activity, first$activity)
  expect_length(calls$values, 3L)
})

test_that("resume protects incompatible files and reads older compact scores", {
  x <- preparation_fixture()
  calls <- mock_main_fit()
  dest <- tempfile(fileext = ".rds")
  paths <- list(a = c("A", "B"))
  original <- TopoBPA(x$counts, paths, output_file = dest)
  saved <- readRDS(dest)
  changed <- x$counts
  changed[1, 1] <- changed[1, 1] + 1
  expect_error(TopoBPA(changed, paths, output_file = dest), "incompatible")
  expect_error(TopoBPA(x$counts, list(a = c("A", "C")), output_file = dest), "incompatible")
  expect_error(TopoBPA(x$counts, paths, output_file = dest, rerun = NA), "rerun")
  expect_identical(readRDS(dest), saved)
  attr(saved$a, "topobpa") <- NULL
  saveRDS(saved, dest)
  expect_warning(old <- TopoBPA(x$counts, paths, output_file = dest), "Older results")
  expect_identical(old$activity, original$activity)
  expect_true(is.na(old$diagnostics$divergences))
  report <- read.csv(old$diagnostics_file)
  expect_true(is.na(report$divergences))
  expect_true(is.na(report$strict_diagnostic_pass))
  expect_equal(report$max_rhat, old$diagnostics$max_rhat)
  expect_length(calls$values, 1L)
  saved$a$scores <- rev(saved$a$scores)
  saveRDS(saved, dest)
  expect_error(suppressWarnings(TopoBPA(x$counts, paths, output_file = dest)), "incompatible")
  expect_identical(readRDS(dest), saved)
  expect_error(TopoBPA(x$counts, paths, output_file = dest, resume = NA), "resume")
})

test_that("failed fits clean up scratch and preserve the last complete dataset", {
  x <- preparation_fixture()
  out <- tempfile("topobpa-output-")
  dir.create(out)
  dest <- file.path(out, "results.RData")
  results <- list(old = 42)
  save(results, file = dest)
  before <- tools::md5sum(dest)
  work <- NULL
  testthat::local_mocked_bindings(fit_pathway_activity = function(output_dir, save_activity_draws, ...) {
    work <<- dirname(output_dir)
    dir.create(output_dir)
    file.create(file.path(output_dir, "unfinished.csv"))
    stop("incomplete chain")
  }, .package = "TopoBPA")
  expect_error(TopoBPA(x$counts, x$graph, output_dir = out, resume = FALSE), "incomplete chain")
  expect_false(dir.exists(work))
  expect_identical(tools::md5sum(dest), before)
  expect_identical(list.files(out, all.files = TRUE, no.. = TRUE), "results.RData")
  rds <- file.path(out, "previous.rds")
  saveRDS(results, rds)
  expect_error(TopoBPA(x$counts, x$graph, output_file = rds, resume = FALSE), "incomplete chain")
  expect_identical(readRDS(rds), results)
  expect_false(dir.exists(work))
  expect_error(TopoBPA(x$counts, x$graph, output_file = "invalid.csv"), "RData")
  expect_error(TopoBPA(x$counts, x$graph, save_activity_draws = TRUE), "output_file")
})

test_that("a single graph and single gene set each select one model", {
  x <- preparation_fixture()
  calls <- mock_main_fit()
  a <- TopoBPA(x$counts, x$graph, iter_sampling = 20L,
               output_dir = tempfile("topobpa-graph-"))
  b <- TopoBPA(x$counts, c("A", "B"), iter_sampling = 20L,
               output_dir = tempfile("topobpa-genes-"))
  expect_identical(calls$values[[1L]]$version, "weighted")
  expect_identical(calls$values[[2L]]$version, "unweighted")
  expect_identical(nrow(a$activity), 1L)
  expect_identical(nrow(b$activity), 1L)
  expect_identical(colnames(a$activity), colnames(x$counts))
})

test_that("main rejects unsupported types and manual model overrides", {
  x <- preparation_fixture()
  calls <- mock_main_fit()
  expect_error(TopoBPA(x$counts, 1:3, output_dir = tempfile()))
  expect_error(TopoBPA(x$counts, list(p = x$graph, p = c("A", "B")),
                        output_dir = tempfile()))
  expect_error(TopoBPA(x$counts, c("A", "B"), version = "weighted",
                        output_dir = tempfile()))
  expect_length(calls$values, 0L)
})

test_that("sampling settings are validated before any fitting", {
  x <- preparation_fixture()
  calls <- mock_main_fit()
  for (n in list(0, -1, 1.5, NA_real_)) {
    expect_error(TopoBPA(x$counts, c("A", "B"), iter_sampling = n,
                          output_dir = tempfile()))
  }
  expect_error(TopoBPA(x$counts, c("A", "B"), iter_warmup = -1,
                        output_dir = tempfile()))
  expect_error(TopoBPA(x$counts, c("A", "B"), chains = 0,
                        output_dir = tempfile()))
  expect_length(calls$values, 0L)
})

test_that("pathway-specific anchors stay associated with pathway IDs", {
  x <- preparation_fixture()
  calls <- mock_main_fit()
  TopoBPA(x$counts, list(network = x$graph, genes = c("A", "B")),
          anchor_gene = c(genes = "B", network = "A"), cores = 1L,
          output_dir = tempfile("topobpa-anchor-"))
  expect_identical(unname(calls$values[[1L]]$anchor_gene), "A")
  expect_identical(unname(calls$values[[2L]]$anchor_gene), "B")
})

test_that("cores bounds pathway workers and preserves explicit chain parallelism", {
  x <- preparation_fixture()
  calls <- mock_main_fit()
  fit <- function(...) TopoBPA(x$counts, c("A", "B"), ..., output_dir = tempfile())
  default <- fit()
  expect_identical(calls$values[[1L]]$chains, 4L)
  expect_identical(calls$values[[1L]]$parallel_chains, 1L)
  expect_identical(default$settings$cores, 4L)
  expect_identical(default$settings$pathway_workers, 1L)
  expect_identical(fit(cores = 32)$settings$pathway_workers, 1L)
  expect_identical(calls$values[[2L]]$parallel_chains, 1L)
  expect_identical(fit(parallel_chains = 4)$settings$parallel_chains, 4L)
  expect_identical(fit(cores = 2, parallel_chains = 4)$settings$parallel_chains, 2L)
  for (bad in list(0, -1, NA_real_, Inf, 2.5, TRUE, "4", c(1, 2))) {
    expect_error(fit(cores = bad), "cores")
  }
  expect_length(calls$values, 4L)
})

test_that("default and explicit budgets are divided across chains and pathways", {
  x <- preparation_fixture()
  seen <- NULL
  testthat::local_mocked_bindings(
    .pa_parallel_pathways = function(jobs, workers, cores, on_pathway) {
      seen <<- workers
      lapply(jobs, function(job) main_fit_fixture(job$args$counts, job$args$version))
    }, .package = "TopoBPA")
  paths <- rep(list(c("A", "B")), 40L)
  out <- TopoBPA(x$counts, paths, output_dir = tempfile())
  expect_identical(seen, 4L)
  expect_identical(out$settings$parallel_chains, 1L)
  out <- TopoBPA(x$counts, paths, parallel_chains = 2L, output_dir = tempfile())
  expect_identical(seen, 2L)
  expect_identical(out$settings$cores, 4L)
  out <- TopoBPA(x$counts, paths, cores = 32, output_dir = tempfile())
  expect_equal(seen, 32)
  expect_identical(out$settings$parallel_chains, 1L)
  out <- TopoBPA(x$counts, paths, cores = 32, parallel_chains = 4, output_dir = tempfile())
  expect_equal(seen, 8)
  expect_identical(out$settings$parallel_chains, 4L)
  out <- TopoBPA(x$counts, paths[1:3], cores = 32, output_dir = tempfile())
  expect_equal(seen, 3)
})
