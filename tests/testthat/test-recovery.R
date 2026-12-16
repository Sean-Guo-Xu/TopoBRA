# These fixed draws exercise posterior recovery without compiling or sampling.
recovery_fixture <- function(drop_variable = NULL) {
  variables <- c("u[1]", "u[2]", "Z[1]", "Z[2]", "beta[1]", "beta[2]",
                 "alpha[1]", "alpha[2]", "phi[1]", "phi[2]", "beta_scale",
                 "beta_anchor_raw", "beta_free_raw[1]", "log_phi[1]", "log_phi[2]")
  n_iter <- 16L
  n_chain <- 2L
  values <- array(0, c(n_iter, n_chain, length(variables)),
                  dimnames = list(iteration = seq_len(n_iter),
                                  chain = seq_len(n_chain), variable = variables))
  index <- matrix(seq_len(n_iter * n_chain), nrow = n_iter)
  values[, , "u[1]"] <- -0.3 + sin(index * 1.7)
  values[, , "u[2]"] <- 0.4 + cos(index * 1.3) * 0.7
  values[, , "Z[1]"] <- exp(values[, , "u[1]"])
  values[, , "Z[2]"] <- exp(values[, , "u[2]"])
  values[, , "beta_scale"] <- 0.8 + 0.1 * sin(index * 0.8)
  values[, , "beta_anchor_raw"] <- 0.5 + 0.1 * cos(index * 0.6)
  values[, , "beta_free_raw[1]"] <- -0.4 + 0.1 * sin(index * 0.9)
  values[, , "beta[1]"] <- values[, , "beta_scale"] * values[, , "beta_anchor_raw"]
  values[, , "beta[2]"] <- values[, , "beta_scale"] * values[, , "beta_free_raw[1]"]
  values[, , "alpha[1]"] <- 0.2 + 0.1 * sin(index * 1.1)
  values[, , "alpha[2]"] <- -0.2 + 0.1 * cos(index * 0.7)
  values[, , "log_phi[1]"] <- 1.5 + 0.1 * sin(index * 0.4)
  values[, , "log_phi[2]"] <- 1.8 + 0.1 * cos(index * 0.5)
  values[, , "phi[1]"] <- exp(values[, , "log_phi[1]"])
  values[, , "phi[2]"] <- exp(values[, , "log_phi[2]"])
  if (!is.null(drop_variable)) {
    values <- values[, , !variables %in% drop_variable, drop = FALSE]
  }
  posterior_draws <- posterior::as_draws_array(values)
  select_draws <- function(variables = NULL) {
    if (is.null(variables)) return(posterior_draws)
    available <- posterior::variables(posterior_draws)
    selected <- available[vapply(available, function(name) {
      any(name == variables | startsWith(name, paste0(variables, "[")))
    }, logical(1L))]
    posterior::subset_draws(posterior_draws, variable = selected)
  }
  calls <- new.env(parent = emptyenv())
  calls$summary <- calls$draws <- calls$diagnostic <- 0L
  raw_fit <- list(
    summary = function(variables = NULL, ...) {
      calls$summary <- calls$summary + 1L
      posterior::summarise_draws(select_draws(variables), ...)
    },
    draws = function(variables = NULL, format = "draws_array") {
      calls$draws <- calls$draws + 1L
      selected <- select_draws(variables)
      switch(format, draws_array = selected,
             draws_matrix = posterior::as_draws_matrix(selected),
             draws_df = posterior::as_draws_df(selected),
             stop("Unexpected draw format in recovery test."))
    },
    diagnostic_summary = function() {
      calls$diagnostic <- calls$diagnostic + 1L
      list(num_divergent = c(0L, 0L), num_max_treedepth = c(0L, 0L),
           ebfmi = c(0.6, 0.7))
    },
    sample = function(...) stop("Posterior recovery must not sample."),
    compile = function(...) stop("Posterior recovery must not compile.")
  )
  cells <- c("cell_second", "cell_first")
  genes <- c("gene_B", "gene_A")
  gene_weights <- data.frame(gene = genes, page_rank = c(0.3, 0.7),
    normalized_pagerank = c(0.3, 0.7), weight_weighted = c(0.8, 1.2),
    weight_unweighted = c(1, 1), nonzero_cells = c(2L, 2L),
    is_anchor = c(TRUE, FALSE))
  prepared <- structure(list(
    cells = cells, genes = genes, stan_data = list(B = 1L, C = 2L, G = 2L),
    gene_weights = gene_weights, anchor_gene = genes[1L], lambda = 0.5,
    model_version = "weighted", input_type = "igraph"
  ), class = c("topobpa_data", "list"))
  output_dir <- tempfile("topobpa-recovery-")
  dir.create(file.path(output_dir, "weighted"), recursive = TRUE)
  settings <- list(version = "weighted", max_treedepth = 12L, cells = cells,
    genes = genes, cell_count = 2L, gene_count = 2L, anchor_gene = genes[1L],
    chains = 2L, iter_warmup = 0L, iter_sampling = n_iter, seed = 20261204L,
    lambda = 0.5, evidence_temperature = 1)
  model_fit <- structure(list(fits = list(weighted = raw_fit), prepared = prepared,
    settings = settings, output_dir = output_dir), class = "topobpa_model_fit")
  list(model_fit = model_fit, calls = calls,
       draws = as.matrix(posterior::as_draws_matrix(posterior_draws)))
}

test_that("posterior activity recovery summarizes draws without refitting", {
  fixture <- recovery_fixture()
  testthat::local_mocked_bindings(
    .pa_compile_model = function(...) stop("Recovery attempted model compilation."),
    .pa_sample_model = function(...) stop("Recovery attempted model sampling."),
    .package = "TopoBPA"
  )
  # Short fixed arrays can produce expected ESS-estimator warnings.
  fit <- suppressWarnings(recover_activity(fixture$model_fit))
  expect_s3_class(fit, "topobpa_fit")
  expect_identical(fit$activity$cell_id, fixture$model_fit$prepared$cells)
  expect_true(all(fit$activity$version == "weighted"))
  expect_identical(fit$gene_parameters$gene, fixture$model_fit$prepared$genes)
  expect_identical(fit$gene_weights, fixture$model_fit$prepared$gene_weights)
  expect_gt(fixture$calls$summary, 0L)
  expect_gt(fixture$calls$draws, 0L)
  expect_gt(fixture$calls$diagnostic, 0L)

  for (cell in seq_len(2L)) {
    u <- fixture$draws[, paste0("u[", cell, "]")]
    z <- fixture$draws[, paste0("Z[", cell, "]")]
    expected <- stats::quantile(z, c(0.025, 0.5, 0.975), names = FALSE)
    expect_equal(fit$activity$u_mean[cell], mean(u))
    expect_equal(fit$activity$Z_mean[cell], mean(z))
    expect_equal(unname(unlist(fit$activity[cell, c("Z_lower", "Z_median", "Z_upper")])), expected)
    expect_gt(abs(fit$activity$Z_mean[cell] - exp(fit$activity$u_mean[cell])), 0.01)
  }
  folder <- fixture$model_fit$output_dir
  expect_true(file.exists(file.path(folder, "activity.csv")))
  expect_true(file.exists(file.path(folder, "weighted", "activity_draws.rds")))
  saved <- readRDS(file.path(folder, "result.rds"))
  expect_s3_class(saved, "topobpa_fit")
  expect_identical(saved$activity, fit$activity)
  draws_saved <- readRDS(file.path(folder, "weighted", "activity_draws.rds"))
  expect_equal(draws_saved[, "Z[1]"], fixture$draws[, "Z[1]"])
})

test_that("recovery rejects incompatible inputs and missing cell draw columns", {
  expect_error(recover_activity(list()), "topobpa_model_fit")
  missing <- recovery_fixture(drop_variable = "Z[2]")
  expect_error(suppressWarnings(recover_activity(missing$model_fit)),
               "cell|gene|dimensions|draws")
  misaligned <- recovery_fixture()
  misaligned$model_fit$settings$cells <- rev(misaligned$model_fit$prepared$cells)
  expect_error(suppressWarnings(recover_activity(misaligned$model_fit)),
               "cell|metadata|order|match")
})

test_that("recovery can omit raw activity draws while preserving summaries", {
  fixture <- recovery_fixture()
  fit <- suppressWarnings(recover_activity(fixture$model_fit, save_activity_draws = FALSE))
  expect_s3_class(fit, "topobpa_fit")
  expect_false(file.exists(file.path(fixture$model_fit$output_dir,
                                     "weighted", "activity_draws.rds")))
  expect_true(all(fit$activity$Z_mean > 0))
})

test_that("all four workflow scripts compose with automatic graph and gene-set routing", {
  skip_if_not_installed("cmdstanr")
  fixture <- recovery_fixture()
  genes <- fixture$model_fit$prepared$genes
  cells <- fixture$model_fit$prepared$cells
  counts <- rbind(gene_B = c(2L, 5L), gene_A = c(4L, 1L),
                   outside_pathway = c(20L, 40L))
  colnames(counts) <- cells
  graph <- igraph::graph_from_data_frame(
    data.frame(from = genes[1L], to = genes[2L]), directed = TRUE)
  calls <- new.env(parent = emptyenv())
  calls$compiled <- character()
  calls$samples <- list()
  testthat::local_mocked_bindings(
    .pa_compile_model = function(version, ...) {
      calls$compiled <- c(calls$compiled, version)
      list(version = version)
    },
    .pa_sample_model = function(compiled, data, init, output_dir, seed, chains,
                                parallel_chains, iter_warmup, iter_sampling, ...) {
      calls$samples[[length(calls$samples) + 1L]] <- list(
        version = compiled$version, data = data, iter_warmup = iter_warmup,
        iter_sampling = iter_sampling, chains = chains)
      fixture$model_fit$fits$weighted
    },
    .pa_cmdstan_version = function() "test-cmdstan",
    .package = "TopoBPA"
  )
  output_dir <- tempfile("topobpa-four-scripts-")
  # Only the external CmdStan boundary is mocked; preparation, fitting dispatch,
  # draw recovery, accessors, and main-function persistence execute normally.
  result <- suppressWarnings(TopoBPA(
    counts, list(network = graph, genes = genes),
    iter_sampling = 16L, iter_warmup = 10L, chains = 2L, parallel_chains = 2L, cores = 2L,
    min_cells_expressed = 1L, anchor_gene = genes[1L], save_fit = FALSE,
    output_dir = output_dir
  ))
  expect_s3_class(result, "topobpa_collection")
  expect_identical(calls$compiled, c("weighted", "unweighted"))
  expect_identical(vapply(calls$samples, `[[`, "", "version"), c("weighted", "unweighted"))
  expect_true("gene_weights" %in% names(calls$samples[[1L]]$data))
  expect_false("gene_weights" %in% names(calls$samples[[2L]]$data))
  expect_identical(vapply(calls$samples, `[[`, 1L, "iter_sampling"), c(16L, 16L))
  expect_identical(vapply(calls$samples, `[[`, 1L, "iter_warmup"), c(10L, 10L))
  expect_identical(vapply(calls$samples, `[[`, 1L, "chains"), c(2L, 2L))
  expect_identical(dim(result$activity), c(2L, 2L))
  expect_identical(rownames(result$activity), c("network", "genes"))
  expect_identical(colnames(result$activity), cells)
  expect_identical(result$pathways$network$settings$version, "weighted")
  expect_identical(result$pathways$genes$settings$version, "unweighted")

  z <- fixture$draws[, paste0("Z[", 1:2, "]"), drop = FALSE]
  expected_medians <- unname(apply(z, 2L, stats::median))
  expected_means <- unname(colMeans(z))
  expect_equal(unname(result$activity), unname(rbind(expected_medians, expected_medians)))
  expect_identical(activity_scores(result, format = "matrix"), result$activity)
  expect_equal(unname(activity_scores(result, summary = "mean", format = "matrix")),
               unname(rbind(expected_means, expected_means)))
  long <- activity_scores(result, summary = "mean")
  expect_identical(long$pathway_id, rep(c("network", "genes"), each = 2L))
  expect_identical(long$cell_id, rep(cells, 2L))
  expect_equal(long$activity, rep(expected_means, 2L))
  expected_lower <- unname(apply(z, 2L, stats::quantile, probs = 0.025))
  expected_upper <- unname(apply(z, 2L, stats::quantile, probs = 0.975))
  expect_equal(long$lower95, rep(expected_lower, 2L))
  expect_equal(long$upper95, rep(expected_upper, 2L))
  expect_setequal(list.files(output_dir, all.files = TRUE, no.. = TRUE),
                  c("results.RData", "results_diagnostics.csv"))
  report <- read.csv(result$diagnostics_file)
  expect_equal(report, result$diagnostics)
  expect_true(all(c("pathway_id", "max_rhat", "min_ess_bulk", "divergences",
                    "max_treedepth_hits", "min_ebfmi", "strict_diagnostic_pass") %in% names(report)))
  saved <- new.env(parent = emptyenv())
  expect_identical(load(file.path(output_dir, "results.RData"), envir = saved), "results")
  for (id in names(result$pathways)) {
    expect_null(result$pathways[[id]]$fits)
    expect_identical(saved$results[[id]]$scores, result$activity[id, ])
    s <- saved$results[[id]]$summary
    expect_true(all(c("variable", "median", "lower95", "upper95", "rhat", "ess_bulk") %in% names(s)))
    expect_equal(s$median[match(paste0("Z[", 1:2, "]"), s$variable)], expected_medians)
  }
})
