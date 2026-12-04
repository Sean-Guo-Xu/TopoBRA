mock_fitting_stage <- function(.env = parent.frame()) {
  calls <- new.env(parent = emptyenv())
  calls$versions <- character()
  calls$samples <- list()
  testthat::local_mocked_bindings(
    .pa_cmdstan_version = function() '2.39.0',
    .pa_compile_model = function(version, cache_dir = NULL, stan_dir = NULL) {
      calls$versions <- c(calls$versions, version)
      list(version = version)
    },
    .pa_sample_model = function(compiled, data, init, output_dir, seed, chains,
                                parallel_chains, iter_warmup, iter_sampling,
                                adapt_delta, max_treedepth, refresh) {
      calls$samples[[length(calls$samples) + 1L]] <- list(
        version = compiled$version, data = data, init = init, output_dir = output_dir,
        seed = seed, chains = chains, parallel_chains = parallel_chains,
        iter_warmup = iter_warmup, iter_sampling = iter_sampling,
        adapt_delta = adapt_delta, max_treedepth = max_treedepth, refresh = refresh)
      list(summary = function(...) stop('The fitting stage must not summarize draws.'),
           draws = function(...) stop('The fitting stage must not recover activity.'),
           diagnostic_summary = function(...) stop('The fitting stage must not recover diagnostics.'))
    },
    .package = 'TopoBPA', .env = .env
  )
  calls
}

test_that('fitting routes graph inputs to the weighted target and forwards sampling counts', {
  skip_if_not_installed('cmdstanr')
  calls <- mock_fitting_stage()
  fixture <- preparation_fixture()
  prepared <- quiet_prepare(fixture$graph, fixture$counts, anchor_gene = 'A',
                             min_cells_expressed = 2L)
  out <- tempfile('weighted-fit-')
  on.exit(unlink(out, recursive = TRUE), add = TRUE)
  sampled <- suppressMessages(fit_pathway_model(prepared, iter_sampling = 75L,
    iter_warmup = 25L, chains = 2L, parallel_chains = 1L,
    evidence_temperature = 0.7, output_dir = out, save_fit = FALSE))
  expect_s3_class(sampled, 'topobpa_model_fit')
  expect_identical(names(sampled$fits), 'weighted')
  expect_identical(calls$versions, 'weighted')
  expect_false('activity' %in% names(sampled))
  expect_equal(calls$samples[[1L]]$data$gene_weights, prepared$gene_weights$weight_weighted)
  expect_equal(calls$samples[[1L]]$data$evidence_temperature, 0.7)
  expect_identical(calls$samples[[1L]]$iter_sampling, 75L)
  expect_identical(calls$samples[[1L]]$iter_warmup, 25L)
  expect_identical(calls$samples[[1L]]$chains, 2L)
  expect_identical(calls$samples[[1L]]$parallel_chains, 1L)
  expect_true(all(vapply(calls$samples[[1L]]$init,
    function(x) !'batch_free' %in% names(x), logical(1L))))
  expect_identical(sampled$settings$version, 'weighted')
  expect_identical(sampled$settings$cells, colnames(fixture$counts))
  expect_true(file.exists(file.path(out, 'prepared_inputs.rds')))
})

test_that('multiple batches retain a correctly dimensioned initialization', {
  fixture <- preparation_fixture()
  prepared <- quiet_prepare(c('A', 'B', 'C'), fixture$counts,
    anchor_gene = 'A', min_cells_expressed = 2L,
    batch = rep(c('first', 'second'), length.out = ncol(fixture$counts)))
  inits <- TopoBPA:::.pa_initial_values(prepared, chains = 2L, seed = 1L)
  for (init in inits) {
    expect_equal(dim(init$batch_free), c(1L, length(prepared$genes)))
    expect_true(all(init$batch_free == 0))
  }
})

test_that('gene vectors use the ordinary target without weighted Stan data', {
  skip_if_not_installed('cmdstanr')
  calls <- mock_fitting_stage()
  fixture <- preparation_fixture()
  prepared <- quiet_prepare(c('A', 'B', 'C'), fixture$counts, anchor_gene = 'A',
                             min_cells_expressed = 2L)
  out <- tempfile('unweighted-fit-')
  on.exit(unlink(out, recursive = TRUE), add = TRUE)
  sampled <- suppressMessages(fit_pathway_model(prepared, iter_sampling = 40L,
    iter_warmup = 10L, output_dir = out, save_fit = FALSE))
  expect_identical(calls$versions, 'unweighted')
  expect_identical(names(sampled$fits), 'unweighted')
  expect_false('gene_weights' %in% names(calls$samples[[1L]]$data))
  expect_false('evidence_temperature' %in% names(calls$samples[[1L]]$data))
  expect_identical(sampled$settings$requested_version, 'auto')
  expect_identical(sampled$settings$version, 'unweighted')
})

test_that('invalid fitting inputs fail before compilation or sampling', {
  calls <- mock_fitting_stage()
  expect_error(fit_pathway_model(list()), 'topobpa_data')
  fixture <- preparation_fixture()
  prepared <- quiet_prepare(c('A', 'B', 'C'), fixture$counts, anchor_gene = 'A',
                             min_cells_expressed = 2L)
  expect_error(fit_pathway_model(prepared, iter_sampling = 0), 'iter_sampling')
  expect_error(fit_pathway_model(prepared, iter_warmup = -1), 'iter_warmup')
  expect_identical(calls$versions, character())
  expect_length(calls$samples, 0L)
})
