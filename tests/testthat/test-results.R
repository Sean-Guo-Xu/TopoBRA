result_fixture <- function() {
  activity <- data.frame(
    cell_id = rep(c("cellB", "cellA", "cellC"), 2),
    version = rep(c("unweighted", "weighted"), each = 3),
    u_mean = c(-0.8, 0.3, 1, -0.6, 0.5, 1.1),
    stringsAsFactors = FALSE
  )
  activity$u_median <- activity$u_mean - 0.1
  activity$u_lower <- activity$u_mean - 0.6
  activity$u_upper <- activity$u_mean + 0.8
  # Preserve an independently supplied E[Z], which is not exp(E[u]).
  activity$Z_mean <- exp(activity$u_mean + 0.15)
  activity$Z_median <- exp(activity$u_median)
  activity$Z_lower <- exp(activity$u_lower)
  activity$Z_upper <- exp(activity$u_upper)
  activity$rhat_u <- rep(1.001, 6)
  activity$ess_bulk_u <- rep(1000, 6)
  weights <- data.frame(gene = c("A", "B"), weight_weighted = c(0.8, 1.2),
                        weight_unweighted = c(1, 1))
  diagnostics <- data.frame(
    version = c("unweighted", "weighted"), divergences = c(0, 0),
    max_treedepth_hits = c(0, 0), min_ebfmi = c(0.5, 0.6),
    max_rhat = c(1.001, 1.002), min_ess_bulk = c(900, 800)
  )
  structure(list(
    activity = activity, gene_weights = weights, diagnostics = diagnostics,
    settings = list(gene_count = 2L, cell_count = 3L, anchor_gene = "A",
                    chains = 4L, iter_warmup = 100L, iter_sampling = 100L,
                    version = "both", lambda = 0.5, evidence_temperature = 1),
    output_dir = tempdir()
  ), class = "topobpa_fit")
}

test_that("activity accessors preserve the requested posterior summary and scale", {
  fit <- result_fixture()
  med <- activity_scores(fit)
  expect_identical(med$cell_id, fit$activity$cell_id)
  expect_identical(med$version, fit$activity$version)
  expect_equal(med$activity, fit$activity$Z_median)
  expect_equal(med$lower95, fit$activity$Z_lower)
  expect_equal(med$upper95, fit$activity$Z_upper)

  mean_z <- activity_scores(fit, summary = "mean")
  expect_equal(mean_z$activity, fit$activity$Z_mean)
  expect_false(isTRUE(all.equal(mean_z$activity, exp(fit$activity$u_mean))))
  mean_u <- activity_scores(fit, summary = "mean", scale = "u")
  expect_equal(mean_u$activity, fit$activity$u_mean)
  expect_equal(mean_u$lower95, fit$activity$u_lower)
})

test_that("matrix access and version filtering maintain cell identities", {
  fit <- result_fixture()
  scores <- activity_scores(fit, format = "matrix")
  expect_identical(rownames(scores), c("unweighted", "weighted"))
  expect_identical(colnames(scores), c("cellB", "cellA", "cellC"))
  expect_equal(unname(scores["weighted", ]), fit$activity$Z_median[4:6])

  weighted <- activity_scores(fit, version = "weighted", scale = "u")
  expect_identical(weighted$cell_id, c("cellB", "cellA", "cellC"))
  expect_true(all(weighted$version == "weighted"))
  expect_equal(weighted$activity, fit$activity$u_median[4:6])
  expect_error(activity_scores(fit, version = "missing"))
  expect_error(activity_scores(fit, scale = "invalid"))
})

test_that("weights and diagnostics remain directly inspectable", {
  fit <- result_fixture()
  expect_identical(pathway_weights(fit), fit$gene_weights)
  expect_identical(fit_diagnostics(fit), fit$diagnostics)
})
