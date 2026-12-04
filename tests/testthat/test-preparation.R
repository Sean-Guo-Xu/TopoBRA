test_that("PageRank uses the entire graph before expression intersection", {
  x <- preparation_fixture()
  p <- quiet_prepare(x$graph, x$counts, anchor_gene = "A", min_cells_expressed = 2)
  full_pr <- igraph::page_rank(x$graph)$vector
  expected <- full_pr[p$genes] / sum(full_pr[p$genes])

  expect_s3_class(p, "topobpa_data")
  expect_identical(p$genes, c("A", "B", "C"))
  expect_identical(p$cells, colnames(x$counts))
  expect_equal(p$gene_weights$normalized_pagerank, unname(expected))
  expect_setequal(p$graph_weights$graph_gene, c("A", "B", "C", "X"))
  expect_equal(sum(p$gene_weights$weight_weighted), length(p$genes))

  induced <- igraph::induced_subgraph(x$graph, vids = p$genes)
  induced_pr <- igraph::page_rank(induced)$vector[p$genes]
  expect_gt(max(abs(unname(expected) - unname(induced_pr))), 1e-3)

  table <- compute_gene_weights(x$graph)
  expect_named(table, c("graph_gene", "page_rank"))
  expect_equal(table$page_rank[match(names(full_pr), table$graph_gene)], unname(full_pr))
  expect_equal(sum(table$page_rank), 1)
})

test_that("duplicate rows are summed and all expression genes set sequencing depth", {
  x <- preparation_fixture()
  p <- quiet_prepare(x$graph, x$counts, anchor_gene = "A", min_cells_expressed = 2)
  full_lib <- colSums(x$counts)
  expected_sf <- unname(full_lib / exp(mean(log(full_lib))))

  expect_equal(p$counts["A", ], x$counts[1, ] + x$counts[2, ])
  expect_equal(p$size_factors, expected_sf)
  expect_equal(p$original_size_factors, unname(full_lib))
  expect_equal(p$stan_data$log_size_factor, log(expected_sf))
  expect_identical(c(p$stan_data$G, p$stan_data$C, p$stan_data$B), c(3L, 8L, 1L))
  expect_identical(p$stan_data$anchor_gene, 1L)

  sparse <- quiet_prepare(x$graph, Matrix::Matrix(x$counts, sparse = TRUE),
                          anchor_gene = "A", min_cells_expressed = 2)
  expect_identical(sparse$counts, p$counts)
  expect_equal(sparse$size_factors, p$size_factors)
})

test_that("named cell covariates are aligned rather than treated positionally", {
  x <- preparation_fixture()
  cells <- colnames(x$counts)
  full_lib <- colSums(x$counts)
  batch <- stats::setNames(rep(c("b1", "b2"), each = 4), cells)
  p <- quiet_prepare(x$graph, x$counts, batch = batch[8:1],
                     size_factors = full_lib[8:1], anchor_gene = "A", min_cells_expressed = 2)

  expect_identical(p$stan_data$batch_id, rep(1:2, each = 4))
  expect_equal(p$original_size_factors, unname(full_lib))
  expect_identical(p$stan_data$B, 2L)
})

test_that("one-to-many ID mapping splits graph mass before expression filtering", {
  x <- preparation_fixture()
  graph <- igraph::graph_from_data_frame(
    data.frame(from = c("g1", "g2"), to = c("g2", "g3")), directed = TRUE
  )
  mapping <- data.frame(
    graph_gene = c("g1", "g1", "g2", "g3"),
    expression_gene = c("A", "unused_alias", "B", "C")
  )
  p <- quiet_prepare(graph, x$counts, gene_id_map = mapping,
                     anchor_gene = "A", min_cells_expressed = 2)
  pr <- igraph::page_rank(graph)$vector
  split_pr <- c(pr["g1"] / 2, pr["g2"], pr["g3"])

  expect_equal(p$gene_weights$normalized_pagerank, unname(split_pr / sum(split_pr)))
  expect_true("unused_alias" %in% p$gene_mapping$expression_gene)
  expect_false("unused_alias" %in% p$genes)
})

test_that("zero blending recovers equal likelihood weights", {
  x <- preparation_fixture()
  p <- quiet_prepare(x$graph, x$counts, anchor_gene = "A", lambda = 0,
                     min_cells_expressed = 2)
  expect_identical(p$gene_weights$weight_weighted, rep(1, 3))
  expect_identical(p$gene_weights$weight_unweighted, rep(1, 3))
})

test_that("invalid counts and misaligned inputs are rejected before fitting", {
  x <- preparation_fixture()
  bad <- x$counts
  bad[1, 1] <- 0.5
  expect_error(quiet_prepare(x$graph, bad, min_cells_expressed = 2), "integer raw counts")
  bad[1, 1] <- -1
  expect_error(quiet_prepare(x$graph, bad, min_cells_expressed = 2), "integer raw counts")
  bad[1, 1] <- NA_real_
  expect_error(quiet_prepare(x$graph, bad, min_cells_expressed = 2), "integer raw counts")
  expect_error(quiet_prepare(x$graph, x$counts, anchor_gene = "missing",
                             min_cells_expressed = 2), "anchor_gene")
  expect_error(quiet_prepare(x$graph, x$counts, lambda = 1.1), "lambda")
  expect_error(quiet_prepare(x$graph, x$counts, size_factors = rep(0, 8)), "positive")
  expect_error(quiet_prepare(x$graph, x$counts, batch = c("a", "b")), "one value per cell")
  bad_sf <- stats::setNames(rep(1, 8), paste0("unknown", seq_len(8)))
  expect_error(quiet_prepare(x$graph, x$counts, size_factors = bad_sf), "names must match")
})

test_that("signed regulation cannot be mistaken for a PageRank strength", {
  edges <- data.frame(from = c("A", "B"), to = c("B", "A"), weight = c(1, -1))
  expect_error(compute_gene_weights(edges), "nonnegative")
})

test_that("a pathway gene vector receives equal weights", {
  x <- preparation_fixture()
  p <- quiet_prepare(c("A", "B", "C"), x$counts, anchor_gene = "A",
                     min_cells_expressed = 2L, lambda = 1)
  expect_equal(p$gene_weights$normalized_pagerank, rep(1/3, 3))
  expect_equal(p$gene_weights$weight_weighted, rep(1, 3))
})

test_that("embedded graphite aliases preserve topology and PageRank mass", {
  x <- preparation_fixture()
  g <- igraph::graph_from_data_frame(data.frame(from = c('g1', 'g2', 'g3'),
    to = c('g2', 'g3', 'g2')), directed = TRUE)
  mapping <- data.frame(graph_gene = c('g1', 'g1', 'g2', 'g3'),
    expression_gene = c('A', 'unmeasured_alias', 'B', 'C'))
  g <- igraph::set_graph_attr(g, 'gene_mapping', mapping)
  p <- quiet_prepare(g, x$counts, anchor_gene = 'A', min_cells_expressed = 2L)
  pr <- igraph::page_rank(g)$vector
  expected <- c(pr[['g1']] / 2, pr[['g2']], pr[['g3']])
  expect_identical(p$genes, c('A', 'B', 'C'))
  expect_equal(p$gene_weights$normalized_pagerank, expected / sum(expected))
  expect_equal(igraph::vcount(p$graph), 3)
  expect_equal(igraph::ecount(p$graph), 3)
})
