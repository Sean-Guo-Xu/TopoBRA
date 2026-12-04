test_that("UMI-aware KNN smoothing follows the specified mixture", {
  scores <- rbind(
    pathway_1 = c(A = 0.9, B = 0.3, C = 0.6, D = 0.1),
    pathway_2 = c(A = 0.2, B = 0.8, C = 0.4, D = 0.7)
  )
  harmony <- rbind(
    D = c(10, 0),
    C = c(3, 0),
    A = c(0, 0),
    B = c(1, 0)
  )
  umi <- c(C = 60, A = 90, D = 100, B = 30)

  result <- smooth_pathway_scores_knn(scores, harmony, umi, k = 2)

  # For A: neighbours B and C; inverse-distance weights are 3/4 and 1/4.
  # mean neighbour UMI = 45, so the retained fraction is 90 / (90 + 45) = 2/3.
  neighbour_score <- 0.75 * scores[, "B"] + 0.25 * scores[, "C"]
  expected_a <- (2 / 3) * scores[, "A"] + (1 / 3) * neighbour_score

  expect_equal(result[, "A"], expected_a)
  expect_identical(dim(result), dim(scores))
  expect_identical(dimnames(result), dimnames(scores))
})

test_that("coincident Harmony neighbours are weighted equally", {
  scores <- matrix(
    c(1, 0, 0.5),
    nrow = 1,
    dimnames = list("pathway", c("A", "B", "C"))
  )
  harmony <- matrix(
    c(0, 0, 0, 0, 1, 0),
    ncol = 2,
    byrow = TRUE,
    dimnames = list(c("A", "B", "C"), c("UMAP_1", "UMAP_2"))
  )
  umi <- c(A = 100, B = 100, C = 100)

  result <- smooth_pathway_scores_knn(scores, harmony, umi, k = 1)

  expect_equal(result[, "A"], 0.5)
  expect_equal(result[, "B"], 0.5)
})

test_that("invalid neighbourhood inputs are rejected", {
  scores <- matrix(1:6, nrow = 2, dimnames = list(NULL, c("A", "B", "C")))
  harmony <- matrix(1:6, ncol = 2, dimnames = list(c("A", "B", "C"), NULL))

  expect_error(
    smooth_pathway_scores_knn(scores, harmony, c(A = 10, B = 20, C = 30), k = 3),
    "smaller than the number of cells"
  )
  expect_error(
    smooth_pathway_scores_knn(scores, harmony[-1, ], c(A = 10, B = 20, C = 30), k = 1),
    "missing from harmony_embeddings"
  )
})

test_that("UMAP is a supported smoothing embedding", {
  scores <- matrix(1:6, nrow = 2, dimnames = list(NULL, c("A", "B", "C")))
  embedding <- matrix(1:6, ncol = 2, dimnames = list(c("A", "B", "C"), NULL))
  umi <- c(A = 10, B = 20, C = 30)

  harmony_result <- smooth_pathway_scores_knn(scores, embedding, umi, k = 1)
  umap_result <- smooth_pathway_scores_knn(
    score_matrix = scores,
    umap_embeddings = embedding,
    umi = umi,
    k = 1,
    embedding_method = "umap"
  )

  expect_equal(umap_result, harmony_result)
})

test_that("embedding method and input must agree", {
  scores <- matrix(1:6, nrow = 2, dimnames = list(NULL, c("A", "B", "C")))
  embedding <- matrix(1:6, ncol = 2, dimnames = list(c("A", "B", "C"), NULL))
  umi <- c(A = 10, B = 20, C = 30)

  expect_error(
    smooth_pathway_scores_knn(
      scores, harmony_embeddings = embedding, umi = umi, k = 1,
      embedding_method = "umap"
    ),
    "umap_embeddings must be supplied"
  )
  expect_error(
    smooth_pathway_scores_knn(
      scores, harmony_embeddings = embedding, umap_embeddings = embedding,
      umi = umi, k = 1
    ),
    "Supply only one"
  )
})

test_that("TopoBPA positive and log scores retain scale and input values", {
  scores <- rbind(Z = c(A = 2, B = 6, C = 10),
                  u = c(A = -2, B = 0, C = 4),
                  constant = c(A = 7, B = 7, C = 7))
  original <- scores
  embedding <- matrix(c(0, 1, 4), ncol = 1,
                      dimnames = list(c('A', 'B', 'C'), NULL))
  out <- smooth_pathway_scores_knn(scores, umi = c(A = 10, B = 30, C = 20),
                                   umap_embeddings = embedding, k = 1)
  expect_equal(out[, 'A'], 0.25 * scores[, 'A'] + 0.75 * scores[, 'B'])
  expect_equal(unname(out['constant', ]), rep(7, 3))
  expect_true(all(out['Z', ] > 1))
  expect_identical(scores, original)
})

test_that("coincident neighbours exclude self and split neighbour weight", {
  scores <- matrix(c(2, 8, 14), nrow = 1,
                   dimnames = list('pathway', c('A', 'B', 'C')))
  embedding <- matrix(0, nrow = 3, ncol = 2)
  out <- smooth_pathway_scores_knn(scores, umap_embeddings = embedding,
                                   umi = rep(10, 3), k = 2)
  expect_equal(unname(out[1, ]), c(6.5, 8, 9.5))
})

test_that("ambiguous cell names and malformed numeric inputs fail clearly", {
  scores <- matrix(1:3, nrow = 1, dimnames = list(NULL, c('A', 'B', 'C')))
  embedding <- matrix(1:3, ncol = 1)
  for (bad_k in list('1', TRUE, Inf, NA_real_, 1.5, 0, 2^32)) {
    expect_error(smooth_pathway_scores_knn(scores, embedding, rep(10, 3),
                                          k = bad_k), 'positive integer')
  }
  expect_error(smooth_pathway_scores_knn(scores, embedding, matrix(10, 3, 1),
                                        k = 1), 'numeric vector')
  colnames(scores) <- c('A', 'A', 'C')
  expect_error(smooth_pathway_scores_knn(scores, embedding, rep(10, 3), k = 1),
               'cell names must be nonempty and unique')
})
