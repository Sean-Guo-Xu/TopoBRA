test_that("a free PSOCK worker takes the next pathway and results retain input order", {
  # Use actual sockets and preparation, replacing only the Stan work. The
  # first job waits for job 3 to show it was dispatched while job 1 was busy.
  worker <- function(job) {
    ready <- file.path(dirname(job$args$output_dir), "third-started")
    if (job$index == 1L) {
      deadline <- Sys.time() + 15
      while (!file.exists(ready) && Sys.time() < deadline) Sys.sleep(0.05)
      stopifnot(file.exists(ready))
    }
    if (job$index == 3L) file.create(ready)
    p <- job$args$pathway_graph
    stopifnot(is.null(job$args$counts), inherits(p, "topobpa_data"))
    list(activity = data.frame(cell_id = p$cells, version = p$model_version,
                               Z_median = as.numeric(job$index)),
         diagnostics = data.frame(version = p$model_version, pid = Sys.getpid(),
                                  anchor = p$anchor_gene, seed = job$args$seed),
         gene_weights = p$gene_weights, depths = p$original_size_factors,
         directory = basename(job$args$output_dir))
  }
  environment(worker) <- baseenv()
  init <- function(compiled) NULL
  environment(init) <- baseenv()
  testthat::local_mocked_bindings(
    .pa_compile_pathways = function(jobs) NULL,
    .pa_init_models = init, .pa_run_pathway = worker, .package = "TopoBPA")
  x <- preparation_fixture()
  paths <- list(first = x$graph, second = c("A", "B"), third = c("B", "C"))
  out <- tempfile("topobpa-workers-")
  result <- TopoBPA(Matrix::Matrix(x$counts, sparse = TRUE), paths, cores = 2L,
                    seed = 78L, min_cells_expressed = 2L, output_dir = out, output_file = NULL,
                    anchor_gene = c(third = "C", first = "A", second = "B"))
  d <- result$diagnostics
  expect_identical(d$pathway_id, names(paths))
  expect_identical(d$version, c("weighted", "unweighted", "unweighted"))
  expect_identical(d$anchor, c("A", "B", "C"))
  expect_true(all(d$seed == 78L))
  expect_false(d$pid[1] == d$pid[2])
  expect_identical(d$pid[2], d$pid[3])
  expect_identical(rownames(result$activity), names(paths))
  expect_identical(result$diagnostics_file, file.path(result$output_dir, "diagnostics.csv"))
  expect_equal(read.csv(result$diagnostics_file), result$diagnostics)
  expect_equal(unname(result$activity[, 1]), 1:3)
  expect_equal(result$pathways$third$depths, unname(colSums(x$counts)))
  expect_identical(result$pathways$third$directory, "003_third")
  expect_identical(readRDS(file.path(out, "result.rds"))$activity, result$activity)
})
