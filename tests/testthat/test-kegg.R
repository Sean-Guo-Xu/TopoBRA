# Offline transport fixtures; these tests do not contact the KEGG service.
kegg_download_fixture <- function() {
  xml <- paste0(
    '<pathway name="path:hsa04630" org="hsa" number="04630" title="Graph pathway">',
    '<entry id="1" name="hsa:1" type="gene"/>',
    '<entry id="2" name="hsa:2" type="gene"/>',
    '<entry id="3" name="hsa:3" type="gene"/>',
    '<relation entry1="1" entry2="2" type="PPrel">',
    '<subtype name="activation" value="--&gt;"/></relation></pathway>'
  )
  records <- list(
    hsa04630 = list(ENTRY = "hsa04630", NAME = "Graph pathway",
                   GENE = c("1", "A; protein A", "2", "B, BB; protein B", "3", "C; protein C")),
    hsa00001 = list(ENTRY = "hsa00001", NAME = "Gene-only pathway",
                   GENE = c("4", "D; protein D", "5", "E; protein E"))
  )
  list(xml = xml, records = records,
       catalog = c("path:hsa04630" = "Graph pathway", "hsa00001" = "Gene-only pathway"))
}

kegg_not_found <- function() {
  structure(list(message = "Not Found", call = NULL),
            class = c("http_404", "error", "condition"))
}

mock_kegg_transport <- function(fixture = kegg_download_fixture(),
                                kgml_error = kegg_not_found(), empty_genes = FALSE,
                                .env = parent.frame()) {
  calls <- new.env(parent = emptyenv())
  calls$list <- character()
  calls$get <- character()
  testthat::local_mocked_bindings(
    .pa_kegg_list = function(organism) {
      calls$list <- c(calls$list, organism)
      fixture$catalog
    },
    .pa_kegg_get = function(pathway_id, kgml = FALSE) {
      calls$get <- c(calls$get, paste0(pathway_id, if (kgml) ":kgml" else ":flat"))
      if (kgml) {
        if (pathway_id == "hsa04630") return(fixture$xml)
        stop(kgml_error)
      }
      record <- fixture$records[[pathway_id]]
      if (empty_genes) record$GENE <- NULL
      list(record)
    },
    .package = "TopoBPA", .env = .env
  )
  calls
}

download_kegg_offline <- function(...) {
  download_kegg(..., source = "keggrest", request_interval = 0.34, retries = 0L, quiet = TRUE)
}

test_that("KEGG collections contain graphs and gene vectors under stable IDs", {
  calls <- mock_kegg_transport()
  pathways <- download_kegg_offline("hsa")
  expect_type(pathways, "list")
  expect_identical(names(pathways), c("hsa04630", "hsa00001"))
  expect_s3_class(pathways[["hsa04630"]], "igraph")
  expect_setequal(igraph::V(pathways[["hsa04630"]])$name, c("A", "B", "C"))
  expect_equal(igraph::ecount(pathways[["hsa04630"]]), 1L)
  expect_type(pathways[["hsa00001"]], "character")
  expect_identical(as.character(pathways[["hsa00001"]]), c("D", "E"))
  expect_identical(calls$list, "hsa")
  metadata <- attr(pathways, "kegg_metadata")
  expect_true(all(c("pathway_id", "pathway_name", "type", "status", "n_genes", "n_edges") %in% names(metadata)))
  expect_setequal(metadata$pathway_id, names(pathways))
})

test_that("a KGML outage is not silently classified as a gene-only pathway", {
  offline <- simpleError("simulated offline timeout")
  mock_kegg_transport(kgml_error = offline)
  expect_error(download_kegg_offline("hsa", pathway_ids = "hsa00001"), "offline timeout")
})

test_that("a pathway without gene annotations is retained as an empty vector", {
  mock_kegg_transport(empty_genes = TRUE)
  pathways <- download_kegg_offline("hsa", pathway_ids = "hsa00001")
  expect_identical(names(pathways), "hsa00001")
  expect_type(pathways[[1L]], "character")
  expect_length(pathways[[1L]], 0L)
})

test_that("KEGG identifiers can be kept instead of symbols", {
  mock_kegg_transport()
  pathways <- download_kegg_offline("hsa", gene_id = "kegg")
  expect_setequal(igraph::V(pathways[["hsa04630"]])$name, paste0("hsa:", 1:3))
  expect_identical(as.character(pathways[["hsa00001"]]), c("hsa:4", "hsa:5"))
})

test_that("subset caches resume missing pathways and a full cache is offline", {
  calls <- mock_kegg_transport()
  cache <- tempfile(fileext = ".rds")
  on.exit(unlink(cache), add = TRUE)
  one <- download_kegg_offline("hsa", pathway_ids = "path:hsa04630", cache_file = cache)
  expect_identical(names(one), "hsa04630")
  expect_true(file.exists(cache))
  first_count <- length(calls$get)
  completed <- download_kegg_offline("hsa", cache_file = cache)
  expect_identical(names(completed), c("hsa04630", "hsa00001"))
  expect_true(length(calls$get) > first_count)
  expect_equal(sum(grepl("^hsa04630:", calls$get)), 2L)
  get_before <- calls$get
  list_before <- calls$list
  cached <- download_kegg_offline("hsa", cache_file = cache)
  expect_identical(calls$get, get_before)
  expect_identical(calls$list, list_before)
  expect_identical(names(cached), names(completed))
  expect_identical(as.character(cached[["hsa00001"]]), c("D", "E"))
})

test_that("cache organism and ID settings cannot be mixed", {
  calls <- mock_kegg_transport()
  cache <- tempfile(fileext = ".rds")
  on.exit(unlink(cache), add = TRUE)
  invisible(download_kegg_offline("hsa", pathway_ids = "hsa04630", cache_file = cache))
  get_before <- calls$get
  expect_error(download_kegg_offline("dme", cache_file = cache), "organism|hsa")
  expect_error(download_kegg_offline("hsa", cache_file = cache, gene_id = "kegg"), "gene_id|symbol")
  expect_identical(calls$get, get_before)
})

test_that("refresh downloads a new snapshot and selected IDs are validated", {
  calls <- mock_kegg_transport()
  cache <- tempfile(fileext = ".rds")
  on.exit(unlink(cache), add = TRUE)
  invisible(download_kegg_offline("hsa", pathway_ids = "hsa04630", cache_file = cache))
  count <- length(calls$get)
  invisible(download_kegg_offline("hsa", pathway_ids = "hsa04630", cache_file = cache, refresh = TRUE))
  expect_true(length(calls$get) > count)
  expect_equal(length(calls$list), 2L)
  expect_error(download_kegg_offline("hsa", pathway_ids = "dme04630"), "pathway|organism|hsa")
  expect_error(download_kegg_offline("hsa", pathway_ids = "hsa99999"), "pathway|catalog|found|available")
})

test_that("the single-pathway loader returns an element of the same contract", {
  mock_kegg_transport()
  graph <- load_kegg_pathway("hsa:04630", species = "hsapiens",
                             source = "keggrest", request_interval = 0.34, retries = 0L, quiet = TRUE)
  expect_s3_class(graph, "igraph")
  expect_setequal(igraph::V(graph)$name, c("A", "B", "C"))
})
