# Test provider selection without contacting Graphite or KEGG servers.
mock_graphite_providers <- function(rest_error = NULL, .env = parent.frame()) {
  calls <- new.env(parent = emptyenv())
  calls$collections <- 0L
  calls$converted <- character()
  calls$rest_lists <- 0L
  calls$rest_gets <- character()
  catalog <- c(hsa04630 = "JAK-STAT fixture", hsa04010 = "MAPK fixture")
  xml <- paste0('<pathway name="path:hsa04630" org="hsa" number="04630">',
    '<entry id="1" name="hsa:1" type="gene"/>',
    '<entry id="2" name="hsa:2" type="gene"/>',
    '<relation entry1="1" entry2="2" type="PPrel">',
    '<subtype name="activation" value="--&gt;"/></relation></pathway>')
  testthat::local_mocked_bindings(
    .pa_graphite_collection = function(organism, graphite_cache_file = NULL, refresh = FALSE) {
      calls$collections <- calls$collections + 1L
      list(pathways = stats::setNames(as.list(names(catalog)), names(catalog)),
           catalog = catalog, source_cache = "graphite-fixture.rds",
           archive_md5 = "fixture-hash",
           timestamps = stats::setNames(rep("2026-04-25", length(catalog)), names(catalog)),
           graphite_species = "hsapiens", graphite_version = "1.58.0",
           retrieval = "existing_graphite_archive")
    },
    .pa_graphite_pathway = function(pw, organism, gene_id = c("symbol", "kegg"), collection = NULL) {
      gene_id <- match.arg(gene_id)
      calls$converted <- c(calls$converted, pw)
      genes <- if (gene_id == "symbol") c("A", "B", "C") else paste0(organism, ":", 1:3)
      g <- igraph::graph_from_data_frame(data.frame(from = genes[1], to = genes[2]),
        vertices = data.frame(name = genes), directed = TRUE)
      attrs <- list(pathway_id = pw, pathway_name = unname(catalog[[pw]]),
                    organism = organism, gene_id = gene_id, source = "graphite",
                    source_cache = "graphite-fixture.rds", source_timestamp = "2026-04-25")
      for (name in names(attrs)) g <- igraph::set_graph_attr(g, name, attrs[[name]])
      g
    },
    .pa_kegg_list = function(organism) {
      calls$rest_lists <- calls$rest_lists + 1L
      if (!is.null(rest_error)) stop(rest_error)
      c(catalog, hsa03020 = "RNA polymerase fixture")
    },
    .pa_kegg_get = function(pathway_id, kgml = FALSE) {
      calls$rest_gets <- c(calls$rest_gets, paste0(pathway_id, if (kgml) ":kgml" else ":flat"))
      if (!is.null(rest_error)) stop(rest_error)
      if (kgml) {
        if (pathway_id == "hsa04630") return(xml)
        stop(structure(list(message = "Not Found", call = NULL),
                       class = c("http_404", "error", "condition")))
      }
      genes <- if (pathway_id == "hsa03020") c("4", "D; protein D", "5", "E; protein E") else
        c("1", "A; protein A", "2", "B; protein B")
      list(list(ENTRY = pathway_id, GENE = genes))
    },
    .package = "TopoBPA", .env = .env)
  calls
}

download_graphite_fixture <- function(...) {
  download_kegg(..., request_interval = 0.34, retries = 0L, quiet = TRUE)
}

test_that("auto uses Graphite for known networks without any KEGG request", {
  calls <- mock_graphite_providers()
  x <- download_graphite_fixture("hsa", pathway_ids = c("hsa04630", "hsa04010"))
  expect_identical(names(x), c("hsa04630", "hsa04010"))
  expect_true(all(vapply(x, inherits, logical(1L), what = "igraph")))
  expect_equal(vapply(x, igraph::ecount, numeric(1L)), c(hsa04630 = 1, hsa04010 = 1))
  expect_equal(calls$collections, 1L)
  expect_identical(calls$rest_lists, 0L)
  expect_length(calls$rest_gets, 0L)
  expect_true(all(tolower(attr(x, "kegg_metadata")$source) == "graphite"))
})

test_that("full Graphite collection reports its own catalog coverage", {
  calls <- mock_graphite_providers()
  x <- download_graphite_fixture("hsa", source = "graphite")
  expect_identical(names(x), c("hsa04630", "hsa04010"))
  expect_match(tolower(attr(x, "catalog_source")), "graphite")
  expect_false("hsa03020" %in% names(x))
  expect_length(calls$rest_gets, 0L)
})

test_that("auto supplements absent Graphite entries using actual REST classification", {
  calls <- mock_graphite_providers()
  x <- download_graphite_fixture("hsa", pathway_ids = c("hsa04630", "hsa03020"))
  expect_s3_class(x[["hsa04630"]], "igraph")
  expect_type(x[["hsa03020"]], "character")
  expect_identical(as.character(x[["hsa03020"]]), c("D", "E"))
  expect_identical(calls$converted, "hsa04630")
  expect_true(calls$rest_lists >= 1L)
  expect_true(all(grepl("^hsa03020:", calls$rest_gets)))
  meta <- attr(x, "kegg_metadata")
  expect_identical(tolower(meta$source), c("graphite", "keggrest"))
})

test_that("absence from Graphite is not mistaken for absence of KGML", {
  calls <- mock_graphite_providers(rest_error = simpleError("fixture REST offline"))
  expect_error(download_graphite_fixture("hsa", pathway_ids = "hsa03020"), "REST offline")
  expect_equal(calls$collections, 1L)
})

test_that("strict Graphite source rejects missing entries without calling REST", {
  calls <- mock_graphite_providers()
  expect_error(download_graphite_fixture("hsa", pathway_ids = "hsa03020", source = "graphite"),
               "[Gg]raphite|available|collection")
  expect_identical(calls$rest_lists, 0L)
  expect_length(calls$rest_gets, 0L)
})

test_that("matching TopoBPA cache can be read without either provider", {
  calls <- mock_graphite_providers()
  cache <- tempfile(fileext = ".rds")
  on.exit(unlink(cache), add = TRUE)
  first <- download_graphite_fixture("hsa", pathway_ids = "hsa04630", cache_file = cache)
  before <- calls$collections
  converted <- calls$converted
  second <- download_graphite_fixture("hsa", pathway_ids = "hsa04630", cache_file = cache)
  expect_identical(names(second), names(first))
  expect_identical(calls$collections, before)
  expect_identical(calls$converted, converted)
  expect_identical(calls$rest_lists, 0L)
  expect_length(calls$rest_gets, 0L)
})

test_that("explicit REST bypasses Graphite and keeps KGML behavior", {
  calls <- mock_graphite_providers()
  x <- download_graphite_fixture("hsa", pathway_ids = "hsa04630", source = "keggrest")
  expect_s3_class(x[[1L]], "igraph")
  expect_equal(igraph::vcount(x[[1L]]), 2L)
  expect_identical(calls$collections, 0L)
  expect_length(calls$converted, 0L)
  expect_identical(tolower(attr(x, "kegg_metadata")$source), "keggrest")
})

test_that("explicit source does not silently reuse an incompatible cached provider", {
  calls <- mock_graphite_providers()
  cache <- tempfile(fileext = ".rds")
  on.exit(unlink(cache), add = TRUE)
  invisible(download_graphite_fixture("hsa", pathway_ids = "hsa04630", cache_file = cache,
                                     source = "graphite"))
  fetched <- tryCatch(download_graphite_fixture("hsa", pathway_ids = "hsa04630", cache_file = cache,
                                                source = "keggrest"), error = identity)
  if (inherits(fetched, "error")) {
    expect_match(conditionMessage(fetched), "source|provider|refresh|cache", ignore.case = TRUE)
  } else {
    expect_identical(tolower(attr(fetched, "kegg_metadata")$source), "keggrest")
    expect_true(length(calls$rest_gets) >= 1L)
    expect_equal(igraph::vcount(fetched[[1L]]), 2L)
  }
})
