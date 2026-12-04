kegg_kgml_fixture <- function(entries, relations = "", pathway = "path:hsa00001") {
  paste0('<pathway name="', pathway, '" org="hsa" number="00001" title="Example">',
         entries, relations, '</pathway>')
}

kegg_gene_fixture <- function() {
  TopoBPA:::.pa_kegg_gene_table(list(GENE = c(
    "1", "A, ALIAS_A; protein A", "2", "B; protein B", "3", "C; protein C",
    "4", "D; protein D", "5", "E; protein E", "6", "ISOLATE; isolated protein"
  )), organism = "hsa")
}

kegg_parse_fixture <- function(xml, genes = kegg_gene_fixture(), gene_id = "symbol") {
  TopoBPA:::.pa_kegg_parse_kgml(xml, genes, pathway_id = "hsa00001",
    pathway_name = "Example", organism = "hsa", gene_id = gene_id)
}

test_that("KEGG flat-record genes retain stable identifiers and primary symbols", {
  genes <- TopoBPA:::.pa_kegg_gene_table(list(GENE = c(
    "1", "A, ALIAS_A; description", "hsa:2", "B; description",
    "3", "protein without a symbol delimiter"
  )), "hsa")
  expect_named(genes, c("kegg_id", "symbol", "gene_id"))
  expect_identical(genes$kegg_id, c("hsa:1", "hsa:2", "hsa:3"))
  expect_identical(genes$symbol, c("A", "B", "hsa:3"))
  expect_identical(genes$gene_id, c("1", "2", "3"))
  expect_equal(nrow(TopoBPA:::.pa_kegg_gene_table(list(), "hsa")), 0)
  expect_error(TopoBPA:::.pa_kegg_gene_table(list(GENE = c("1", "A; x", "2")), "hsa"))
})

test_that("multigene nodes and nested complexes expand without inventing internal edges", {
  entries <- paste0(
    '<entry id="1" name="hsa:1 hsa:2" type="gene"/>',
    '<entry id="2" name="hsa:3" type="gene"/>',
    '<entry id="3" name="hsa:4" type="gene"/>',
    '<entry id="4" name="group:x" type="group"><component id="1"/></entry>',
    '<entry id="5" name="group:y" type="group"><component id="4"/><component id="3"/></entry>',
    '<entry id="6" name="hsa:5" type="gene"/>')
  relations <- paste0(
    '<relation entry1="5" entry2="2" type="PPrel"><subtype name="activation" value="--&gt;"/></relation>',
    '<relation entry1="2" entry2="6" type="GErel"><subtype name="repression" value="--|"/></relation>')
  graph <- kegg_parse_fixture(kegg_kgml_fixture(entries, relations))
  edges <- igraph::as_data_frame(graph, what = "edges")
  expect_s3_class(graph, "igraph")
  expect_true(igraph::is_directed(graph))
  expect_setequal(igraph::V(graph)$name, c("A", "B", "C", "D", "E", "ISOLATE"))
  expect_setequal(paste(edges$from, edges$to), c("A C", "B C", "D C", "C E"))
  expect_equal(igraph::degree(graph, v = "ISOLATE", mode = "all"), c(ISOLATE = 0))
  expect_true(all(edges$sign[edges$to == "C"] == 1))
  expect_equal(edges$sign[edges$to == "E"], -1)
  expect_identical(igraph::graph_attr(graph, "pathway_id"), "hsa00001")
  expect_identical(igraph::graph_attr(graph, "gene_id"), "symbol")
  expect_true(all(c("relation_type", "subtype", "subtype_value", "direction") %in% names(edges)))
})

test_that("undirected association is reciprocal while directed regulation is retained", {
  entries <- paste0('<entry id="1" name="hsa:1" type="gene"/>',
                    '<entry id="2" name="hsa:2" type="gene"/>',
                    '<entry id="3" name="hsa:3" type="gene"/>')
  relations <- paste0(
    '<relation entry1="1" entry2="2" type="PPrel"><subtype name="binding/association" value="---"/></relation>',
    '<relation entry1="2" entry2="3" type="PPrel"><subtype name="inhibition" value="--|"/></relation>')
  graph <- kegg_parse_fixture(kegg_kgml_fixture(entries, relations))
  edges <- igraph::as_data_frame(graph, what = "edges")
  expect_setequal(paste(edges$from, edges$to), c("A B", "B A", "B C"))
  expect_true(all(edges$direction[edges$from == "A" | edges$to == "A"] == "undirected"))
  expect_identical(edges$direction[edges$to == "C"], "directed")
  expect_equal(edges$sign[edges$to == "C"], -1)
  expect_false("weight" %in% igraph::edge_attr_names(graph))
})

test_that("duplicate symbols are merged and unmapped KGML genes stay visible", {
  genes <- TopoBPA:::.pa_kegg_gene_table(list(GENE = c(
    "1", "SAME; first", "2", "SAME; second", "3", "TARGET; target"
  )), "hsa")
  entries <- paste0('<entry id="1" name="hsa:1 hsa:2" type="gene"/>',
                    '<entry id="2" name="hsa:3 hsa:99" type="gene"/>')
  relation <- '<relation entry1="1" entry2="2" type="GErel"><subtype name="expression" value="--&gt;"/></relation>'
  graph <- kegg_parse_fixture(kegg_kgml_fixture(entries, relation), genes)
  expect_setequal(igraph::V(graph)$name, c("SAME", "TARGET", "hsa:99"))
  expect_match(igraph::vertex_attr(graph, "kegg_id", index = "SAME"), "hsa:1")
  expect_match(igraph::vertex_attr(graph, "kegg_id", index = "SAME"), "hsa:2")
  edges <- igraph::as_data_frame(graph, what = "edges")
  expect_setequal(paste(edges$from, edges$to), c("SAME TARGET", "SAME hsa:99"))
  graph_ids <- kegg_parse_fixture(kegg_kgml_fixture(entries, relation), genes, gene_id = "kegg")
  expect_setequal(igraph::V(graph_ids)$name, c("hsa:1", "hsa:2", "hsa:3", "hsa:99"))
})

test_that("missing gene relations return NULL without fabricating metabolic edges", {
  entries <- paste0('<entry id="1" name="hsa:1" type="gene" reaction="rn:R00001"/>',
                    '<entry id="2" name="cpd:C00001" type="compound"/>',
                    '<entry id="3" name="cpd:C00002" type="compound"/>')
  reaction <- '<reaction id="1" name="rn:R00001" type="irreversible"><substrate id="2" name="cpd:C00001"/><product id="3" name="cpd:C00002"/></reaction>'
  expect_null(kegg_parse_fixture(kegg_kgml_fixture(entries, reaction)))
  expect_null(kegg_parse_fixture(kegg_kgml_fixture(entries)))
})

test_that("damaged or mismatched KGML and cyclic complexes are errors", {
  expect_error(kegg_parse_fixture("<pathway>"))
  expect_error(kegg_parse_fixture("<not_a_pathway/>"))
  expect_error(kegg_parse_fixture(kegg_kgml_fixture("", pathway = "path:hsa99999")))
  entries <- paste0(
    '<entry id="1" name="group:x" type="group"><component id="2"/></entry>',
    '<entry id="2" name="group:y" type="group"><component id="1"/></entry>',
    '<entry id="3" name="hsa:3" type="gene"/>')
  relation <- '<relation entry1="1" entry2="3" type="GErel"><subtype name="expression" value="--&gt;"/></relation>'
  expect_error(kegg_parse_fixture(kegg_kgml_fixture(entries, relation)))
})
