.pa_graph <- function(pathway_graph) {
  .pa_need('igraph')
  if (inherits(pathway_graph, 'igraph')) {
    graph <- pathway_graph
  } else if (is.character(pathway_graph)) {
    ids <- unique(as.character(pathway_graph))
    if (!length(ids) || anyNA(ids) || any(!nzchar(trimws(ids)))) {
      stop('A gene set must contain nonempty gene identifiers.')
    }
    graph <- igraph::make_empty_graph(n = length(ids), directed = TRUE)
    graph <- igraph::set_vertex_attr(graph, 'name', value = ids)
  } else if (methods::is(pathway_graph, 'Pathway')) {
    .pa_need('graphite')
    graph <- igraph::graph_from_graphnel(graphite::pathwayGraph(pathway_graph))
  } else if (methods::is(pathway_graph, 'graphNEL')) {
    graph <- igraph::graph_from_graphnel(pathway_graph)
  } else if (is.data.frame(pathway_graph)) {
    d <- pathway_graph
    pair <- if (all(c('from','to') %in% names(d))) c('from','to') else
      if (all(c('src','dest') %in% names(d))) c('src','dest') else
      if (all(c('source','target') %in% names(d))) c('source','target') else names(d)[1:2]
    if (length(pair) != 2L || anyNA(pair)) stop('An edge table needs from/to columns.')
    from <- as.character(d[[pair[1L]]]); to <- as.character(d[[pair[2L]]])
    if (anyNA(from) || anyNA(to) || any(!nzchar(from)) || any(!nzchar(to))) stop('Graph endpoints must be nonempty gene IDs.')
    e <- data.frame(from = from, to = to, stringsAsFactors = FALSE)
    if ('weight' %in% names(d)) e$weight <- d$weight
    if ('direction' %in% names(d)) {
      if (anyNA(d$direction) || any(!d$direction %in% c('directed','undirected'))) stop('direction must be directed or undirected.')
      undirected <- which(d$direction == 'undirected')
      if (length(undirected)) {
        reverse <- e[undirected, , drop = FALSE]
        reverse$from <- e$to[undirected]; reverse$to <- e$from[undirected]
        e <- rbind(e, reverse)
      }
    }
    graph <- igraph::graph_from_data_frame(e, directed = TRUE)
  } else stop('pathway_graph must be an igraph, a character gene set, graphite Pathway, graphNEL, or gene edge data.frame.')
  ids <- igraph::V(graph)$name
  if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) stop('Graph vertices need unique, nonempty gene names.')
  if (!length(ids)) stop('The pathway graph is empty.')
  w <- igraph::edge_attr(graph, 'weight')
  if (!is.null(w) && (!is.numeric(w) || anyNA(w) || any(!is.finite(w)) || any(w < 0))) {
    stop('PageRank edge weights must be nonnegative strengths; encode activation/inhibition separately.')
  }
  graph
}

#' Compute PageRank on a complete pathway graph
#'
#' Gene importance is computed before intersecting the network with expression
#' data. Unmeasured network nodes therefore retain their contribution to topology.
#' Activation and inhibition signs are not used as negative PageRank strengths.
#'
#' @param pathway_graph A graphite `Pathway`, an igraph graph, a `graphNEL`, or
#'   a character gene set, or an edge data frame with `from` and `to` columns.
#'   Gene sets have no edges and receive equal PageRank weights. Edge tables can include
#'   nonnegative `weight` and `direction` (`directed` or `undirected`) columns.
#' @param damping PageRank damping factor in `[0, 1)`.
#' @return A data frame with `graph_gene` and `page_rank` columns. Scores sum to
#'   one across all graph vertices.
#' @export
#' @examples
#' edges <- data.frame(from = c("A", "B", "X"), to = c("B", "C", "B"))
#' compute_gene_weights(edges)
compute_gene_weights <- function(pathway_graph, damping = 0.85) {
  if (length(damping) != 1L || !is.finite(damping) || damping < 0 || damping >= 1) {
    stop('damping must be in [0,1).', call. = FALSE)
  }
  graph <- .pa_graph(pathway_graph)
  pr <- igraph::page_rank(graph, damping = damping,
                          weights = igraph::edge_attr(graph, 'weight'))$vector
  data.frame(graph_gene = names(pr), page_rank = as.numeric(pr),
             stringsAsFactors = FALSE)
}

