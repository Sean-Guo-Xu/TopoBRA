preparation_fixture <- function() {
  counts <- rbind(
    A = c(1, 2, 3, 4, 1, 2, 3, 4),
    A = c(1, 0, 1, 0, 1, 0, 1, 0),
    B = c(0, 1, 0, 2, 0, 1, 0, 2),
    C = c(2, 1, 3, 1, 4, 1, 5, 1),
    off_pathway = c(50, 40, 30, 20, 10, 20, 30, 40)
  )
  colnames(counts) <- paste0("cell", seq_len(ncol(counts)))
  edges <- data.frame(
    from = c("A", "B", "C", "X", "X"),
    to = c("B", "C", "A", "B", "C")
  )
  list(counts = counts, graph = igraph::graph_from_data_frame(edges, directed = TRUE))
}

quiet_prepare <- function(...) suppressMessages(prepare_pathway_data(...))
