\name{compute_gene_weights}
\alias{compute_gene_weights}
\title{Compute full-network gene PageRank}
\description{Compute PageRank on the complete pathway before expression intersection.}
\usage{
compute_gene_weights(pathway_graph, damping = 0.85) 

}
\arguments{
  \item{pathway_graph}{An igraph, character gene set, graphite Pathway, graphNEL, or gene edge data frame. Fitting also accepts prepared topobpa_data.}
  \item{damping}{PageRank damping factor in [0,1).}
}
\value{A data frame with graph_gene and page_rank columns.}
\examples{
edges <- data.frame(from = c("A", "B", "X"), to = c("B", "C", "B"))
compute_gene_weights(edges)
}
\seealso{\code{\link{fit_pathway_activity}}, \code{\link{activity_scores}}}
