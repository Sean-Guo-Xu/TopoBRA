\name{smooth_pathway_scores_knn}
\alias{smooth_pathway_scores_knn}
\title{Smooth pathway scores with UMI-aware KNN weights}
\description{Optional post-processing ported from ProbScorer. Combine each cell's pathway scores with inverse-distance-weighted neighbour scores in supplied Harmony or UMAP coordinates.}
\usage{
smooth_pathway_scores_knn(score_matrix, harmony_embeddings = NULL, umi, k = 15, umap_embeddings = NULL, 
    embedding_method = c("auto", "harmony", "umap")) 

}
\arguments{
  \item{score_matrix}{Finite numeric matrix with pathways in rows and cells in columns. Supports positive Z or log-scale u point estimates.}
  \item{harmony_embeddings}{Harmony coordinates, cells by dimensions, as a numeric matrix or data frame. Row names are aligned to score_matrix cell names when both are present; otherwise row order is used.}
  \item{umi}{Positive numeric vector of total UMI counts per cell from the full raw count matrix. Named values are aligned to score_matrix cell names; otherwise column order is used.}
  \item{k}{Positive integer number of neighbouring cells, strictly smaller than the number of cells. The query cell itself is excluded.}
  \item{umap_embeddings}{UMAP coordinates, cells by dimensions, with the same alignment rules as harmony_embeddings. Supply only one embedding.}
  \item{embedding_method}{Neighbourhood embedding: auto detects the supplied embedding; harmony or umap requires the corresponding input. The function does not compute embeddings.}
}
\value{A numeric matrix with the same dimensions, names and ordering as score_matrix. Input point estimates, posterior intervals and diagnostics are not modified.}
\details{The retained fraction of the cell's own score is its UMI count divided by the sum of its UMI count and the arithmetic mean UMI count of its k neighbours.
The remaining fraction is a weighted average of neighbour scores, with weights proportional to inverse Euclidean distance.
Distances at most sqrt(.Machine$double.eps) are treated as coincident: these neighbours share all neighbour weight equally.
Smoothing operates on the supplied scale; smoothing Z is generally different from exponentiating smoothed u.
This is post-processing of point estimates, not posterior inference or a remedy for poor MCMC convergence.}
\examples{
scores <- matrix(c(1, 3, 5), nrow = 1,
                 dimnames = list("pathway", c("A", "B", "C")))
embedding <- matrix(c(0, 1, 3), ncol = 1,
                    dimnames = list(c("A", "B", "C"), "UMAP_1"))
smooth_pathway_scores_knn(scores, umap_embeddings = embedding,
                          umi = c(A = 10, B = 20, C = 30), k = 1)
}
\seealso{\code{\link{fit_pathway_activity}}, \code{\link{activity_scores}}}
