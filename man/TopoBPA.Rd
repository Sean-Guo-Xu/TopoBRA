\name{TopoBPA}
\alias{TopoBPA}
\title{Infer pathway activities with automatic model selection}
\description{Run data preparation, model fitting and posterior activity recovery for one pathway or a mixed KEGG list. Igraph inputs use the weighted model and gene vectors use the ordinary model.}
\usage{
TopoBPA(counts, pathways, iter_sampling = 500L, iter_warmup = 500L, chains = 4L, 
    parallel_chains = 1L, output_dir = "topobpa_results", batch = NULL, size_factors = NULL, 
    anchor_gene = NULL, lambda = 0.5, min_cells_expressed = 5L, seed = 20261204L, cores = 1L, 
    ...) 

}
\arguments{
  \item{counts}{Required nonnegative integer raw expression matrix, genes in rows and cells in columns.}
  \item{pathways}{One igraph, one character gene vector, or a mixed list of these pathway objects. Igraph selects weighted fitting and a vector selects unweighted fitting.}
  \item{iter_sampling}{Retained iterations per chain.}
  \item{iter_warmup}{Warmup iterations per chain.}
  \item{chains}{Number of MCMC chains per pathway. Defaults to four.}
  \item{parallel_chains}{Maximum concurrent chains per pathway. Defaults to one, so the chains run sequentially.}
  \item{output_dir}{Directory for summaries, posterior draws, and chain outputs.}
  \item{batch}{Optional technical batch labels, one per cell; named vectors are aligned to cell IDs.}
  \item{size_factors}{Optional positive depth factors from the full expression matrix. Relative values are geometrically normalized.}
  \item{anchor_gene}{A common sign anchor, named per-pathway anchor genes, or NULL for automatic per-pathway anchors.}
  \item{lambda}{PageRank mixing strength in [0,1]. A value of zero gives equal likelihood weights.}
  \item{min_cells_expressed}{Minimum number of cells with a positive count for a retained gene.}
  \item{seed}{Nonnegative random seed for Stan and reproducible initial values.}
  \item{cores}{Positive integer budget for concurrent sampling, default one. Each available worker takes one pathway at a time. If omitted, explicit parallel_chains still runs that many chains for a single pathway at a time.}
  \item{...}{Additional arguments passed to printing or plotting methods, or unused where indicated.}
}
\value{A topobpa_collection list with activity (pathway-by-cell positive Z medians), activity_summary (long posterior intervals), individual fitted pathways, gene weights, diagnostics, settings and output_dir.}
\details{The coordinator computes depth on all genes and compiles each required model before launching parallel workers.
With the default sequential chains, cores = 32 fits up to 32 pathways at once. Each free worker takes the next pathway immediately. Results retain input order.
Explicit chain concurrency is capped at the smaller of chains and cores. The number of pathway workers is the smaller of the pathway count and floor(cores / effective parallel chains).
Worker output is recorded in workers.log for multi-worker runs. The sampling budget does not pin processes to physical cores.}
\seealso{\code{\link{fit_pathway_activity}}, \code{\link{activity_scores}}}
