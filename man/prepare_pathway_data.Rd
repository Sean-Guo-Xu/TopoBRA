\name{prepare_pathway_data}
\alias{prepare_pathway_data}
\title{Prepare a pathway and raw counts for Stan}
\description{Validate counts, map gene IDs, filter overlap, and prepare shared inputs for both models.}
\usage{
prepare_pathway_data(pathway_graph, counts, batch = NULL, size_factors = NULL, gene_id_map = NULL, 
    annotation_db = NULL, anchor_gene = NULL, lambda = 0.5, damping = 0.85, min_cells_expressed = 5L, 
    min_genes = 2L, max_dense_elements = 5e+07, alpha_prior_mean = NULL, alpha_prior_sd = 2.5, 
    beta_scale_prior = 1, batch_prior_sd = 0.5, log_phi_prior_mean = log(5), log_phi_prior_sd = 1.5) 

}
\arguments{
  \item{pathway_graph}{An igraph, character gene set, graphite Pathway, graphNEL, or gene edge data frame. Fitting also accepts prepared topobpa_data.}
  \item{counts}{Nonnegative integer raw counts, with genes in rows and cells in columns. Omit when fitting prepared data.}
  \item{batch}{Optional technical batch labels, one per cell; named vectors are aligned to cell IDs.}
  \item{size_factors}{Optional positive depth factors from the full expression matrix. Relative values are geometrically normalized.}
  \item{gene_id_map}{Optional graph-to-expression ID mapping, as a named character vector or a data frame with graph_gene and expression_gene columns.}
  \item{annotation_db}{Optional AnnotationDbi organism-package name. Human KEGG Pathway inputs can select org.Hs.eg.db automatically.}
  \item{anchor_gene}{One retained gene with a positive loading, fixing the sign of the latent coordinate. NULL selects a variable gene automatically.}
  \item{lambda}{PageRank mixing strength in [0,1]. A value of zero gives equal likelihood weights.}
  \item{damping}{PageRank damping factor in [0,1).}
  \item{min_cells_expressed}{Minimum number of cells with a positive count for a retained gene.}
  \item{min_genes}{Minimum number of retained genes; at least two are required.}
  \item{max_dense_elements}{Upper limit on elements in the selected dense Stan count matrix.}
  \item{alpha_prior_mean}{Optional intercept prior centers, scalar or per retained gene. NULL uses broad data-centered priors.}
  \item{alpha_prior_sd}{Positive standard deviation of gene intercept priors.}
  \item{beta_scale_prior}{Positive scale of the half-normal shared loading-scale prior.}
  \item{batch_prior_sd}{Positive standard deviation of gene-specific batch effects.}
  \item{log_phi_prior_mean}{Mean of the log NB2 dispersion prior.}
  \item{log_phi_prior_sd}{Positive standard deviation of the log NB2 dispersion prior.}
}
\value{A topobpa_data list containing Stan data, counts, weights, mappings, gene and cell IDs, and depth factors.}
\details{The log activity u has a standard normal reference prior and Z = exp(u).
Gene loadings are signed, with one positive anchor. NB2 has variance mu + mu squared / phi.
PageRank is computed on the full graph, then ID mapping and expression filtering are applied.
For G retained genes, w = (1 - lambda) + lambda * G * r, with r summing to one.
The weighted target counts the prior once and multiplies each gene log likelihood by its weight and temperature.
Weighted intervals describe a generalized posterior and require separate calibration.
This is relative transcriptional activity, not a direct functional or causal measurement.}
\seealso{\code{\link{fit_pathway_activity}}, \code{\link{activity_scores}}}
