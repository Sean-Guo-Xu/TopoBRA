\name{fit_pathway_activity}
\alias{fit_pathway_activity}
\title{Fit Bayesian single-cell pathway activity models}
\description{Fit an ordinary NB2 latent-factor model, a PageRank-weighted generalized posterior, or both.}
\usage{
fit_pathway_activity(pathway_graph, counts = NULL, batch = NULL, size_factors = NULL, version = c("auto",
    "weighted", "unweighted", "both"), gene_id_map = NULL, annotation_db = NULL, anchor_gene = NULL,
    output_dir = "topobpa_results", chains = 4L, parallel_chains = 1L, iter_warmup = 500L,
    iter_sampling = 500L, lambda = 0.5, evidence_temperature = 1, seed = 20261204L,
    adapt_delta = 0.95, max_treedepth = 12L, refresh = 100L, min_cells_expressed = 5L,
    min_genes = 2L, damping = 0.85, max_dense_elements = 5e+07, alpha_prior_mean = NULL,
    alpha_prior_sd = 2.5, beta_scale_prior = 1, batch_prior_sd = 0.5, log_phi_prior_mean = log(5),
    log_phi_prior_sd = 1.5, cmdstan_path = NULL, stan_dir = NULL, save_fit = TRUE,
    save_activity_draws = TRUE, cache_dir = NULL, save_details = TRUE)

}
\arguments{
  \item{pathway_graph}{An igraph, character gene set, graphite Pathway, graphNEL, or gene edge data frame. Fitting also accepts prepared topobpa_data.}
  \item{counts}{Nonnegative integer raw counts, with genes in rows and cells in columns. Omit when fitting prepared data.}
  \item{batch}{Optional technical batch labels, one per cell; named vectors are aligned to cell IDs.}
  \item{size_factors}{Optional positive depth factors from the full expression matrix. Relative values are geometrically normalized.}
  \item{version}{Model versions: auto (input type), both, weighted, or unweighted when fitting; optional versions to select when extracting or plotting.}
  \item{gene_id_map}{Optional graph-to-expression ID mapping, as a named character vector or a data frame with graph_gene and expression_gene columns.}
  \item{annotation_db}{Optional AnnotationDbi organism-package name. Human KEGG Pathway inputs can select org.Hs.eg.db automatically.}
  \item{anchor_gene}{One retained gene with a positive loading, fixing the sign of the latent coordinate. NULL selects a variable gene automatically.}
  \item{output_dir}{Directory for summaries, posterior draws, and chain outputs.}
  \item{chains}{Number of MCMC chains per pathway. Defaults to four.}
  \item{parallel_chains}{Maximum concurrent chains per pathway. Defaults to one, so the chains run sequentially.}
  \item{iter_warmup}{Warmup iterations per chain.}
  \item{iter_sampling}{Retained iterations per chain.}
  \item{lambda}{PageRank mixing strength in [0,1]. A value of zero gives equal likelihood weights.}
  \item{evidence_temperature}{Positive multiplier of the weighted log likelihood; unused by the ordinary target.}
  \item{seed}{Nonnegative random seed for Stan and reproducible initial values.}
  \item{adapt_delta}{NUTS target acceptance rate strictly between zero and one.}
  \item{max_treedepth}{Positive maximum NUTS tree depth.}
  \item{refresh}{Iteration progress interval; zero suppresses updates.}
  \item{min_cells_expressed}{Minimum number of cells with a positive count for a retained gene.}
  \item{min_genes}{Minimum number of retained genes; at least two are required.}
  \item{damping}{PageRank damping factor in [0,1).}
  \item{max_dense_elements}{Upper limit on elements in the selected dense Stan count matrix.}
  \item{alpha_prior_mean}{Optional intercept prior centers, scalar or per retained gene. NULL uses broad data-centered priors.}
  \item{alpha_prior_sd}{Positive standard deviation of gene intercept priors.}
  \item{beta_scale_prior}{Positive scale of the half-normal shared loading-scale prior.}
  \item{batch_prior_sd}{Positive standard deviation of gene-specific batch effects.}
  \item{log_phi_prior_mean}{Mean of the log NB2 dispersion prior.}
  \item{log_phi_prior_sd}{Positive standard deviation of the log NB2 dispersion prior.}
  \item{cmdstan_path}{Optional CmdStan directory. The previous CmdStanR path setting is restored after fitting.}
  \item{stan_dir}{Optional custom Stan source directory. Installed package sources are used by default.}
  \item{save_fit}{Whether to save each backend fit object.}
  \item{save_activity_draws}{Whether to save raw per-cell posterior activity draws.}
  \item{cache_dir}{Writable compiled-model cache; defaults to option TopoBPA.cache_dir or the user package cache.}
  \item{save_details}{Write pathway files and retain live fits after recovery. Low-level calls still require a directory for CmdStan chain files.}
}
\value{A topobpa_fit containing activity, gene_parameters, gene_weights, diagnostics and settings. Detailed mode retains live fits and writes result.rds. Otherwise the result includes parameter_summary.}
\details{The log activity u has a standard normal reference prior and Z = exp(u).
Gene loadings are signed, with one positive anchor. NB2 has variance mu + mu squared / phi.
PageRank is computed on the full graph, then ID mapping and expression filtering are applied.
For G retained genes, w = (1 - lambda) + lambda * G * r, with r summing to one.
The weighted target counts the prior once and multiplies each gene log likelihood by its weight and temperature.
Weighted intervals describe a generalized posterior and require separate calibration.
This is relative transcriptional activity, not a direct functional or causal measurement.}
\seealso{\code{\link{fit_pathway_activity}}, \code{\link{activity_scores}}}
