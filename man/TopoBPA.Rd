\name{TopoBPA}
\alias{TopoBPA}
\title{Infer pathway activities with automatic model selection}
\description{Run data preparation, model fitting and posterior activity recovery for one pathway or a mixed KEGG list. Igraph inputs use the weighted model and gene vectors use the ordinary model.}
\usage{
TopoBPA(counts, pathways, iter_sampling = 500L, iter_warmup = 500L, chains = 4L,
    parallel_chains = 1L, output_dir = "topobpa_results", batch = NULL, size_factors = NULL,
    anchor_gene = NULL, lambda = 0.5, min_cells_expressed = 5L, seed = 20261204L, cores = 4L,
    refresh = 100L, output_file = file.path(output_dir, "results.RData"), resume = TRUE,
    rerun = FALSE, ...)

}
\arguments{
  \item{counts}{Required nonnegative integer raw expression matrix, genes in rows and cells in columns.}
  \item{pathways}{One igraph, one character gene vector, or a mixed list of these pathway objects. Igraph selects weighted fitting and a vector selects unweighted fitting.}
  \item{iter_sampling}{Retained iterations per chain.}
  \item{iter_warmup}{Warmup iterations per chain.}
  \item{chains}{Number of MCMC chains per pathway. Defaults to four.}
  \item{parallel_chains}{Concurrent chains when fitting one pathway at a time.}
  \item{output_dir}{Default directory for results.RData.}
  \item{batch}{Optional technical batch labels, one per cell; named vectors are aligned to cell IDs.}
  \item{size_factors}{Optional positive depth factors from the full expression matrix. Relative values are geometrically normalized.}
  \item{anchor_gene}{A common sign anchor, named per-pathway anchor genes, or NULL for automatic per-pathway anchors.}
  \item{lambda}{PageRank mixing strength in [0,1]. A value of zero gives equal likelihood weights.}
  \item{min_cells_expressed}{Minimum number of cells with a positive count for a retained gene.}
  \item{seed}{Nonnegative random seed for Stan and reproducible initial values.}
  \item{cores}{Total concurrent sampling budget. Defaults to four.}
  \item{refresh}{Iteration interval for each chain's console updates. Set to zero to suppress iteration updates.}
  \item{output_file}{Dataset file ending in .rds or .RData (case insensitive). An explicit path overrides output_dir. Use NULL for the detailed output directory.}
  \item{resume}{Reuse completed pathways in output_file. Set FALSE without specifying rerun to start a new file. Ignored for detailed output.}
  \item{rerun}{Skip saved pathway IDs by default. Set TRUE to refit and replace the supplied IDs. An explicit rerun takes precedence over resume. Ignored for detailed output.}
  \item{...}{Additional named arguments to \code{\link{fit_pathway_activity}}.}
}
\value{A topobpa_collection with activity, activity_summary, pathways, gene weights, diagnostics, settings, output_dir, output_file and diagnostics_file. By default the collection contains summaries without raw fits.}
\details{The coordinator computes depth on all genes and compiles each required model before launching parallel workers.
Multiple workers take individual chains in pathway order. Console progress identifies each pathway and chain.
After each completed pathway, the coordinator writes the diagnostics table in input order, one row per completed pathway. For example, \code{sample.rds} and \code{sample.RData} each produce \code{sample_diagnostics.csv}. Resuming rebuilds the report from saved results, including pathways that failed diagnostic criteria. Detailed output uses \code{diagnostics.csv}.
After all chains for a pathway finish and its summaries are recovered, the coordinator updates one dataset file containing the named list \code{results}. Each pathway has \code{scores} (posterior medians of Z named by cell) and \code{summary} (parameter summaries with intervals and diagnostics).
Supply a named subset of pathways to choose which IDs to process. New IDs are fitted in either mode. By default, saved IDs are reused even when sampler settings change. With \code{rerun = TRUE}, each successful fit replaces the corresponding entry. Other pathways remain in the dataset and CSV. The returned collection contains only the requested IDs.
Choose the subset outside TopoBPA. For example, filter a diagnostics table and use \code{pathways[ids]} to preserve pathway names. No diagnostics filter or automatic seed change is applied.
New entries store input checksums, settings, gene weights and diagnostics in an attribute. Older compact files lack these checksums and some metadata. Verify their inputs before reuse. Unavailable sampler diagnostics are reported as missing.
Read an .rds file with \code{results <- readRDS(path)}. For .RData, \code{load(path)} restores the object \code{results}.
Sampling files are temporary. For legacy CSV, RDS and chain files, set \code{output_file = NULL}. This is also required to explicitly enable save_fit or save_activity_draws.}
\seealso{\code{\link{fit_pathway_activity}}, \code{\link{activity_scores}}}
