\name{fit_pathway_model}
\alias{fit_pathway_model}
\title{Fit prepared pathway data}
\description{Sample Stan models using CmdStanR. This stage does not recover posterior activity summaries.}
\usage{
fit_pathway_model(prepared, version = c("auto", "weighted", "unweighted", "both"), output_dir = "topobpa_results",
    chains = 4L, parallel_chains = 1L, iter_warmup = 500L, iter_sampling = 500L, evidence_temperature = 1,
    seed = 20261204L, adapt_delta = 0.95, max_treedepth = 12L, refresh = 100L, cmdstan_path = NULL,
    stan_dir = NULL, save_fit = TRUE, cache_dir = NULL, save_details = TRUE)

}
\arguments{
  \item{prepared}{A topobpa_data object returned by prepare_pathway_data().}
  \item{version}{Model versions: auto (input type), both, weighted, or unweighted when fitting; optional versions to select when extracting or plotting.}
  \item{output_dir}{Directory for summaries, posterior draws, and chain outputs.}
  \item{chains}{Number of MCMC chains per pathway. Defaults to four.}
  \item{parallel_chains}{Maximum concurrent chains per pathway. Defaults to one, so the chains run sequentially.}
  \item{iter_warmup}{Warmup iterations per chain.}
  \item{iter_sampling}{Retained iterations per chain.}
  \item{evidence_temperature}{Positive multiplier of the weighted log likelihood; unused by the ordinary target.}
  \item{seed}{Nonnegative random seed for Stan and reproducible initial values.}
  \item{adapt_delta}{NUTS target acceptance rate strictly between zero and one.}
  \item{max_treedepth}{Positive maximum NUTS tree depth.}
  \item{refresh}{Iteration progress interval; zero suppresses updates.}
  \item{cmdstan_path}{Optional CmdStan directory. The previous CmdStanR path setting is restored after fitting.}
  \item{stan_dir}{Optional custom Stan source directory. Installed package sources are used by default.}
  \item{save_fit}{Whether to save each backend fit object.}
  \item{cache_dir}{Writable compiled-model cache; defaults to option TopoBPA.cache_dir or the user package cache.}
  \item{save_details}{Write pathway files and retain live fits after recovery. Low-level calls still require a directory for CmdStan chain files.}
}
\value{A topobpa_model_fit list with raw fits, prepared data, settings and output_dir.}
\seealso{\code{\link{fit_pathway_activity}}, \code{\link{activity_scores}}}
