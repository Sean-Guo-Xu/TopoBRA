\name{recover_activity}
\alias{recover_activity}
\title{Recover posterior single-cell activity}
\description{Summarize already fitted posterior draws without compilation or sampling. Z is summarized after exponentiating each u draw.}
\usage{
recover_activity(model_fit, save_activity_draws = TRUE)

}
\arguments{
  \item{model_fit}{A topobpa_model_fit object containing raw fits, prepared inputs, settings and output location.}
  \item{save_activity_draws}{Whether to save raw per-cell posterior activity draws.}
}
\value{A topobpa_fit containing cell activity summaries, gene parameters, weights, diagnostics and settings. When save_details was FALSE, parameter_summary is returned in memory and the raw fit is released.}
\seealso{\code{\link{fit_pathway_activity}}, \code{\link{activity_scores}}}
