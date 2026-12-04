\name{fit_diagnostics}
\alias{fit_diagnostics}
\title{Extract sampling diagnostics}
\description{Inspect per-version divergences, tree depth, E-BFMI, R-hat, and effective sample sizes.}
\usage{
fit_diagnostics(object) 

}
\arguments{
  \item{object}{A topobpa_fit or topobpa_collection object; pathway_weights also accepts topobpa_data.}
}
\value{A per-version diagnostic data frame.}
\seealso{\code{\link{fit_pathway_activity}}, \code{\link{activity_scores}}}
