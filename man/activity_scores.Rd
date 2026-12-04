\name{activity_scores}
\alias{activity_scores}
\title{Extract posterior pathway activity}
\description{Extract positive or log-scale activity, intervals, and cell diagnostics without recomputing posterior means.}
\usage{
activity_scores(object, scale = c("Z", "u"), summary = c("median", "mean"), format = c("long", 
    "matrix"), version = NULL) 

}
\arguments{
  \item{object}{A topobpa_fit or topobpa_collection object; pathway_weights also accepts topobpa_data.}
  \item{scale}{Positive activity Z or log activity u.}
  \item{summary}{Posterior median or mean point estimate.}
  \item{format}{A long data frame, or a numeric matrix: pathways by cells for a collection, model versions by cells for one fitted pathway.}
  \item{version}{Model versions: auto (input type), both, weighted, or unweighted when fitting; optional versions to select when extracting or plotting.}
}
\value{A long data frame, or a numeric version-by-cell matrix of point estimates.}
\seealso{\code{\link{fit_pathway_activity}}, \code{\link{activity_scores}}}
