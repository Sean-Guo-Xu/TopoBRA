\name{pathway_weights}
\alias{pathway_weights}
\title{Extract gene weights}
\description{Inspect the exact gene weights retained during preparation and fitting.}
\usage{
pathway_weights(object) 

}
\arguments{
  \item{object}{A topobpa_fit or topobpa_collection object; pathway_weights also accepts topobpa_data.}
}
\value{A gene-level data frame of PageRank and likelihood weights.}
\seealso{\code{\link{fit_pathway_activity}}, \code{\link{activity_scores}}}
