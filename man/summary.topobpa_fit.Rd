\name{summary.topobpa_fit}
\alias{summary.topobpa_fit}
\title{Summarize an activity fit}
\description{Return descriptive summaries of cell-level posterior activity medians; this is not a group hypothesis test.}
\usage{
\method{summary}{topobpa_fit}(object, ...) 

}
\arguments{
  \item{object}{A topobpa_fit or topobpa_collection object; pathway_weights also accepts topobpa_data.}
  \item{...}{Additional arguments passed to printing or plotting methods, or unused where indicated.}
}
\value{A summary_topobpa_fit list with settings, diagnostics, and activity_summary.}
\seealso{\code{\link{fit_pathway_activity}}, \code{\link{activity_scores}}}
