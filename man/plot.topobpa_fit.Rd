\name{plot.topobpa_fit}
\alias{plot.topobpa_fit}
\title{Plot cell pathway activity}
\description{Plot per-cell point estimates and intervals, or grouped distributions. Grouped boxes summarize cell point estimates, not posterior group intervals.}
\usage{
\method{plot}{topobpa_fit}(x, groups = NULL, scale = c("u", "Z"), summary = c("median", "mean"), version = NULL, 
    ...) 

}
\arguments{
  \item{x}{An object of the indicated TopoBPA S3 class.}
  \item{groups}{Optional groups, one per cell. Named vectors are aligned to cell IDs.}
  \item{scale}{Positive activity Z or log activity u.}
  \item{summary}{Posterior median or mean point estimate.}
  \item{version}{Model versions: auto (input type), both, weighted, or unweighted when fitting; optional versions to select when extracting or plotting.}
  \item{...}{Additional arguments passed to printing or plotting methods, or unused where indicated.}
}
\value{The fitted object, invisibly. Called for the graphical side effect.}
\seealso{\code{\link{fit_pathway_activity}}, \code{\link{activity_scores}}}
