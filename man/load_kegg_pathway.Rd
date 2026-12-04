\name{load_kegg_pathway}
\alias{load_kegg_pathway}
\title{Load one KEGG pathway}
\description{Retrieve one element using the same KEGG download and cache contract.}
\usage{
load_kegg_pathway(pathway_id, species = "hsapiens", cache_file = NULL, gene_id = c("symbol", 
    "kegg"), refresh = FALSE, ...) 

}
\arguments{
  \item{pathway_id}{One KEGG pathway ID, such as hsa04630 or hsa:04630.}
  \item{species}{KEGG organism code or the legacy names hsapiens, mmusculus, rnorvegicus, or dmelanogaster.}
  \item{cache_file}{Optional RDS file containing the named KEGG list, incrementally saved and reused.}
  \item{gene_id}{Primary gene symbol names or original KEGG gene IDs. Missing symbols retain their KEGG IDs.}
  \item{refresh}{Whether to ignore an existing cache and retrieve a fresh KEGG snapshot.}
  \item{...}{Additional arguments passed to printing or plotting methods, or unused where indicated.}
}
\value{An igraph gene network or character gene-name vector.}
\seealso{\code{\link{fit_pathway_activity}}, \code{\link{activity_scores}}}
