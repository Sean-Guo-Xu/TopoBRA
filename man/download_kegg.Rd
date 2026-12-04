\name{download_kegg}
\alias{download_kegg}
\title{Download KEGG as a named list of graphs and gene sets}
\description{Prefer the bulk graphite KEGG collection and existing archives. Supplement missing requested pathways using official KEGG REST annotations and KGML. Cache entries and source provenance separately from model fitting.}
\usage{
download_kegg(organism = "hsa", pathway_ids = NULL, cache_file = NULL, refresh = FALSE, 
    gene_id = c("symbol", "kegg"), request_interval = 0.4, retries = 2L, quiet = FALSE, 
    source = c("auto", "graphite", "keggrest"), graphite_cache_file = NULL) 

}
\arguments{
  \item{organism}{KEGG organism code, for example hsa, mmu, or dme.}
  \item{pathway_ids}{Optional KEGG pathway IDs. With NULL, auto/graphite returns the available graphite collection and cached supplements; keggrest requests the full official KEGG catalog.}
  \item{cache_file}{Optional RDS file containing the named KEGG list, incrementally saved and reused.}
  \item{refresh}{Whether to ignore an existing cache and retrieve a fresh KEGG snapshot.}
  \item{gene_id}{Primary gene symbol names or original KEGG gene IDs. Missing symbols retain their KEGG IDs.}
  \item{request_interval}{Minimum interval between actual KEGG requests in seconds; at least 0.34.}
  \item{retries}{Number of retries for transient KEGG request failures.}
  \item{quiet}{Whether to suppress per-pathway progress messages.}
  \item{source}{Pathway source: auto prefers graphite and supplements missing requested IDs through KEGG REST; graphite is strict; keggrest uses the official REST catalog.}
  \item{graphite_cache_file}{Optional explicit graphite archive RDS. Standard existing user caches are also searched before a bulk graphite download.}
}
\value{A named list keyed by pathway ID, containing igraph objects or character gene vectors, with organism, gene_id, catalog, catalog_source and kegg_metadata attributes. The auto graphite collection is not the complete official KEGG catalog. Metadata record the actual source, cache and source timestamp; failed requests are not classified as absent networks.}
\seealso{\code{\link{fit_pathway_activity}}, \code{\link{activity_scores}}}
