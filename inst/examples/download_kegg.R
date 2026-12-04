# Run: Rscript <installed-path>/download_kegg.R hsa kegg_hsa.rds [hsa04630,hsa04010]
library(TopoBPA)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L || length(args) > 3L) {
  stop("Usage: Rscript download_kegg.R organism output.rds [comma-separated-pathway-ids]")
}
ids <- if (length(args) == 3L) strsplit(args[3L], ",", fixed = TRUE)[[1L]] else NULL
kegg <- download_kegg(organism = args[1L], pathway_ids = ids, cache_file = args[2L])
print(attr(kegg, "kegg_metadata"))
cat("Saved ", length(kegg), " pathways to ", args[2L], "\n", sep = "")
