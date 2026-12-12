# Run after installing TopoBPA:
# Rscript run_topobpa.R inputs.rds [iter_sampling] [iter_warmup] [output_dir]
# inputs.rds contains counts and pathways (one graph/vector or a named list).
# Use settings = list(cores = 32L) to distribute pathways across 32 workers.
# Each worker runs four chains sequentially by default.
# The previous single-pathway field pathway_graph is also accepted.

library(TopoBPA)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L || length(args) > 4L) {
  stop("Usage: Rscript run_topobpa.R inputs.rds [iter_sampling] [iter_warmup] [output_dir]")
}
inputs <- readRDS(args[1L])
if (!is.list(inputs) || is.null(inputs$counts) ||
    (is.null(inputs$pathways) && is.null(inputs$pathway_graph))) {
  stop("inputs.rds must contain counts and pathways (or pathway_graph).")
}
main_args <- if (is.null(inputs$settings)) list() else inputs$settings
if (!is.list(main_args) ||
    (length(main_args) && (is.null(names(main_args)) || any(!nzchar(names(main_args)))))) {
  stop("inputs$settings must be a named list of fitting arguments.")
}
controls <- setdiff(names(formals(TopoBPA)), c("...", "counts", "pathways"))
for (name in intersect(names(inputs), controls)) main_args[name] <- inputs[name]
main_args$counts <- inputs$counts
main_args$pathways <- if (is.null(inputs$pathways)) inputs$pathway_graph else inputs$pathways
if (is.null(main_args$anchor_gene) && !is.null(inputs$provenance$anchor_gene)) {
  main_args$anchor_gene <- inputs$provenance$anchor_gene
}
if (length(args) >= 2L) main_args$iter_sampling <- as.numeric(args[2L])
if (length(args) >= 3L) main_args$iter_warmup <- as.numeric(args[3L])
if (length(args) >= 4L) main_args$output_dir <- args[4L]

result <- do.call(TopoBPA, main_args)
print(result)
cat("Activity matrix: ", file.path(result$output_dir, "activity.csv"), "\n", sep = "")
