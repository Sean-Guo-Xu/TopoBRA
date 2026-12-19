# TopoBPA 0.0.0.9000

* TopoBPA now accepts named subsets of pathways. Existing IDs are skipped by default. Set rerun = TRUE to replace the supplied IDs after successful fitting. Other entries remain in both the dataset file and the diagnostics CSV.
* Write one row per completed pathway to a companion _diagnostics.csv file. The coordinator updates it after each pathway and rebuilds it from saved results on resume. The returned diagnostics_file gives its path.
* TopoBPA updates a single .rds or .RData file after each pathway finishes all its chains. Rerunning with the same output_file resumes missing pathways by default. Use resume = FALSE to restart or output_file = NULL to retain the legacy directory of detailed outputs.
* Display per-pathway CmdStan chain progress in the main R console during parallel fits. Use refresh to adjust the iteration interval or set it to zero to hide iteration updates.
* Add dynamic pathway scheduling with a default budget of four cores. Each worker runs four chains sequentially by default. Explicit parallel_chains shares the sampling budget. Results preserve input order.
* Add standalone UMI-aware KNN smoothing from ProbScorer in R/knn.R, with Harmony/UMAP inputs and cell-name alignment. Smoothing is optional post-processing of point estimates.
* Omit zero-row batch initial values when there is only one batch, avoiding dimension loss in CmdStan JSON initialization; retain matrix initialization for multiple batches.
* Correct S3 method documentation, the NEWS version heading, and the optional posterior dependency declaration for package checks.
* Initialize the package and public graph, preparation, fitting, and result APIs.
* Include ordinary and PageRank-weighted NB2 Stan models.
* Add reusable prepared-data and fitted-result S3 classes.
* Compile installed model sources in a writable cache.
* Include input/result tests, reference documentation, and an RDS command-line example.
* Download KEGG pathways as a named list of igraph gene networks or gene-name vectors, with incremental RDS caching.
* Preserve KGML relation annotations and distinguish missing networks from download errors.
* Use CmdStanR exclusively for model compilation and sampling; remove the custom native backend.
* Separate data preparation, model fitting, posterior activity recovery, and the main function into four R scripts.
* Add TopoBPA() to automatically select weighted models for igraph pathways and ordinary models for gene vectors, including mixed KEGG lists.
* Return a pathway-by-cell activity matrix and long posterior summaries from the main function.
* Keep results.R as an optional, manually called result-processing module; the main workflow does not invoke its accessors.
* Prefer Graphite's bulk KEGG networks and original user caches, with explicit provider selection and KEGG REST supplementation for missing requested IDs.
* Record provider, archive path, source timestamp and catalog coverage without treating a missing Graphite entry as a gene-only KEGG pathway.
