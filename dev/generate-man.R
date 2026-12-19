# Regenerate lightweight Rd references without requiring roxygen2.
# Run from the repository root: Rscript TopoBPA/dev/generate-man.R
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
package_dir <- normalizePath(file.path(dirname(sub("^--file=", "", file_arg[1L])), ".."),
                             winslash = "/", mustWork = TRUE)
env <- new.env(parent = baseenv())
for (file in list.files(file.path(package_dir, "R"), "\\.R$", full.names = TRUE)) {
  sys.source(file, envir = env)
}
dir.create(file.path(package_dir, "man"), showWarnings = FALSE)
common <- c(
  pathway_graph = "An igraph, character gene set, graphite Pathway, graphNEL, or gene edge data frame. Fitting also accepts prepared topobpa_data.",
  counts = "Nonnegative integer raw counts, with genes in rows and cells in columns. Omit when fitting prepared data.",
  batch = "Optional technical batch labels, one per cell; named vectors are aligned to cell IDs.",
  size_factors = "Optional positive depth factors from the full expression matrix. Relative values are geometrically normalized.",
  gene_id_map = "Optional graph-to-expression ID mapping, as a named character vector or a data frame with graph_gene and expression_gene columns.",
  annotation_db = "Optional AnnotationDbi organism-package name. Human KEGG Pathway inputs can select org.Hs.eg.db automatically.",
  anchor_gene = "One retained gene with a positive loading, fixing the sign of the latent coordinate. NULL selects a variable gene automatically.",
  lambda = "PageRank mixing strength in [0,1]. A value of zero gives equal likelihood weights.",
  damping = "PageRank damping factor in [0,1).",
  min_cells_expressed = "Minimum number of cells with a positive count for a retained gene.",
  min_genes = "Minimum number of retained genes; at least two are required.",
  max_dense_elements = "Upper limit on elements in the selected dense Stan count matrix.",
  alpha_prior_mean = "Optional intercept prior centers, scalar or per retained gene. NULL uses broad data-centered priors.",
  alpha_prior_sd = "Positive standard deviation of gene intercept priors.",
  beta_scale_prior = "Positive scale of the half-normal shared loading-scale prior.",
  batch_prior_sd = "Positive standard deviation of gene-specific batch effects.",
  log_phi_prior_mean = "Mean of the log NB2 dispersion prior.",
  log_phi_prior_sd = "Positive standard deviation of the log NB2 dispersion prior.",
  version = "Model versions: auto (input type), both, weighted, or unweighted when fitting; optional versions to select when extracting or plotting.",
  output_dir = "Directory for summaries, posterior draws, and chain outputs.",
  output_file = "Dataset file ending in .rds or .RData (case insensitive). An explicit path overrides output_dir. Use NULL for the detailed output directory.",
  resume = "Reuse completed pathways in output_file. Set FALSE without specifying rerun to start a new file. Ignored for detailed output.",
  rerun = "Skip saved pathway IDs by default. Set TRUE to refit and replace the supplied IDs. An explicit rerun takes precedence over resume. Ignored for detailed output.",
  save_details = "Write pathway files and retain live fits after recovery. Low-level calls still require a directory for CmdStan chain files.",
  chains = "Number of MCMC chains per pathway. Defaults to four.",
  parallel_chains = "Maximum concurrent chains per pathway. Defaults to one, so the chains run sequentially.",
  cores = "Positive integer budget for concurrent sampling, default four. Each available worker takes one pathway at a time. Concurrent chains within a pathway share this budget.",
  iter_warmup = "Warmup iterations per chain.", iter_sampling = "Retained iterations per chain.",
  evidence_temperature = "Positive multiplier of the weighted log likelihood; unused by the ordinary target.",
  seed = "Nonnegative random seed for Stan and reproducible initial values.",
  adapt_delta = "NUTS target acceptance rate strictly between zero and one.",
  max_treedepth = "Positive maximum NUTS tree depth.", refresh = "Iteration progress interval; zero suppresses updates.",
  cmdstan_path = "Optional CmdStan directory. The previous CmdStanR path setting is restored after fitting.",
  stan_dir = "Optional custom Stan source directory. Installed package sources are used by default.",
  cache_dir = "Writable compiled-model cache; defaults to option TopoBPA.cache_dir or the user package cache.",
  save_fit = "Whether to save each backend fit object.",
  save_activity_draws = "Whether to save raw per-cell posterior activity draws.",
  object = "A topobpa_fit or topobpa_collection object; pathway_weights also accepts topobpa_data.",
  x = "An object of the indicated TopoBPA S3 class.",
  scale = "Positive activity Z or log activity u.", summary = "Posterior median or mean point estimate.",
  format = "A long data frame, or a numeric matrix: pathways by cells for a collection, model versions by cells for one fitted pathway.",
  groups = "Optional groups, one per cell. Named vectors are aligned to cell IDs.",
  "..." = "Additional arguments passed to printing or plotting methods, or unused where indicated.",
  pathway_id = "One KEGG pathway ID, such as hsa04630 or hsa:04630.",
  species = "KEGG organism code or the legacy names hsapiens, mmusculus, rnorvegicus, or dmelanogaster.",
  cache_file = "Optional RDS file containing the named KEGG list, incrementally saved and reused.",
  organism = "KEGG organism code, for example hsa, mmu, or dme.",
  pathway_ids = "Optional KEGG pathway IDs. With NULL, auto/graphite returns the available graphite collection and cached supplements; keggrest requests the full official KEGG catalog.",
  gene_id = "Primary gene symbol names or original KEGG gene IDs. Missing symbols retain their KEGG IDs.",
  request_interval = "Minimum interval between actual KEGG requests in seconds; at least 0.34.",
  retries = "Number of retries for transient KEGG request failures.",
  quiet = "Whether to suppress per-pathway progress messages.",
  source = "Pathway source: auto prefers graphite and supplements missing requested IDs through KEGG REST; graphite is strict; keggrest uses the official REST catalog.",
  graphite_cache_file = "Optional explicit graphite archive RDS. Standard existing user caches are also searched before a bulk graphite download.",
  pathways = "One igraph, one character gene vector, or a mixed list of these pathway objects. Igraph selects weighted fitting and a vector selects unweighted fitting.",
  prepared = "A topobpa_data object returned by prepare_pathway_data().",
  model_fit = "A topobpa_model_fit object containing raw fits, prepared inputs, settings and output location.",
  score_matrix = "Finite numeric matrix with pathways in rows and cells in columns. Supports positive Z or log-scale u point estimates.",
  harmony_embeddings = "Harmony coordinates, cells by dimensions, as a numeric matrix or data frame. Row names are aligned to score_matrix cell names when both are present; otherwise row order is used.",
  umi = "Positive numeric vector of total UMI counts per cell from the full raw count matrix. Named values are aligned to score_matrix cell names; otherwise column order is used.",
  k = "Positive integer number of neighbouring cells, strictly smaller than the number of cells. The query cell itself is excluded.",
  umap_embeddings = "UMAP coordinates, cells by dimensions, with the same alignment rules as harmony_embeddings. Supply only one embedding.",
  embedding_method = "Neighbourhood embedding: auto detects the supplied embedding; harmony or umap requires the corresponding input. The function does not compute embeddings."
)
references <- list(
  smooth_pathway_scores_knn = c("Smooth pathway scores with UMI-aware KNN weights", "Optional post-processing ported from ProbScorer. Combine each cell's pathway scores with inverse-distance-weighted neighbour scores in supplied Harmony or UMAP coordinates.", "A numeric matrix with the same dimensions, names and ordering as score_matrix. Input point estimates, posterior intervals and diagnostics are not modified."),
  download_kegg = c("Download KEGG as a named list of graphs and gene sets", "Prefer the bulk graphite KEGG collection and existing archives. Supplement missing requested pathways using official KEGG REST annotations and KGML. Cache entries and source provenance separately from model fitting.", "A named list keyed by pathway ID, containing igraph objects or character gene vectors, with organism, gene_id, catalog, catalog_source and kegg_metadata attributes. The auto graphite collection is not the complete official KEGG catalog. Metadata record the actual source, cache and source timestamp; failed requests are not classified as absent networks."),
  load_kegg_pathway = c("Load one KEGG pathway", "Retrieve one element using the same KEGG download and cache contract.", "An igraph gene network or character gene-name vector."),
  compute_gene_weights = c("Compute full-network gene PageRank", "Compute PageRank on the complete pathway before expression intersection.", "A data frame with graph_gene and page_rank columns."),
  prepare_pathway_data = c("Prepare a pathway and raw counts for Stan", "Validate counts, map gene IDs, filter overlap, and prepare shared inputs for both models.", "A topobpa_data list containing Stan data, counts, weights, mappings, gene and cell IDs, and depth factors."),
  TopoBPA = c("Infer pathway activities with automatic model selection", "Run data preparation, model fitting and posterior activity recovery for one pathway or a mixed KEGG list. Igraph inputs use the weighted model and gene vectors use the ordinary model.", "A topobpa_collection with activity, activity_summary, pathways, gene weights, diagnostics, settings, output_dir, output_file and diagnostics_file. By default the collection contains summaries without raw fits."),
  fit_pathway_model = c("Fit prepared pathway data", "Sample Stan models using CmdStanR. This stage does not recover posterior activity summaries.", "A topobpa_model_fit list with raw fits, prepared data, settings and output_dir."),
  recover_activity = c("Recover posterior single-cell activity", "Summarize already fitted posterior draws without compilation or sampling. Z is summarized after exponentiating each u draw.", "A topobpa_fit containing cell activity summaries, gene parameters, weights, diagnostics and settings. When save_details was FALSE, parameter_summary is returned in memory and the raw fit is released."),
  fit_pathway_activity = c("Fit Bayesian single-cell pathway activity models", "Fit an ordinary NB2 latent-factor model, a PageRank-weighted generalized posterior, or both.", "A topobpa_fit containing activity, gene_parameters, gene_weights, diagnostics and settings. Detailed mode retains live fits and writes result.rds. Otherwise the result includes parameter_summary."),
  activity_scores = c("Extract posterior pathway activity", "Extract positive or log-scale activity, intervals, and cell diagnostics without recomputing posterior means.", "A long data frame, or a numeric version-by-cell matrix of point estimates."),
  pathway_weights = c("Extract gene weights", "Inspect the exact gene weights retained during preparation and fitting.", "A gene-level data frame of PageRank and likelihood weights."),
  fit_diagnostics = c("Extract sampling diagnostics", "Inspect per-version divergences, tree depth, E-BFMI, R-hat, and effective sample sizes.", "A per-version diagnostic data frame."),
  print.topobpa_data = c("Print prepared pathway data", "Display retained dimensions, anchor, and weighting settings.", "The object, invisibly."),
  print.topobpa_collection = c("Print inferred pathway activities", "Display pathway and cell counts and per-pathway sampling diagnostics.", "The collection, invisibly."),
  print.topobpa_fit = c("Print an activity fit", "Display fitted dimensions, versions, and sampling diagnostics.", "The object, invisibly."),
  summary.topobpa_fit = c("Summarize an activity fit", "Return descriptive summaries of cell-level posterior activity medians; this is not a group hypothesis test.", "A summary_topobpa_fit list with settings, diagnostics, and activity_summary."),
  print.summary_topobpa_fit = c("Print an activity fit summary", "Display descriptive activity summaries and sampling diagnostics.", "The summary, invisibly."),
  plot.topobpa_fit = c("Plot cell pathway activity", "Plot per-cell point estimates and intervals, or grouped distributions. Grouped boxes summarize cell point estimates, not posterior group intervals.", "The fitted object, invisibly. Called for the graphical side effect.")
)
for (name in names(references)) {
  fun <- get(name, envir = env)
  info <- references[[name]]
  usage <- paste(deparse(args(fun), width.cutoff = 82), collapse = "\n")
  usage_name <- name
  if (grepl("^(print|summary|plot)\\.", name)) {
    generic <- sub("\\..*$", "", name)
    class <- sub("^[^.]+\\.", "", name)
    usage_name <- paste0("\\method{", generic, "}{", class, "}")
  }
  usage <- paste0(usage_name, sub("^function[[:space:]]*", "", usage))
  usage <- sub("NULL[[:space:]]*$", "", usage)
  arg_names <- names(formals(fun))
  stopifnot(all(arg_names %in% names(common)))
  arguments <- vapply(arg_names, function(arg) {
    description <- common[[arg]]
    if (arg == 'counts' && name == 'TopoBPA') {
      description <- 'Required nonnegative integer raw expression matrix, genes in rows and cells in columns.'
    }
    if (name == 'TopoBPA' && arg == 'output_dir') description <- 'Default directory for results.RData.'
    if (name == 'TopoBPA' && arg == 'cores') description <- 'Total concurrent sampling budget. Defaults to four.'
    if (name == 'TopoBPA' && arg == 'parallel_chains') description <- 'Concurrent chains when fitting one pathway at a time.'
    if (arg == 'refresh' && name %in% c('download_kegg', 'load_kegg_pathway')) {
      description <- 'Whether to ignore an existing cache and retrieve a fresh KEGG snapshot.'
    }
    if (arg == 'refresh' && name == 'TopoBPA') {
      description <- "Iteration interval for each chain's console updates. Set to zero to suppress iteration updates."
    }
    if (arg == '...' && name == 'TopoBPA') {
      description <- 'Additional named arguments to \\code{\\link{fit_pathway_activity}}.'
    }
    if (arg == 'anchor_gene' && name == 'TopoBPA') {
      description <- 'A common sign anchor, named per-pathway anchor genes, or NULL for automatic per-pathway anchors.'
    }
    paste0("  \\item{", arg, "}{", description, "}")
  }, character(1L))
  details <- if (name %in% c("fit_pathway_activity", "prepare_pathway_data")) {
    c("\\details{The log activity u has a standard normal reference prior and Z = exp(u).",
      "Gene loadings are signed, with one positive anchor. NB2 has variance mu + mu squared / phi.",
      "PageRank is computed on the full graph, then ID mapping and expression filtering are applied.",
      "For G retained genes, w = (1 - lambda) + lambda * G * r, with r summing to one.",
      "The weighted target counts the prior once and multiplies each gene log likelihood by its weight and temperature.",
      "Weighted intervals describe a generalized posterior and require separate calibration.",
      "This is relative transcriptional activity, not a direct functional or causal measurement.}")
  } else if (name == "TopoBPA") {
    c("\\details{The coordinator computes depth on all genes and compiles each required model before launching parallel workers.",
      "Multiple workers take individual chains in pathway order. Console progress identifies each pathway and chain.",
      "After each completed pathway, the coordinator writes the diagnostics table in input order, one row per completed pathway. For example, \\code{sample.rds} and \\code{sample.RData} each produce \\code{sample_diagnostics.csv}. Resuming rebuilds the report from saved results, including pathways that failed diagnostic criteria. Detailed output uses \\code{diagnostics.csv}.",
      "After all chains for a pathway finish and its summaries are recovered, the coordinator updates one dataset file containing the named list \\code{results}. Each pathway has \\code{scores} (posterior medians of Z named by cell) and \\code{summary} (parameter summaries with intervals and diagnostics).",
      "Supply a named subset of pathways to choose which IDs to process. New IDs are fitted in either mode. By default, saved IDs are reused even when sampler settings change. With \\code{rerun = TRUE}, each successful fit replaces the corresponding entry. Other pathways remain in the dataset and CSV. The returned collection contains only the requested IDs.",
      "Choose the subset outside TopoBPA. For example, filter a diagnostics table and use \\code{pathways[ids]} to preserve pathway names. No diagnostics filter or automatic seed change is applied.",
      "New entries store input checksums, settings, gene weights and diagnostics in an attribute. Older compact files lack these checksums and some metadata. Verify their inputs before reuse. Unavailable sampler diagnostics are reported as missing.",
      "Read an .rds file with \\code{results <- readRDS(path)}. For .RData, \\code{load(path)} restores the object \\code{results}.",
      "Sampling files are temporary. For legacy CSV, RDS and chain files, set \\code{output_file = NULL}. This is also required to explicitly enable save_fit or save_activity_draws.}")
  } else if (name == "smooth_pathway_scores_knn") {
    c("\\details{The retained fraction of the cell's own score is its UMI count divided by the sum of its UMI count and the arithmetic mean UMI count of its k neighbours.",
      "The remaining fraction is a weighted average of neighbour scores, with weights proportional to inverse Euclidean distance.",
      "Distances at most sqrt(.Machine$double.eps) are treated as coincident: these neighbours share all neighbour weight equally.",
      "Smoothing operates on the supplied scale; smoothing Z is generally different from exponentiating smoothed u.",
      "This is post-processing of point estimates, not posterior inference or a remedy for poor MCMC convergence.}")
  } else character()
  examples <- if (name == "compute_gene_weights") {
    c("\\examples{", "edges <- data.frame(from = c(\"A\", \"B\", \"X\"), to = c(\"B\", \"C\", \"B\"))",
      "compute_gene_weights(edges)", "}")
  } else if (name == "smooth_pathway_scores_knn") {
    c("\\examples{", "scores <- matrix(c(1, 3, 5), nrow = 1,",
      "                 dimnames = list(\"pathway\", c(\"A\", \"B\", \"C\")))",
      "embedding <- matrix(c(0, 1, 3), ncol = 1,",
      "                    dimnames = list(c(\"A\", \"B\", \"C\"), \"UMAP_1\"))",
      "smooth_pathway_scores_knn(scores, umap_embeddings = embedding,",
      "                          umi = c(A = 10, B = 20, C = 30), k = 1)", "}")
  } else character()
  rd <- c(paste0("\\name{", name, "}"), paste0("\\alias{", name, "}"),
          paste0("\\title{", info[1L], "}"), paste0("\\description{", info[2L], "}"),
          "\\usage{", usage, "}", "\\arguments{", arguments, "}",
          paste0("\\value{", info[3L], "}"), details, examples,
          "\\seealso{\\code{\\link{fit_pathway_activity}}, \\code{\\link{activity_scores}}}")
  writeLines(rd, file.path(package_dir, "man", paste0(name, ".Rd")), useBytes = TRUE)
}
writeLines(c("\\name{TopoBPA-package}", "\\alias{TopoBPA-package}",
  "\\docType{package}", "\\title{Topology-informed Bayesian pathway activity}",
  "\\description{Infer relative single-cell pathway transcriptional activity from raw counts with ordinary and topology-weighted Bayesian models.}",
  "\\seealso{\\code{\\link{fit_pathway_activity}}, \\code{\\link{prepare_pathway_data}}}"),
  file.path(package_dir, "man", "TopoBPA-package.Rd"))
cat("Generated", length(references) + 1L, "Rd reference files.\n")
