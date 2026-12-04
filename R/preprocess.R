.pa_counts <- function(counts) {
  if (!is.matrix(counts) && !inherits(counts, 'Matrix')) stop('counts must be a matrix or Matrix object, with genes in rows.')
  if (ncol(counts) < 2L || !nrow(counts)) stop('At least two cells and one expression gene are required.')
  genes <- rownames(counts)
  if (is.null(genes) || anyNA(genes) || any(!nzchar(trimws(genes)))) stop('counts must have nonempty gene row names.')
  cells <- colnames(counts)
  if (is.null(cells)) cells <- paste0('Cell_', seq_len(ncol(counts)))
  if (anyNA(cells) || any(!nzchar(cells)) || anyDuplicated(cells)) stop('Cell column names must be unique and nonempty.')
  vals <- if (inherits(counts, 'sparseMatrix')) {
    if ('x' %in% methods::slotNames(counts)) methods::slot(counts, 'x') else 1
  } else as.numeric(counts)
  if (is.logical(vals)) vals <- as.numeric(vals)
  if (!is.numeric(vals) || anyNA(vals) || any(!is.finite(vals)) || any(vals < 0) ||
      any(abs(vals - round(vals)) > 1e-8) || any(vals > .Machine$integer.max)) {
    stop('NB models require finite, nonnegative integer raw counts, not log-normalized expression.')
  }
  rownames(counts) <- trimws(genes); colnames(counts) <- cells
  if (anyDuplicated(rownames(counts))) {
    gene_levels <- unique(rownames(counts))
    message('Summing duplicate expression rows by gene ID.')
    if (inherits(counts, 'Matrix')) {
      .pa_need('Matrix')
      merge_rows <- Matrix::sparseMatrix(i = match(rownames(counts), gene_levels), j = seq_len(nrow(counts)),
                                       x = 1, dims = c(length(gene_levels), nrow(counts)))
      counts <- merge_rows %*% counts
      dimnames(counts) <- list(gene_levels, cells)
    } else counts <- rowsum(counts, group = rownames(counts), reorder = FALSE)
  }
  counts
}

.pa_map_weights <- function(pr, graph_input, expression_genes, gene_id_map, annotation_db) {
  ids <- names(pr); clean <- .pa_clean_id(ids)
  if (is.null(gene_id_map) && inherits(graph_input, 'igraph')) {
    embedded <- igraph::graph_attr(graph_input, 'gene_mapping')
    if (is.data.frame(embedded) &&
        all(c('graph_gene', 'expression_gene') %in% names(embedded))) {
      # Graphite identifiers can have several gene-symbol aliases. Preserve the
      # full graph for PageRank, then split its mass using the stored mapping.
      gene_id_map <- embedded[, c('graph_gene', 'expression_gene'), drop = FALSE]
    }
  }
  if (is.null(gene_id_map)) {
    expr <- ifelse(ids %in% expression_genes, ids, clean)
    mapping <- data.frame(graph_gene = ids, expression_gene = expr, stringsAsFactors = FALSE)
    if (is.null(annotation_db) && methods::is(graph_input, 'Pathway')) {
      pid <- as.character(methods::slot(graph_input, 'id'))
      if (startsWith(pid, 'hsa:')) annotation_db <- 'org.Hs.eg.db'
    }
    needs_mapping <- !expr %in% expression_genes & grepl('^[0-9]+$', clean)
    if (any(needs_mapping) && !is.null(annotation_db)) {
      .pa_need(c('AnnotationDbi', annotation_db))
      db <- getExportedValue(annotation_db, annotation_db)
      keys <- intersect(clean[needs_mapping], AnnotationDbi::keys(db, keytype = 'ENTREZID'))
      if (length(keys)) {
        ann <- suppressMessages(AnnotationDbi::select(db, keys = keys, columns = 'SYMBOL', keytype = 'ENTREZID'))
        ann <- ann[!is.na(ann$SYMBOL) & nzchar(ann$SYMBOL), , drop = FALSE]
        mapped <- data.frame(graph_gene = ids[match(ann$ENTREZID, clean)], expression_gene = ann$SYMBOL, stringsAsFactors = FALSE)
        mapping <- rbind(mapping[!mapping$graph_gene %in% mapped$graph_gene, , drop = FALSE], mapped)
      }
    }
  } else {
    if (is.character(gene_id_map) && !is.null(names(gene_id_map))) {
      mapping <- data.frame(graph_gene = names(gene_id_map), expression_gene = unname(gene_id_map), stringsAsFactors = FALSE)
    } else {
      mapping <- as.data.frame(gene_id_map, stringsAsFactors = FALSE)
      if (all(c('from','to') %in% names(mapping))) names(mapping)[match(c('from','to'), names(mapping))] <- c('graph_gene','expression_gene')
      if (!all(c('graph_gene','expression_gene') %in% names(mapping))) stop('gene_id_map needs graph_gene/expression_gene (or from/to) columns.')
      mapping <- mapping[,c('graph_gene','expression_gene'), drop = FALSE]
    }
    mapping$graph_gene <- as.character(mapping$graph_gene)
    map_index <- match(mapping$graph_gene, ids)
    missing <- is.na(map_index)
    map_index[missing] <- match(.pa_clean_id(mapping$graph_gene[missing]), clean)
    mapping$graph_gene <- ids[map_index]
  }
  mapping$expression_gene <- trimws(as.character(mapping$expression_gene))
  mapping <- unique(mapping[!is.na(mapping$graph_gene) & !is.na(mapping$expression_gene) & nzchar(mapping$expression_gene), , drop = FALSE])
  if (!nrow(mapping)) stop('No graph genes could be mapped to expression identifiers.')
  # Mapping is done on the full graph before expression intersection. One-to-many
  # mappings split a vertex's mass; many-to-one mappings sum it exactly once.
  n_alias <- table(mapping$graph_gene)
  mapping$page_rank <- as.numeric(pr[mapping$graph_gene]) / as.numeric(n_alias[mapping$graph_gene])
  result <- stats::aggregate(page_rank ~ expression_gene, data = mapping, FUN = sum)
  names(result)[1L] <- 'gene'
  list(weights = result, mapping = mapping, annotation_db = annotation_db)
}

#' Prepare a pathway network and raw expression counts
#'
#' Computes full-graph PageRank for network inputs, or assigns equal weights to
#' gene vectors without calculating PageRank. Maps identifiers, intersects and
#' filters expression genes, and records the input type for automatic model
#' selection. Size factors use all input genes before pathway filtering.
#'
#' @param pathway_graph A network accepted by [compute_gene_weights()].
#' @param counts Nonnegative integer raw counts, genes in rows and cells in
#'   columns, as a matrix or Matrix sparse matrix. Gene row names are required.
#' @param batch Optional batch labels, one per cell; named vectors are aligned
#'   to count-matrix columns. Biological conditions should not be removed as batch.
#' @param size_factors Optional positive library sizes or size factors, one per
#'   cell. They are normalized by their geometric mean.
#' @param gene_id_map Optional named character vector or data frame with
#'   `graph_gene` and `expression_gene` columns (`from`/`to` also accepted).
#' @param annotation_db Optional annotation package, for example `org.Hs.eg.db`.
#'   Human graphite KEGG pathways select this database automatically when needed.
#' @param anchor_gene One retained expression gene with positive loading. If
#'   omitted, the most variable retained gene sets the factor's coordinate sign.
#' @param lambda PageRank evidence mixing coefficient in `[0, 1]`. Retained-gene
#'   weights are `(1-lambda) + lambda * G * normalized_pagerank`.
#' @param damping Full-network PageRank damping factor in `[0, 1)`.
#' @param min_cells_expressed Minimum number of cells with nonzero counts per gene.
#' @param min_genes Minimum number of retained genes, at least two.
#' @param max_dense_elements Maximum retained gene-by-cell element count before
#'   converting the selected matrix to dense Stan input.
#' @param alpha_prior_mean Optional scalar or retained-gene intercept prior
#'   centers. Defaults to broad, data-centered empirical-Bayes intercept priors.
#' @param alpha_prior_sd Intercept prior standard deviation.
#' @param beta_scale_prior Half-normal prior scale for the shared loading scale.
#' @param batch_prior_sd Normal prior standard deviation for batch coefficients.
#' @param log_phi_prior_mean Mean of the normal prior for log NB2 dispersion.
#' @param log_phi_prior_sd Standard deviation of the log-dispersion prior.
#' @return A `topobpa_data` list containing `stan_data`, retained counts, gene
#'   weights, full-graph weights, ID mapping, size factors, cell/gene identifiers,
#'   input_type and model_version.
#' @export
#' @examples
#' edges <- data.frame(from = c("A", "B", "X"), to = c("B", "C", "B"))
#' counts <- rbind(A = c(1, 2, 4), B = c(2, 1, 3), C = c(1, 1, 2),
#'                 outside = c(20, 30, 40))
#' colnames(counts) <- c("c1", "c2", "c3")
#' prepared <- prepare_pathway_data(edges, counts, anchor_gene = "A",
#'                                  min_cells_expressed = 2)
prepare_pathway_data <- function(pathway_graph, counts, batch = NULL, size_factors = NULL,
                                 gene_id_map = NULL, annotation_db = NULL, anchor_gene = NULL,
                                 lambda = 0.5, damping = 0.85, min_cells_expressed = 5L,
                                 min_genes = 2L, max_dense_elements = 5e7,
                                 alpha_prior_mean = NULL, alpha_prior_sd = 2.5,
                                 beta_scale_prior = 1, batch_prior_sd = 0.5,
                                 log_phi_prior_mean = log(5), log_phi_prior_sd = 1.5) {
  .pa_need(c('igraph','Matrix'))
  if (length(lambda) != 1L || !is.finite(lambda) || lambda < 0 || lambda > 1) stop('lambda must be in [0,1].')
  if (length(damping) != 1L || !is.finite(damping) || damping < 0 || damping >= 1) stop('damping must be in [0,1).')
  if (length(min_cells_expressed) != 1L || !is.finite(min_cells_expressed) || min_cells_expressed < 1 || min_cells_expressed != as.integer(min_cells_expressed)) stop('min_cells_expressed must be a positive integer.')
  if (length(min_genes) != 1L || !is.finite(min_genes) || min_genes < 2 || min_genes != as.integer(min_genes)) stop('min_genes must be an integer of at least two.')
  if (length(max_dense_elements) != 1L || !is.finite(max_dense_elements) || max_dense_elements < 1) stop('max_dense_elements must be positive and finite.')
  input_type <- if (is.character(pathway_graph)) 'gene_set' else
    if (inherits(pathway_graph, 'igraph')) 'igraph' else 'graph'
  graph <- .pa_graph(pathway_graph)
  if (input_type == 'gene_set') {
    # A gene list supplies membership only. Its model is ordinary NB, so no
    # network centrality is calculated and its likelihood weights are equal.
    lambda <- 0
    graph_weights <- data.frame(graph_gene = igraph::V(graph)$name,
      page_rank = rep(1 / igraph::vcount(graph), igraph::vcount(graph)),
      stringsAsFactors = FALSE)
    message('Preparing a gene set with equal gene weights (unweighted model).')
  } else {
    graph_weights <- compute_gene_weights(graph, damping = damping)
    message(sprintf('Computed PageRank on the complete pathway: %d vertices, %d edges.',
                    igraph::vcount(graph), igraph::ecount(graph)))
  }
  pr <- stats::setNames(graph_weights$page_rank, graph_weights$graph_gene)
  counts <- .pa_counts(counts)
  cells <- colnames(counts)
  align_cell_vector <- function(x, label) {
    if (length(x) != length(cells)) stop(label, ' must have one value per cell.')
    if (!is.null(names(x))) {
      if (anyDuplicated(names(x)) || !all(cells %in% names(x))) stop(label, ' names must match the count matrix cell names.')
      x <- x[cells]
    }
    x
  }
  if (is.null(size_factors)) size_factors <- .pa_col_sums(counts) # all genes, before pathway filtering
  else size_factors <- align_cell_vector(size_factors, 'size_factors')
  if (!is.numeric(size_factors) || anyNA(size_factors) || any(!is.finite(size_factors)) || any(size_factors <= 0)) stop('All library sizes/size factors must be finite and positive.')
  sf_scale <- exp(mean(log(size_factors)))
  sf <- as.numeric(size_factors) / sf_scale
  if (is.null(batch)) batch <- factor(rep('reference', length(cells)))
  else {
    batch <- align_cell_vector(batch, 'batch')
    if (anyNA(batch)) stop('batch cannot contain missing values.')
    batch <- droplevels(factor(batch))
  }
  mapped <- .pa_map_weights(pr, pathway_graph, rownames(counts), gene_id_map, annotation_db)
  weights <- stats::setNames(mapped$weights$page_rank, mapped$weights$gene)
  genes <- intersect(rownames(counts), names(weights))
  if (!length(genes)) stop('No common gene IDs. Supply gene_id_map or annotation_db; graph IDs and expression row names must refer to the same genes.')
  nz <- .pa_row_sums(counts[genes, , drop = FALSE] > 0)
  used <- genes[nz >= min_cells_expressed]
  if (length(used) < max(2L, min_genes)) stop('Only ', length(used), ' genes remain after overlap/expression filtering; at least ', max(2L,min_genes), ' are required.')
  if (length(used) * length(cells) > max_dense_elements) stop('The selected gene-by-cell matrix exceeds max_dense_elements; subset cells or increase the explicit limit.')
  y <- as.matrix(counts[used, , drop = FALSE])
  if (any(y > .Machine$integer.max)) stop('Aggregated counts exceed the Stan integer range.')
  storage.mode(y) <- 'integer'
  norm_counts <- sweep(y, 2L, sf, '/')
  if (is.null(anchor_gene)) {
    variance <- apply(log1p(norm_counts), 1L, stats::var)
    anchor_gene <- used[which.max(variance)]
    message('Automatic sign anchor: ', anchor_gene, '. This sets a coordinate direction, not a validated functional activity direction.')
  }
  if (length(anchor_gene) != 1L || !anchor_gene %in% used) stop('anchor_gene must identify one retained expression gene.')
  if (is.null(alpha_prior_mean)) {
    alpha_prior_mean <- log(rowMeans(norm_counts) + 0.1)
    alpha_center_source <- 'data-centered broad intercept priors'
  } else {
    if (!is.null(names(alpha_prior_mean))) alpha_prior_mean <- alpha_prior_mean[used]
    if (length(alpha_prior_mean) == 1L) alpha_prior_mean <- rep(alpha_prior_mean, length(used))
    alpha_center_source <- 'user-supplied intercept prior centers'
  }
  if (length(alpha_prior_mean) != length(used) || anyNA(alpha_prior_mean) || any(!is.finite(alpha_prior_mean))) stop('alpha_prior_mean must be finite and match retained genes.')
  prior_scales <- c(alpha_prior_sd, beta_scale_prior, batch_prior_sd, log_phi_prior_sd)
  if (length(prior_scales) != 4L || anyNA(prior_scales) || any(!is.finite(prior_scales)) || any(prior_scales <= 0) ||
      length(log_phi_prior_mean) != 1L || !is.finite(log_phi_prior_mean)) stop('Prior scales must be finite and positive; the log-phi prior mean must be finite.')
  r <- as.numeric(weights[used]); r <- r / sum(r)
  gene_weights <- data.frame(gene = used, page_rank = as.numeric(weights[used]), normalized_pagerank = r,
                             weight_weighted = (1 - lambda) + lambda * length(used) * r,
                             weight_unweighted = 1, nonzero_cells = as.integer(nz[match(used,genes)]),
                             is_anchor = used == anchor_gene, stringsAsFactors = FALSE)
  graph_weights <- data.frame(graph_gene = names(pr), page_rank = as.numeric(pr), stringsAsFactors = FALSE)
  data <- list(C = ncol(y), G = nrow(y), B = nlevels(batch), y = unname(y), batch_id = as.integer(batch),
               log_size_factor = log(sf), alpha_prior_mean = as.numeric(alpha_prior_mean),
               alpha_prior_sd = alpha_prior_sd, beta_scale_prior = beta_scale_prior, batch_prior_sd = batch_prior_sd,
               log_phi_prior_mean = log_phi_prior_mean, log_phi_prior_sd = log_phi_prior_sd,
               anchor_gene = match(anchor_gene,used))
  message(sprintf('Matched %d genes; retained %d genes across %d cells (%d batch levels).', length(genes), length(used), ncol(y), nlevels(batch)))
  structure(list(stan_data = data, counts = y, gene_weights = gene_weights, graph_weights = graph_weights,
       gene_mapping = mapped$mapping, graph = graph, cells = cells, genes = used,
       batch = batch, size_factors = sf, original_size_factors = as.numeric(size_factors),
       size_factor_scale = sf_scale, anchor_gene = anchor_gene, lambda = lambda,
       damping = damping, alpha_center_source = alpha_center_source,
       input_type = input_type,
       model_version = if (input_type == 'gene_set') 'unweighted' else 'weighted',
       overlap_genes = genes, filtered_genes = setdiff(genes,used), annotation_db = mapped$annotation_db),
       class = c('topobpa_data', 'list'))
}

