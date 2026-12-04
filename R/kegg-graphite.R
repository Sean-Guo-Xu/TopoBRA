# Bulk graphite KEGG archives and offline graph/identifier conversion.
# This module never calls convertIdentifiers(), which may fetch metabolites.

.pa_graphite_species <- function(organism) {
  species <- c(hsa = 'hsapiens', mmu = 'mmusculus', rno = 'rnorvegicus',
    dme = 'dmelanogaster', dre = 'drerio', ath = 'athaliana', cel = 'celegans',
    sce = 'scerevisiae', eco = 'ecoli', bta = 'btaurus', cfa = 'cfamiliaris',
    gga = 'ggallus', ssc = 'sscrofa', xla = 'xlaevis')
  if (!is.character(organism) || length(organism) != 1L || is.na(organism) ||
      !organism %in% names(species)) {
    stop('No graphite species mapping is available for organism ',
         paste(organism, collapse = ', '), '.', call. = FALSE)
  }
  unname(species[[organism]])
}

.pa_graphite_collection <- function(organism, graphite_cache_file = NULL, refresh = FALSE) {
  .pa_need('graphite')
  species <- .pa_graphite_species(organism)
  if (!is.logical(refresh) || length(refresh) != 1L || is.na(refresh)) {
    stop('refresh must be TRUE or FALSE.', call. = FALSE)
  }
  configured <- graphite_cache_file
  if (is.null(configured)) {
    configured <- getOption('TopoBPA.graphite_cache_file',
                            Sys.getenv('TOPOBPA_GRAPHITE_CACHE', unset = ''))
    if (identical(configured, '')) configured <- NULL
  }
  if (!is.null(configured) && (!is.character(configured) || length(configured) != 1L ||
                               is.na(configured) || !nzchar(configured))) {
    stop('graphite_cache_file must identify one existing graphite RDS archive.', call. = FALSE)
  }
  if (!is.null(configured) && !file.exists(configured)) {
    stop('The graphite archive does not exist: ', configured, call. = FALSE)
  }
  if (refresh && !is.null(configured)) {
    stop('An explicit graphite archive is a pinned snapshot; omit graphite_cache_file (and its option/environment setting) to refresh from graphite.',
         call. = FALSE)
  }
  version <- as.character(utils::packageVersion('graphite'))
  cache_file <- if (refresh) NULL else configured
  if (is.null(cache_file) && !refresh) {
    profile <- Sys.getenv('USERPROFILE')
    roots <- unique(c(Sys.getenv('LOCALAPPDATA'),
      if (nzchar(profile)) file.path(profile, 'AppData', 'Local'),
      Sys.getenv('XDG_CACHE_HOME'), file.path(path.expand('~'), '.cache')))
    roots <- roots[nzchar(roots)]
    candidates <- unique(c(
      file.path(roots, 'graphiteweb.bio.unipd.it', 'graphite-bioc2', version,
                paste0(species, '-kegg.rds')),
      file.path(roots, 'graphite-bioc2', version, paste0(species, '-kegg.rds'))))
    candidates <- candidates[file.exists(candidates)]
    if (length(candidates)) cache_file <- candidates[1L]
  }
  from_cache <- !is.null(cache_file)
  values <- if (from_cache) readRDS(cache_file) else graphite::pathways(species, 'kegg')
  pathways <- lapply(seq_along(values), function(i) values[[i]])
  if (!length(pathways) ||
      !all(vapply(pathways, methods::is, logical(1L), class2 = 'Pathway'))) {
    stop('The graphite collection must contain Pathway objects.', call. = FALSE)
  }
  if (!all(vapply(pathways, function(pw) identical(graphite::pathwaySpecies(pw), species), logical(1L)))) {
    stop('The graphite archive does not match the requested organism.', call. = FALSE)
  }
  ids <- vapply(pathways, function(pw) {
    id <- sub('^path:', '', as.character(graphite::pathwayId(pw)))
    sub('^([a-z][a-z0-9]*):([0-9]{5})$', '\\1\\2', id)
  }, character(1L))
  if (anyNA(ids) || anyDuplicated(ids) ||
      any(!grepl(paste0('^', organism, '[0-9]{5}$'), ids))) {
    stop('The graphite archive contains duplicate or mismatched KEGG pathway IDs.', call. = FALSE)
  }
  names(pathways) <- ids
  catalog <- stats::setNames(vapply(pathways, function(pw) as.character(graphite::pathwayTitle(pw)), character(1L)), ids)
  timestamps <- stats::setNames(vapply(pathways, function(pw) as.character(graphite::pathwayTimestamp(pw)), character(1L)), ids)
  list(pathways = pathways, catalog = catalog,
    source_cache = if (from_cache) normalizePath(cache_file, winslash = '/', mustWork = TRUE) else NULL,
    archive_md5 = if (from_cache) unname(tools::md5sum(cache_file)) else NA_character_,
    timestamps = timestamps, graphite_species = species, graphite_version = version,
    retrieval = if (from_cache) 'existing_graphite_archive' else 'graphite_bulk_api')
}

.pa_graphite_gene_mapping <- function(ids, organism, gene_id) {
  accession <- sub('^[^:]+:', '', ids)
  namespace <- ifelse(grepl(':', ids, fixed = TRUE), sub(':.*$', '', ids), '')
  # Graphite generally stores Entrez IDs, while some KEGG organisms use locus
  # tags. Prefix only known NCBI-based KEGG accessions; retain other namespaces.
  ncbi_org <- organism %in% c('hsa', 'mmu', 'rno', 'dre', 'bta', 'cfa', 'gga', 'ssc')
  compatible <- startsWith(ids, paste0(organism, ':')) |
    (ncbi_org & namespace %in% c('ENTREZID', '') & grepl('^[0-9]+$', accession))
  canonical <- ifelse(startsWith(ids, paste0(organism, ':')), ids,
                       ifelse(compatible, paste0(organism, ':', accession), ids))
  symbols <- stats::setNames(lapply(seq_along(ids), function(i) {
    if (namespace[i] == 'SYMBOL') accession[i] else character()
  }), ids)
  db_names <- c(hsa = 'org.Hs.eg.db', mmu = 'org.Mm.eg.db', rno = 'org.Rn.eg.db',
    dme = 'org.Dm.eg.db', dre = 'org.Dr.eg.db', ath = 'org.At.tair.db',
    cel = 'org.Ce.eg.db', sce = 'org.Sc.sgd.db', eco = 'org.EcK12.eg.db',
    bta = 'org.Bt.eg.db', cfa = 'org.Cf.eg.db', gga = 'org.Gg.eg.db',
    ssc = 'org.Ss.eg.db', xla = 'org.Xl.eg.db')
  db_name <- unname(db_names[organism])
  if (gene_id == 'symbol' && length(db_name) && !is.na(db_name) &&
      requireNamespace('AnnotationDbi', quietly = TRUE) &&
      requireNamespace(db_name, quietly = TRUE)) {
    db <- getExportedValue(db_name, db_name)
    keytypes <- AnnotationDbi::keytypes(db)
    for (type in unique(namespace)) {
      indices <- which(namespace == type)
      keytype <- if (type == organism && ncbi_org) 'ENTREZID' else type
      if (!nzchar(keytype) && ncbi_org) keytype <- 'ENTREZID'
      if (!keytype %in% keytypes || keytype == 'SYMBOL') next
      annotation <- tryCatch(suppressMessages(AnnotationDbi::select(db,
        keys = unique(accession[indices]), columns = 'SYMBOL', keytype = keytype)),
        error = function(e) NULL)
      if (is.null(annotation) || !nrow(annotation)) next
      for (i in indices) {
        values <- annotation$SYMBOL[annotation[[keytype]] == accession[i]]
        symbols[[i]] <- unique(as.character(values[!is.na(values) & nzchar(values)]))
      }
    }
  }
  labels <- canonical
  if (gene_id == 'symbol') {
    for (i in seq_along(labels)) if (length(symbols[[i]])) labels[i] <- symbols[[i]][1L]
    # Do not merge graph vertices: PageRank must see the original topology.
    duplicate_labels <- duplicated(labels) | duplicated(labels, fromLast = TRUE)
    labels[duplicate_labels] <- canonical[duplicate_labels]
  }
  if (anyDuplicated(labels)) labels <- make.unique(labels, sep = '__')
  mapping <- do.call(rbind, lapply(seq_along(ids), function(i) {
    aliases <- if (gene_id == 'symbol' && length(symbols[[i]])) symbols[[i]] else labels[i]
    data.frame(graph_gene = labels[i], expression_gene = aliases,
      original_graph_gene = ids[i], kegg_id = canonical[i],
      symbol = if (length(symbols[[i]])) symbols[[i]][1L] else NA_character_,
      gene_id = accession[i], stringsAsFactors = FALSE)
  }))
  if (is.null(mapping)) mapping <- data.frame(graph_gene = character(), expression_gene = character(),
    original_graph_gene = character(), kegg_id = character(), symbol = character(),
    gene_id = character(), stringsAsFactors = FALSE)
  # With KEGG-ID output, the ordinary preparation ID cleaner remains responsible
  # for matching raw accessions; explicit symbol aliases are not injected.
  if (gene_id == 'kegg') mapping <- mapping[, setdiff(names(mapping), c('graph_gene', 'expression_gene')), drop = FALSE]
  list(labels = labels, mapping = mapping)
}

.pa_graphite_pathway <- function(pw, organism, gene_id = c('symbol', 'kegg'), collection = NULL) {
  .pa_need(c('graphite', 'igraph'))
  gene_id <- match.arg(gene_id)
  if (!methods::is(pw, 'Pathway')) stop('pw must be a graphite Pathway.', call. = FALSE)
  expected_species <- .pa_graphite_species(organism)
  if (!identical(graphite::pathwaySpecies(pw), expected_species)) {
    stop('The graphite pathway does not match the requested organism.', call. = FALSE)
  }
  graph <- igraph::graph_from_graphnel(graphite::pathwayGraph(pw, which = 'proteins'))
  ids <- igraph::vertex_attr(graph, 'name')
  protein_ids <- graphite::nodes(pw, which = 'proteins')
  missing <- setdiff(protein_ids, ids)
  if (length(missing)) graph <- igraph::add_vertices(graph, length(missing), name = missing)
  ids <- igraph::vertex_attr(graph, 'name')
  mapping <- .pa_graphite_gene_mapping(ids, organism, gene_id)
  if (length(ids)) graph <- igraph::set_vertex_attr(graph, 'name', value = mapping$labels)
  attributes <- list(
    pathway_id = sub('^([a-z][a-z0-9]*):([0-9]{5})$', '\\1\\2',
      sub('^path:', '', as.character(graphite::pathwayId(pw)))),
    pathway_name = as.character(graphite::pathwayTitle(pw)), organism = organism,
    gene_id = gene_id, gene_mapping = mapping$mapping, source = 'graphite',
    source_timestamp = as.character(graphite::pathwayTimestamp(pw)),
    source_cache = if (!is.null(collection$source_cache)) collection$source_cache else NA_character_,
    source_archive_md5 = if (!is.null(collection$archive_md5)) collection$archive_md5 else NA_character_)
  if (!igraph::ecount(graph)) {
    object <- unique(as.character(mapping$labels))
    for (name in names(attributes)) attr(object, name) <- attributes[[name]]
    attr(object, 'status') <- 'no_gene_edges'
    return(object)
  }
  for (name in names(attributes)) graph <- igraph::set_graph_attr(graph, name, attributes[[name]])
  igraph::set_graph_attr(graph, 'status', 'graph')
}
