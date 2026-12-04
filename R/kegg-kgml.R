# Internal KEGG flat-record and KGML parsing. Download and cache policy lives in
# kegg.R; this file performs no network requests.

.pa_kegg_gene_table <- function(record, organism) {
  empty <- data.frame(kegg_id = character(), symbol = character(),
                      gene_id = character(), stringsAsFactors = FALSE)
  if (!is.list(record)) stop('A KEGG pathway record must be a list.', call. = FALSE)
  if (length(organism) != 1L || is.na(organism) || !nzchar(organism)) {
    stop('organism must identify one KEGG organism.', call. = FALSE)
  }
  value <- record$GENE
  if (is.null(value) || !length(value)) return(empty)
  if (is.list(value)) value <- unlist(value, use.names = TRUE)
  if (!is.character(value)) value <- as.character(value)
  nms <- names(value)
  # KEGGREST normally returns alternating accession/annotation values. Accept
  # named accession->annotation vectors too, for explicit cached input records.
  named_ids <- !is.null(nms) && length(nms) == length(value) &&
    all(!is.na(nms) & nzchar(nms)) &&
    all(grepl('^[[:alnum:]_.:-]+$', nms))
  if (named_ids) {
    ids <- nms
    descriptions <- unname(value)
  } else {
    if (length(value) %% 2L != 0L) {
      stop('The KEGG GENE field must contain accession/description pairs.', call. = FALSE)
    }
    ids <- value[seq.int(1L, length(value), by = 2L)]
    descriptions <- value[seq.int(2L, length(value), by = 2L)]
  }
  ids <- trimws(unname(ids))
  if (anyNA(ids) || any(!nzchar(ids)) || any(!grepl('^[[:alnum:]_.:-]+$', ids))) {
    stop('The KEGG GENE field contains invalid gene identifiers.', call. = FALSE)
  }
  prefixed <- grepl(':', ids, fixed = TRUE)
  if (any(prefixed & !startsWith(ids, paste0(organism, ':')))) {
    stop('KEGG gene identifiers do not match the requested organism.', call. = FALSE)
  }
  kegg_ids <- ifelse(prefixed, ids, paste0(organism, ':', ids))
  accessions <- sub('^[^:]+:', '', kegg_ids)
  descriptions[is.na(descriptions)] <- ''
  symbols <- trimws(sub(',.*$', '', sub(';.*$', '', descriptions)))
  valid_symbol <- grepl(';', descriptions, fixed = TRUE) & nzchar(symbols) &
    !grepl('[[:space:]]', symbols) & !symbols %in% c('-', 'NA')
  symbols[!valid_symbol] <- kegg_ids[!valid_symbol]
  result <- data.frame(kegg_id = kegg_ids, symbol = unname(symbols),
                        gene_id = accessions, stringsAsFactors = FALSE)
  result[!duplicated(result$kegg_id), , drop = FALSE]
}

.pa_kgml_pathway_id <- function(id) {
  sub('^([[:alnum:]]+):([0-9]{5})$', '\\1\\2', sub('^path:', '', id))
}

.pa_kegg_parse_kgml <- function(kgml, genes, pathway_id, pathway_name,
                                organism, gene_id = c('symbol', 'kegg')) {
  .pa_need(c('xml2', 'igraph'))
  gene_id <- match.arg(gene_id)
  if (!is.character(kgml) || !length(kgml) || anyNA(kgml) ||
      !nzchar(trimws(paste(kgml, collapse = '\n')))) {
    stop('KGML must contain a nonempty XML document.', call. = FALSE)
  }
  if (!is.data.frame(genes) ||
      !all(c('kegg_id', 'symbol', 'gene_id') %in% names(genes))) {
    stop('genes must be a KEGG gene mapping table.', call. = FALSE)
  }
  genes <- genes[, c('kegg_id', 'symbol', 'gene_id'), drop = FALSE]
  genes[] <- lapply(genes, as.character)
  if (anyNA(genes$kegg_id) || any(!nzchar(genes$kegg_id)) ||
      anyDuplicated(genes$kegg_id)) {
    stop('The KEGG gene mapping table needs unique, nonempty IDs.', call. = FALSE)
  }
  missing_symbol <- is.na(genes$symbol) | !nzchar(genes$symbol)
  genes$symbol[missing_symbol] <- genes$kegg_id[missing_symbol]
  document <- tryCatch(xml2::read_xml(paste(kgml, collapse = '\n'), options = 'NONET'),
    error = function(e) stop('Invalid KGML XML: ', conditionMessage(e), call. = FALSE))
  root <- xml2::xml_root(document)
  if (xml2::xml_name(root) != 'pathway') {
    stop('Invalid KGML: the root element must be pathway.', call. = FALSE)
  }
  xml_id <- xml2::xml_attr(root, 'name')
  xml_org <- xml2::xml_attr(root, 'org')
  if (is.na(xml_id) ||
      .pa_kgml_pathway_id(xml_id) != .pa_kgml_pathway_id(pathway_id)) {
    stop('KGML pathway ID does not match the requested pathway.', call. = FALSE)
  }
  if (is.na(xml_org) || xml_org != organism) {
    stop('KGML organism does not match the requested organism.', call. = FALSE)
  }
  entries <- xml2::xml_find_all(root, './entry')
  entry_ids <- xml2::xml_attr(entries, 'id')
  entry_types <- xml2::xml_attr(entries, 'type')
  if (anyNA(entry_ids) || any(!nzchar(entry_ids)) || anyDuplicated(entry_ids) ||
      anyNA(entry_types) || any(!nzchar(entry_types))) {
    stop('Invalid KGML entry identifiers or types.', call. = FALSE)
  }
  entry_members <- vector('list', length(entries))
  names(entry_members) <- entry_ids
  for (i in seq_along(entries)) {
    if (entry_types[i] == 'gene') {
      names_i <- xml2::xml_attr(entries[[i]], 'name')
      ids_i <- if (is.na(names_i)) character() else
        strsplit(trimws(names_i), '[[:space:]]+')[[1L]]
      entry_members[[i]] <- unique(ids_i[startsWith(ids_i, paste0(organism, ':'))])
    } else entry_members[[i]] <- character()
  }
  all_gene_ids <- unique(unlist(entry_members, use.names = FALSE))
  additional <- setdiff(all_gene_ids, genes$kegg_id)
  if (length(additional)) {
    genes <- rbind(genes, data.frame(kegg_id = additional, symbol = additional,
      gene_id = sub('^[^:]+:', '', additional), stringsAsFactors = FALSE))
  }
  # Complexes expand only along explicit relations; no intra-complex clique is
  # fabricated. Cache completed expansions, but retain a recursion stack to
  # detect malformed cycles instead of silently dropping their connections.
  completed <- new.env(parent = emptyenv())
  resolve <- function(id, stack = character()) {
    if (id %in% stack) stop('Cyclic KGML group components.', call. = FALSE)
    index <- match(id, entry_ids)
    if (is.na(index)) stop('KGML relation/component references missing entry ', id, '.', call. = FALSE)
    if (exists(id, envir = completed, inherits = FALSE)) {
      return(get(id, envir = completed, inherits = FALSE))
    }
    result <- entry_members[[index]]
    if (entry_types[index] == 'group') {
      components <- xml2::xml_attr(xml2::xml_find_all(entries[[index]], './component'), 'id')
      if (anyNA(components) || any(!nzchar(components))) {
        stop('Invalid KGML group component ID.', call. = FALSE)
      }
      result <- unique(unlist(lapply(components, resolve, stack = c(stack, id)),
                               use.names = FALSE))
    }
    assign(id, result, envir = completed)
    result
  }
  invisible(lapply(entry_ids, resolve))
  labels <- if (gene_id == 'symbol') genes$symbol else genes$kegg_id
  label_map <- stats::setNames(labels, genes$kegg_id)
  relations <- xml2::xml_find_all(root, './relation')
  directional <- c('activation', 'inhibition', 'expression', 'repression',
    'indirect effect', 'state change', 'phosphorylation', 'dephosphorylation',
    'glycosylation', 'ubiquitination', 'methylation')
  edges <- list()
  for (relation in relations) {
    source_id <- xml2::xml_attr(relation, 'entry1')
    target_id <- xml2::xml_attr(relation, 'entry2')
    if (is.na(source_id) || is.na(target_id)) {
      stop('Invalid KGML relation endpoints.', call. = FALSE)
    }
    sources <- resolve(source_id)
    targets <- resolve(target_id)
    if (!length(sources) || !length(targets)) next
    relation_type <- xml2::xml_attr(relation, 'type')
    if (is.na(relation_type)) relation_type <- ''
    subtypes <- xml2::xml_find_all(relation, './subtype')
    subtype <- xml2::xml_attr(subtypes, 'name')
    subtype_value <- xml2::xml_attr(subtypes, 'value')
    subtype[is.na(subtype)] <- ''
    subtype_value[is.na(subtype_value)] <- ''
    association_only <- length(subtype) &&
      all(subtype %in% c('binding/association', 'dissociation', 'missing interaction'))
    is_directed <- any(subtype %in% directional) ||
      (relation_type %in% c('ECrel', 'GErel') && !association_only)
    positive <- any(subtype %in% c('activation', 'expression'))
    negative <- any(subtype %in% c('inhibition', 'repression'))
    sign <- if (positive && !negative) 1L else if (negative && !positive) -1L else 0L
    edge <- expand.grid(from = unique(unname(label_map[sources])),
                        to = unique(unname(label_map[targets])),
                        stringsAsFactors = FALSE)
    edge$relation_type <- relation_type
    edge$subtype <- paste(subtype, collapse = '|')
    edge$subtype_value <- paste(subtype_value, collapse = '|')
    edge$entry1 <- source_id
    edge$entry2 <- target_id
    edge$direction <- if (is_directed) 'directed' else 'undirected'
    edge$sign <- sign
    edges[[length(edges) + 1L]] <- edge
    if (!is_directed) {
      reverse <- edge
      reverse$from <- edge$to
      reverse$to <- edge$from
      edges[[length(edges) + 1L]] <- reverse
    }
  }
  if (!length(edges)) return(NULL)
  edge_table <- unique(do.call(rbind, edges))
  node_names <- unique(labels)
  vertices <- data.frame(name = node_names,
    kegg_id = vapply(node_names, function(id) paste(unique(genes$kegg_id[labels == id]), collapse = '|'), character(1L)),
    symbol = vapply(node_names, function(id) paste(unique(genes$symbol[labels == id]), collapse = '|'), character(1L)),
    stringsAsFactors = FALSE)
  graph <- igraph::graph_from_data_frame(edge_table, directed = TRUE, vertices = vertices)
  attributes <- list(pathway_id = .pa_kgml_pathway_id(pathway_id),
    pathway_name = pathway_name, organism = organism, gene_id = gene_id,
    source = 'KEGG KGML gene relations', gene_mapping = genes)
  for (name in names(attributes)) graph <- igraph::set_graph_attr(graph, name, attributes[[name]])
  graph
}
