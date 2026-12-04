# KEGG download layer. Values are gene igraphs or character gene sets.
.pa_kegg_list <- function(organism) KEGGREST::keggList('pathway', organism)
.pa_kegg_get <- function(pathway_id, kgml = FALSE) {
  if (kgml) KEGGREST::keggGet(pathway_id, option = 'kgml')
  else KEGGREST::keggGet(pathway_id)
}

.pa_kegg_ids <- function(ids, organism) {
  if (!is.character(ids) || anyNA(ids) || any(!nzchar(ids))) {
    stop('pathway_ids must contain nonempty KEGG pathway IDs.', call. = FALSE)
  }
  ids <- sub('^path:', '', ids)
  ids <- sub('^([a-z][a-z0-9]*):([0-9]{5})$', '\\1\\2', ids)
  if (any(!grepl(paste0('^', organism, '[0-9]{5}$'), ids))) {
    stop('Every pathway ID must belong to organism ', organism, '.', call. = FALSE)
  }
  unique(ids)
}

.pa_kegg_request <- function(fun, args, state, label, missing_ok = FALSE) {
  for (attempt in seq_len(state$retries + 1L)) {
    elapsed <- as.numeric(difftime(Sys.time(), state$last_request, units = 'secs'))
    if (is.finite(elapsed) && elapsed < state$interval) Sys.sleep(state$interval - elapsed)
    state$last_request <- Sys.time()
    value <- tryCatch(do.call(fun, args), error = identity)
    if (!inherits(value, 'error')) return(value)
    if (missing_ok && inherits(value, 'http_404')) return(NULL)
    if (attempt > state$retries || inherits(value, c('http_400', 'http_401', 'http_403', 'http_404'))) {
      stop('KEGG request failed (', label, '): ', conditionMessage(value), call. = FALSE)
    }
    Sys.sleep(min(2^(attempt - 1L), 4))
  }
}

.pa_kegg_metadata <- function() {
  data.frame(pathway_id = character(), pathway_name = character(), type = character(),
    status = character(), n_genes = integer(), n_edges = integer(),
    downloaded_at = character(), stringsAsFactors = FALSE)
}

.pa_kegg_validate_cache <- function(x, organism, gene_id) {
  if (!is.list(x) || !identical(attr(x, 'schema'), 1L) ||
      !identical(attr(x, 'organism'), organism) || !identical(attr(x, 'gene_id'), gene_id)) {
    stop('cache_file is not a matching TopoBPA KEGG cache (check organism and gene_id).', call. = FALSE)
  }
  ids <- names(x)
  if (is.null(ids)) ids <- character()
  catalog <- attr(x, 'catalog')
  meta <- attr(x, 'kegg_metadata')
  valid_values <- vapply(x, function(y) inherits(y, 'igraph') || is.character(y), logical(1L))
  if ((length(x) && (length(ids) != length(x) || anyDuplicated(ids) || anyNA(ids))) ||
      any(!valid_values) || !is.character(catalog) || is.null(names(catalog)) ||
      !is.data.frame(meta) || !all(names(.pa_kegg_metadata()) %in% names(meta)) ||
      !identical(as.character(meta$pathway_id), ids)) {
    stop('cache_file has invalid KEGG list contents or metadata.', call. = FALSE)
  }
  invisible(x)
}

#' Download KEGG pathways as graphs or gene sets
#'
#' Returns a named list keyed by KEGG pathway ID. Gene-to-gene KGML relations are
#' stored as igraph objects. Pathways without KGML or without usable gene edges
#' are stored as unique character vectors of gene names. KGML chemical reaction
#' edges are not converted into invented gene interactions.
#'
#' @param organism KEGG organism code, for example `hsa`, `mmu`, or `dme`.
#' @param pathway_ids Optional pathway IDs to retrieve. `NULL` retrieves the
#'   organism's complete pathway catalog.
#' @param cache_file Optional RDS file for incremental caching of the named list.
#'   Existing matching entries are reused without downloading them again.
#' @param refresh Ignore an existing cache and retrieve current KEGG data.
#' @param gene_id Use primary gene `symbol` names or original `kegg` gene IDs.
#'   Missing symbols retain their KEGG IDs; the original mapping is preserved.
#' @param request_interval Minimum seconds between requests, at least 0.34.
#' @param retries Number of retries for transient request failures.
#' @param quiet Suppress per-pathway progress messages.
#' @return A named list whose entries are igraph objects or character vectors.
#'   Attributes include `organism`, `gene_id`, the KEGG `catalog`, and a
#'   `kegg_metadata` data frame recording pathway names, object types and status.
#'   Both graphs and vectors retain pathway and gene-mapping attributes.
#' @keywords internal
#' @examples
#' \dontrun{
#' kegg <- download_kegg('hsa', cache_file = 'kegg_hsa.rds')
#' selected <- download_kegg('hsa', pathway_ids = c('hsa04630', 'hsa00010'))
#' selected[['hsa04630']]
#' attr(kegg, 'kegg_metadata')
#' }
.pa_download_kegg_rest <- function(organism = 'hsa', pathway_ids = NULL, cache_file = NULL,
                          refresh = FALSE, gene_id = c('symbol', 'kegg'),
                          request_interval = 0.4, retries = 2L, quiet = FALSE) {
  .pa_need(c('KEGGREST', 'igraph', 'xml2'))
  gene_id <- match.arg(gene_id)
  if (!is.character(organism) || length(organism) != 1L || is.na(organism) ||
      !grepl('^[a-z][a-z0-9]{1,4}$', organism)) {
    stop('organism must be one KEGG organism code, for example hsa or dme.', call. = FALSE)
  }
  for (arg in c('refresh', 'quiet')) {
    value <- get(arg)
    if (!is.logical(value) || length(value) != 1L || is.na(value)) stop(arg, ' must be TRUE or FALSE.')
  }
  if (length(request_interval) != 1L || !is.finite(request_interval) || request_interval < 0.34) {
    stop('request_interval must be at least 0.34 seconds.', call. = FALSE)
  }
  if (length(retries) != 1L || !is.finite(retries) || retries < 0 || retries != as.integer(retries)) {
    stop('retries must be a nonnegative integer.', call. = FALSE)
  }
  if (!is.null(pathway_ids)) {
    if (!length(pathway_ids)) stop('Use NULL for all pathways or provide at least one pathway ID.')
    pathway_ids <- .pa_kegg_ids(pathway_ids, organism)
  }
  if (!is.null(cache_file) && (!is.character(cache_file) || length(cache_file) != 1L ||
                              is.na(cache_file) || !nzchar(cache_file))) {
    stop('cache_file must be one RDS path or NULL.', call. = FALSE)
  }
  state <- new.env(parent = emptyenv())
  state$last_request <- as.POSIXct(NA)
  state$interval <- request_interval
  state$retries <- as.integer(retries)
  if (!is.null(cache_file) && file.exists(cache_file) && !refresh) {
    result <- readRDS(cache_file)
    .pa_kegg_validate_cache(result, organism, gene_id)
    # The REST collector appends its original metadata columns. Provider
    # provenance is applied by the public dispatcher after collection.
    attr(result, 'kegg_metadata') <- attr(result, 'kegg_metadata')[,
      names(.pa_kegg_metadata()), drop = FALSE]
  } else {
    catalog <- .pa_kegg_request(.pa_kegg_list, list(organism), state, 'pathway catalog')
    if (!is.character(catalog) || is.null(names(catalog)) || anyNA(catalog)) {
      stop('KEGG returned an invalid pathway catalog.', call. = FALSE)
    }
    ids <- .pa_kegg_ids(names(catalog), organism)
    if (length(ids) != length(catalog)) stop('KEGG returned duplicate pathway IDs.')
    names(catalog) <- ids
    result <- structure(list(), schema = 1L, organism = organism, gene_id = gene_id,
                        catalog = catalog, kegg_metadata = .pa_kegg_metadata())
  }
  catalog <- attr(result, 'catalog')
  wanted <- if (is.null(pathway_ids)) names(catalog) else pathway_ids
  if (any(!wanted %in% names(catalog))) {
    stop('Pathway IDs not found in the KEGG organism catalog: ',
         paste(setdiff(wanted, names(catalog)), collapse = ', '), call. = FALSE)
  }
  pending <- setdiff(wanted, names(result))
  for (i in seq_along(pending)) {
    id <- pending[i]
    title <- unname(catalog[[id]])
    if (!quiet) message('KEGG ', i, '/', length(pending), ': ', id, ' ', title)
    raw <- .pa_kegg_request(.pa_kegg_get, list(id, kgml = FALSE), state, paste0(id, ' genes'))
    if (!is.list(raw) || length(raw) != 1L || !is.list(raw[[1L]])) {
      stop('KEGG returned an invalid pathway record for ', id, '.', call. = FALSE)
    }
    genes <- .pa_kegg_gene_table(raw[[1L]], organism)
    kgml <- .pa_kegg_request(.pa_kegg_get, list(id, kgml = TRUE), state,
                            paste0(id, ' KGML'), missing_ok = TRUE)
    empty_kgml <- is.null(kgml) || (is.character(kgml) && !any(nzchar(trimws(kgml))))
    object <- if (empty_kgml) NULL else .pa_kegg_parse_kgml(
      kgml, genes, id, title, organism, gene_id)
    status <- if (empty_kgml) 'no_kgml' else if (is.null(object)) 'no_gene_edges' else 'graph'
    if (is.null(object)) {
      object <- unique(as.character(genes[[if (gene_id == 'symbol') 'symbol' else 'kegg_id']]))
      attr(object, 'pathway_id') <- id
      attr(object, 'pathway_name') <- title
      attr(object, 'organism') <- organism
      attr(object, 'gene_id') <- gene_id
      attr(object, 'gene_mapping') <- genes
      attr(object, 'source') <- 'KEGG pathway GENE field'
      attr(object, 'status') <- status
    } else {
      object <- igraph::set_graph_attr(object, 'status', status)
    }
    result[id] <- list(object)
    row <- data.frame(pathway_id = id, pathway_name = title,
      type = if (inherits(object, 'igraph')) 'igraph' else 'genes', status = status,
      n_genes = if (inherits(object, 'igraph')) igraph::vcount(object) else length(object),
      n_edges = if (inherits(object, 'igraph')) igraph::ecount(object) else 0L,
      downloaded_at = format(Sys.time(), tz = 'UTC', usetz = TRUE), stringsAsFactors = FALSE)
    attr(result, 'kegg_metadata') <- rbind(attr(result, 'kegg_metadata'), row)
    if (!is.null(cache_file)) {
      dir.create(dirname(cache_file), recursive = TRUE, showWarnings = FALSE)
      saveRDS(result, cache_file)
    }
  }
  if (!length(pending) && !is.null(cache_file) && !file.exists(cache_file)) saveRDS(result, cache_file)
  answer <- result[wanted]
  for (name in c('schema', 'organism', 'gene_id', 'catalog')) attr(answer, name) <- attr(result, name)
  meta <- attr(result, 'kegg_metadata')
  attr(answer, 'kegg_metadata') <- meta[match(wanted, meta$pathway_id), , drop = FALSE]
  answer
}

.pa_kegg_upgrade_source <- function(x, source = 'keggrest') {
  meta <- attr(x, 'kegg_metadata')
  for (name in c('source', 'source_cache', 'source_timestamp')) {
    if (!name %in% names(meta)) meta[[name]] <- rep(NA_character_, nrow(meta))
  }
  missing <- is.na(meta$source) | !nzchar(meta$source)
  meta$source[missing] <- source
  meta$source <- tolower(meta$source)
  missing_time <- is.na(meta$source_timestamp) | !nzchar(meta$source_timestamp)
  if (source == 'keggrest') meta$source_timestamp[missing_time] <- meta$downloaded_at[missing_time]
  attr(x, 'kegg_metadata') <- meta
  if (is.null(attr(x, 'catalog_source'))) attr(x, 'catalog_source') <- source
  if (is.null(attr(x, 'catalog_complete'))) attr(x, 'catalog_complete') <- identical(source, 'keggrest')
  x
}

.pa_kegg_subset <- function(x, ids) {
  answer <- x[ids]
  for (name in setdiff(names(attributes(x)), c('names', 'kegg_metadata'))) {
    attr(answer, name) <- attr(x, name)
  }
  meta <- attr(x, 'kegg_metadata')
  attr(answer, 'kegg_metadata') <- meta[match(ids, meta$pathway_id), , drop = FALSE]
  answer
}

.pa_kegg_save <- function(x, cache_file) {
  if (!is.null(cache_file)) {
    directory <- dirname(cache_file)
    if (!dir.exists(directory) && !dir.create(directory, recursive = TRUE, showWarnings = FALSE)) {
      stop('Could not create the KEGG cache directory: ', directory, call. = FALSE)
    }
    saveRDS(x, cache_file)
  }
  invisible(x)
}

.pa_kegg_merge <- function(x, added) {
  for (id in names(added)) x[id] <- list(added[[id]])
  meta <- attr(x, 'kegg_metadata')
  new_meta <- attr(added, 'kegg_metadata')
  meta <- rbind(meta[!meta$pathway_id %in% new_meta$pathway_id, , drop = FALSE], new_meta)
  rownames(meta) <- NULL
  attr(x, 'kegg_metadata') <- meta[match(names(x), meta$pathway_id), , drop = FALSE]
  catalog <- attr(x, 'catalog')
  extra <- attr(added, 'catalog')
  catalog[names(extra)] <- extra
  attr(x, 'catalog') <- catalog
  providers <- unique(attr(x, 'kegg_metadata')$source)
  attr(x, 'catalog_source') <- if (length(providers) > 1L) 'mixed' else providers[1L]
  attr(x, 'catalog_complete') <- isTRUE(attr(x, 'catalog_complete')) || isTRUE(attr(added, 'catalog_complete'))
  x
}

#' Download KEGG through Graphite or the KEGG REST API
#'
#' Automatic selection reuses matching TopoBPA cache entries, then reads the
#' Graphite bulk collection (preferring an existing local archive). Requested
#' IDs absent from Graphite are retrieved through KEGG REST. Absence from
#' Graphite does not prove the absence of a KEGG network.
#'
#' With `source = "auto"` and `pathway_ids = NULL`, the result covers Graphite's
#' collection plus already cached supplementary entries. This is not necessarily
#' the complete current KEGG catalog. Use `source = "keggrest"` for that catalog.
#'
#' @inheritParams .pa_download_kegg_rest
#' @param source `auto` (Graphite first), `graphite` (Graphite only), or
#'   `keggrest` (the complete official catalog and per-pathway KGML).
#' @param graphite_cache_file Optional existing Graphite archive RDS. Standard
#'   local Graphite caches are detected when this is NULL.
#' @return A named list of igraph objects or character gene vectors. Metadata
#'   records provider, source cache and source timestamp, and catalog coverage.
#' @export
#' @examples
#' \dontrun{
#' kegg <- download_kegg('hsa', c('hsa04630', 'hsa04010'))
#' attr(kegg, 'kegg_metadata')
#' complete <- download_kegg('hsa', source = 'keggrest')
#' }
download_kegg <- function(organism = 'hsa', pathway_ids = NULL, cache_file = NULL,
                          refresh = FALSE, gene_id = c('symbol', 'kegg'),
                          request_interval = 0.4, retries = 2L, quiet = FALSE,
                          source = c('auto', 'graphite', 'keggrest'),
                          graphite_cache_file = NULL) {
  source <- match.arg(source)
  gene_id <- match.arg(gene_id)
  if (!is.character(organism) || length(organism) != 1L || is.na(organism) ||
      !grepl('^[a-z][a-z0-9]{1,4}$', organism)) stop('organism must be one KEGG organism code.', call. = FALSE)
  for (name in c('refresh', 'quiet')) {
    value <- get(name)
    if (!is.logical(value) || length(value) != 1L || is.na(value)) stop(name, ' must be TRUE or FALSE.')
  }
  if (!is.numeric(request_interval) || length(request_interval) != 1L ||
      !is.finite(request_interval) || request_interval < 0.34) stop('request_interval must be at least 0.34 seconds.')
  if (!is.numeric(retries) || length(retries) != 1L || !is.finite(retries) ||
      retries < 0 || retries > .Machine$integer.max || retries != as.integer(retries)) {
    stop('retries must be a nonnegative integer.')
  }
  if (!is.null(pathway_ids)) {
    if (!length(pathway_ids)) stop('Use NULL for all pathways or provide pathway IDs.')
    pathway_ids <- .pa_kegg_ids(pathway_ids, organism)
  }
  for (name in c('cache_file', 'graphite_cache_file')) {
    value <- get(name)
    if (!is.null(value) && (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(value))) {
      stop(name, ' must be one file path or NULL.', call. = FALSE)
    }
  }
  result <- structure(list(), schema = 1L, organism = organism, gene_id = gene_id,
    catalog = stats::setNames(character(), character()),
    kegg_metadata = .pa_kegg_metadata(), catalog_complete = FALSE)
  result <- .pa_kegg_upgrade_source(result, 'graphite')
  if (!is.null(cache_file) && file.exists(cache_file) && !refresh) {
    result <- readRDS(cache_file)
    .pa_kegg_validate_cache(result, organism, gene_id)
    result <- .pa_kegg_upgrade_source(result)
  }
  rest_args <- list(organism = organism, pathway_ids = pathway_ids, cache_file = cache_file,
    refresh = refresh, gene_id = gene_id, request_interval = request_interval,
    retries = retries, quiet = quiet)
  if (source == 'keggrest') {
    if (length(result) && any(attr(result, 'kegg_metadata')$source != 'keggrest')) {
      stop('cache_file contains a different source provider. Use another cache or refresh = TRUE.', call. = FALSE)
    }
    answer <- .pa_kegg_upgrade_source(do.call(.pa_download_kegg_rest, rest_args), 'keggrest')
    attr(answer, 'catalog_source') <- 'keggrest'
    attr(answer, 'catalog_complete') <- TRUE
    # Retain unrequested entries already in the incremental cache.
    if (!is.null(cache_file) && file.exists(cache_file)) {
      stored <- .pa_kegg_upgrade_source(readRDS(cache_file), 'keggrest')
      attr(stored, 'catalog_source') <- 'keggrest'
      attr(stored, 'catalog_complete') <- TRUE
      .pa_kegg_save(stored, cache_file)
    }
    return(answer)
  }
  meta <- attr(result, 'kegg_metadata')
  eligible <- if (source == 'auto') names(result) else meta$pathway_id[meta$source == 'graphite']
  if (!refresh && !is.null(pathway_ids) && all(pathway_ids %in% eligible)) {
    return(.pa_kegg_subset(result, pathway_ids))
  }
  if (!refresh && is.null(pathway_ids) && length(result) &&
      (source == 'auto' || identical(attr(result, 'catalog_source'), 'graphite')) &&
      all(names(attr(result, 'catalog')) %in% eligible)) {
    return(.pa_kegg_subset(result, names(attr(result, 'catalog'))))
  }
  collection <- tryCatch(.pa_graphite_collection(organism,
    graphite_cache_file = graphite_cache_file, refresh = refresh), error = identity)
  if (inherits(collection, 'error')) {
    if (source == 'graphite') stop(conditionMessage(collection), call. = FALSE)
    if (!quiet) message('Graphite is unavailable; trying KEGG REST: ', conditionMessage(collection))
    # An existing mixed-source cache cannot be handed to the REST collector.
    if (length(result) && any(meta$source != 'keggrest')) rest_args$cache_file <- NULL
    added <- tryCatch(.pa_kegg_upgrade_source(do.call(.pa_download_kegg_rest, rest_args), 'keggrest'),
      error = function(e) stop('Graphite: ', conditionMessage(collection), '; KEGG REST: ', conditionMessage(e), call. = FALSE))
    result <- .pa_kegg_merge(result, added)
    .pa_kegg_save(result, cache_file)
    return(.pa_kegg_subset(result, names(added)))
  }
  if (!is.list(collection) || !is.list(collection$pathways) || !is.character(collection$catalog) ||
      is.null(names(collection$catalog)) || !all(names(collection$catalog) %in% names(collection$pathways))) {
    stop('Graphite returned an invalid pathway collection.', call. = FALSE)
  }
  catalog <- attr(result, 'catalog')
  catalog[names(collection$catalog)] <- collection$catalog
  attr(result, 'catalog') <- catalog
  wanted <- if (is.null(pathway_ids)) {
    if (source == 'graphite') names(collection$catalog) else unique(c(names(collection$catalog), names(result)))
  } else pathway_ids
  if (source == 'graphite' && any(!wanted %in% names(collection$pathways))) {
    stop('Pathway IDs absent from the Graphite collection: ',
      paste(setdiff(wanted, names(collection$pathways)), collapse = ', '),
      '. Absence from Graphite does not establish absence of KGML; use source = "auto" or "keggrest".', call. = FALSE)
  }
  for (id in wanted) {
    if (id %in% eligible) next
    if (id %in% names(collection$pathways)) {
      if (!quiet) message('Graphite: ', id, ' ', unname(collection$catalog[[id]]))
      object <- .pa_graphite_pathway(collection$pathways[[id]], organism,
        gene_id = gene_id, collection = collection)
      if (!inherits(object, 'igraph') && !is.character(object)) stop('Invalid Graphite pathway object for ', id, '.')
      get_attr <- function(name) if (inherits(object, 'igraph')) igraph::graph_attr(object, name) else attr(object, name)
      attr_value <- function(name, fallback = NA_character_) {
        value <- get_attr(name)
        if (is.null(value) || !length(value)) value <- fallback
        if (is.null(value) || !length(value)) NA_character_ else paste(as.character(value), collapse = '|')
      }
      row <- data.frame(pathway_id = id, pathway_name = unname(collection$catalog[[id]]),
        type = if (inherits(object, 'igraph')) 'igraph' else 'genes',
        status = if (inherits(object, 'igraph')) 'graph' else 'no_gene_edges',
        n_genes = if (inherits(object, 'igraph')) igraph::vcount(object) else length(object),
        n_edges = if (inherits(object, 'igraph')) igraph::ecount(object) else 0L,
        downloaded_at = format(Sys.time(), tz = 'UTC', usetz = TRUE),
        source = 'graphite', source_cache = attr_value('source_cache', collection$source_cache),
        source_timestamp = attr_value('source_timestamp'), stringsAsFactors = FALSE)
      added <- structure(stats::setNames(list(object), id), schema = 1L, organism = organism,
        gene_id = gene_id, catalog = collection$catalog, kegg_metadata = row,
        catalog_source = 'graphite', catalog_complete = FALSE)
    } else {
      # Only real REST responses can establish a supplementary gene-only case.
      extra_args <- rest_args
      extra_args$pathway_ids <- id
      extra_args$cache_file <- NULL
      extra_args$refresh <- FALSE
      added <- .pa_kegg_upgrade_source(do.call(.pa_download_kegg_rest, extra_args), 'keggrest')
    }
    result <- .pa_kegg_merge(result, added)
    .pa_kegg_save(result, cache_file)
  }
  if (is.null(attr(result, 'catalog_source')) || !length(result)) attr(result, 'catalog_source') <- 'graphite'
  .pa_kegg_save(result, cache_file)
  .pa_kegg_subset(result, wanted)
}

#' Load one KEGG pathway as a gene graph or gene vector
#' @param pathway_id One KEGG pathway ID.
#' @param species KEGG organism code, or legacy graphite name hsapiens,
#'   mmusculus, rnorvegicus, or dmelanogaster.
#' @param cache_file Optional RDS list cache written by [download_kegg()].
#' @param gene_id Gene symbols or original KEGG gene identifiers.
#' @param refresh Refresh the KEGG cache.
#' @param ... Other arguments passed to [download_kegg()].
#' @return One igraph object or a character vector of unique gene names.
#' @export
load_kegg_pathway <- function(pathway_id, species = 'hsapiens', cache_file = NULL,
                              gene_id = c('symbol', 'kegg'), refresh = FALSE, ...) {
  aliases <- c(hsapiens = 'hsa', mmusculus = 'mmu', rnorvegicus = 'rno', dmelanogaster = 'dme')
  if (length(species) != 1L || is.na(species)) stop('Provide one KEGG species code.')
  organism <- if (species %in% names(aliases)) unname(aliases[[species]]) else species
  if (length(pathway_id) != 1L) stop('Provide one KEGG pathway ID.')
  result <- download_kegg(organism, pathway_ids = pathway_id, cache_file = cache_file,
                         gene_id = match.arg(gene_id), refresh = refresh, ...)
  result[[1L]]
}
