.pa_need <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1L), quietly = TRUE)]
  if (length(missing)) stop('Required packages are not installed: ', paste(missing, collapse = ', '), call. = FALSE)
}
.pa_row_sums <- function(x) if (inherits(x, 'Matrix')) Matrix::rowSums(x) else base::rowSums(x)
.pa_col_sums <- function(x) if (inherits(x, 'Matrix')) Matrix::colSums(x) else base::colSums(x)
.pa_clean_id <- function(x) sub('^(ENTREZID:|SYMBOL:|ENSEMBL:|[a-z][a-z0-9]{1,4}:)', '', as.character(x))

