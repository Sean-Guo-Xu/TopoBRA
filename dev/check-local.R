# Check the installed namespace and bundled references without repository access.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript check-local.R package_library source_directory")
library(TopoBPA, lib.loc = normalizePath(args[1L], mustWork = TRUE))
source_dir <- normalizePath(args[2L], winslash = "/", mustWork = TRUE)
files <- list.files(file.path(source_dir, "R"), "\\.R$", full.names = TRUE)
invisible(lapply(files, function(file) parse(file = file)))
codetools::checkUsagePackage("TopoBPA")
for (rd in list.files(file.path(source_dir, "man"), "\\.Rd$", full.names = TRUE)) {
  tools::checkRd(tools::parse_Rd(rd))
}
result <- testthat::test_dir(file.path(source_dir, "tests", "testthat"),
                            reporter = "summary", stop_on_failure = TRUE)
counts <- as.data.frame(result)
cat("Passed expectations:", sum(counts$passed), "\n")
cat("PASS: installed namespace, R syntax, Rd parsing and testthat tests.\n")
