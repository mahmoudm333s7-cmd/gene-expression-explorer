# =============================================================================
#  R/data.R
#  Reading and checking the two inputs the app needs:
#    1. a count matrix  - one row per gene, one column per sample
#    2. a sample sheet  - one row per sample, with the groups we compare
#
#  Everything here is plain base R so it is easy to follow and easy to test.
# =============================================================================

#' Read a count matrix from a CSV file.
#'
#' The first column is taken as the gene id. Every other column must be a
#' whole number of reads for one sample, and the column names are the sample
#' ids. Returns a numeric matrix with gene ids as row names.
read_counts_csv <- function(path) {
  counts <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)

  if (ncol(counts) < 3) {
    stop("The count matrix needs one gene-id column and at least two sample columns.")
  }

  gene_ids <- as.character(counts[[1]])
  mat <- as.matrix(counts[, -1, drop = FALSE])
  suppressWarnings(storage.mode(mat) <- "double")

  if (anyNA(mat)) {
    stop("The count matrix has empty or non-numeric cells. Only numbers are allowed after the gene-id column.")
  }
  if (any(mat < 0)) {
    stop("The count matrix has negative values. Counts cannot be negative.")
  }
  if (any(mat != round(mat))) {
    stop("The count matrix has non-integer values. Use raw read counts, not FPKM/TPM or normalised values.")
  }

  # Duplicated gene ids would make the results table ambiguous, so we keep the
  # first row of each id and drop the repeats.
  if (anyDuplicated(gene_ids)) {
    keep <- !duplicated(gene_ids)
    mat <- mat[keep, , drop = FALSE]
    gene_ids <- gene_ids[keep]
  }
  if (any(gene_ids == "" | is.na(gene_ids))) {
    stop("Some genes have an empty id.")
  }

  rownames(mat) <- gene_ids
  mat
}

#' Read a sample sheet from a CSV file.
#'
#' The first column is the sample id and must match the count matrix column
#' names. The remaining columns are metadata; the app uses one of them as the
#' grouping variable and optionally another as a covariate.
read_coldata_csv <- function(path) {
  cd <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)

  if (ncol(cd) < 2) {
    stop("The sample sheet needs a sample-id column and at least one grouping column.")
  }

  ids <- as.character(cd[[1]])
  if (anyDuplicated(ids)) {
    stop("The sample sheet has duplicated sample ids.")
  }
  rownames(cd) <- ids
  cd[, -1, drop = FALSE]
}

#' Check that the count matrix and the sample sheet describe the same samples.
#'
#' Returns a character vector of problems; an empty vector means the two files
#' fit together and the analysis can run.
check_inputs <- function(counts, coldata) {
  problems <- character(0)

  missing_meta <- setdiff(colnames(counts), rownames(coldata))
  if (length(missing_meta) > 0) {
    problems <- c(problems, sprintf(
      "%d sample(s) in the count matrix are missing from the sample sheet: %s",
      length(missing_meta), paste(utils::head(missing_meta, 5), collapse = ", ")
    ))
  }

  missing_counts <- setdiff(rownames(coldata), colnames(counts))
  if (length(missing_counts) > 0) {
    problems <- c(problems, sprintf(
      "%d sample(s) in the sample sheet have no column in the count matrix: %s",
      length(missing_counts), paste(utils::head(missing_counts, 5), collapse = ", ")
    ))
  }

  if (length(intersect(colnames(counts), rownames(coldata))) < 2) {
    problems <- c(problems, "Fewer than two samples match between the two files.")
  }

  problems
}

#' Align sample metadata to the count-matrix column order.
#'
#' Validate that the two inputs contain exactly the same unique sample IDs,
#' then explicitly reorder metadata before it reaches DESeq2.
align_coldata <- function(counts, coldata) {
  if (is.null(colnames(counts)) || is.null(rownames(coldata))) {
    stop("The count matrix needs sample column names and the sample sheet needs sample row names.")
  }
  if (anyDuplicated(colnames(counts))) {
    stop("The count matrix has duplicated sample IDs.")
  }
  if (anyDuplicated(rownames(coldata))) {
    stop("The sample sheet has duplicated sample IDs.")
  }

  problems <- check_inputs(counts, coldata)
  if (length(problems) > 0) {
    stop(paste(problems, collapse = " "))
  }
  coldata[colnames(counts), , drop = FALSE]
}

#' Read an optional gene-id to gene-symbol lookup.
#'
#' The CSV needs a `gene_id` and a `symbol` column. Returns a named character
#' vector (names are gene ids) or NULL when the file does not exist, in which
#' case the app simply keeps the gene ids it was given.
read_gene_symbols <- function(path) {
  if (is.null(path) || !file.exists(path)) {
    return(NULL)
  }
  map <- utils::read.csv(path, stringsAsFactors = FALSE)
  if (!all(c("gene_id", "symbol") %in% colnames(map))) {
    return(NULL)
  }
  stats::setNames(as.character(map$symbol), as.character(map$gene_id))
}
