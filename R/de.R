# =============================================================================
#  R/de.R
#  The differential expression step: one function that takes the count matrix
#  and the sample sheet, runs DESeq2, and returns everything the plots need.
#
#  The steps are the ones from the DESeq2 vignette and the Bioconductor
#  RNA-seq workflow (Love et al.), in the order they are meant to be run:
#    1. build the DESeqDataSet with a design formula
#    2. drop genes that are essentially never expressed (pre-filtering)
#    3. run DESeq(): size factors, dispersion estimates, Wald test
#    4. extract the contrast, optionally with shrunken fold changes
# =============================================================================

#' Choose the default adjustment covariate for a dataset.
#'
#' The bundled airway example is a paired experiment (4 donors x 2 conditions),
#' so adjusting for donor accounts for baseline differences between cell lines.
#' Uploaded datasets default to "none" until the user inspects their own design.
default_adjust_for <- function(coldata, condition_col, is_example = FALSE) {
  cols <- setdiff(colnames(coldata), condition_col)
  if (isTRUE(is_example) && "donor" %in% cols) {
    return("donor")
  }
  "none"
}

#' Run a full DESeq2 analysis.
#'
#' @param counts         numeric matrix, genes x samples (from read_counts_csv)
#' @param coldata        data frame, samples x metadata (from read_coldata_csv)
#' @param condition_col  name of the column holding the groups to compare
#' @param reference_level the group used as the baseline (becomes the first
#'                        factor level, so fold changes read "other / baseline")
#' @param adjust_for     optional name of one more column to include in the
#'                        design, e.g. the donor, to account for paired samples
#' @param numerator      group on top of the fold change
#' @param denominator    group on the bottom of the fold change
#' @param alpha          FDR used for DESeq2's independent filtering
#' @param shrink         TRUE to shrink the log2 fold changes (apeglm when it is
#'                       installed, DESeq2's "normal" prior otherwise)
#' @param min_count      a gene must have at least this many reads in at least
#'                        as many samples as the smallest group to be kept
#'
#' @return a list with the DESeqDataSet, the results, and a few facts about the
#'         run that the app prints so the reader knows what was actually done.
run_deseq <- function(counts, coldata, condition_col, reference_level = NULL,
                      adjust_for = NULL, numerator, denominator,
                      alpha = 0.05, shrink = TRUE, min_count = 10) {

  coldata <- as.data.frame(coldata)
  coldata <- align_coldata(counts, coldata)

  if (length(condition_col) != 1 || is.na(condition_col) ||
      !condition_col %in% colnames(coldata)) {
    stop("The selected condition column is missing from the sample sheet.")
  }
  if (anyNA(coldata[[condition_col]]) || any(!nzchar(trimws(as.character(coldata[[condition_col]]))))) {
    stop("The condition column contains missing or empty values.")
  }
  if (length(numerator) != 1 || length(denominator) != 1 ||
      is.na(numerator) || is.na(denominator) || identical(numerator, denominator)) {
    stop("Choose two distinct, non-missing condition levels for the contrast.")
  }
  if (!numerator %in% as.character(coldata[[condition_col]]) ||
      !denominator %in% as.character(coldata[[condition_col]])) {
    stop("The requested numerator and denominator must both occur in the condition column.")
  }

  # --- 1. the design -------------------------------------------------------
  # DESeq2 works on factors, and the first level is the reference. We set the
  # denominator as the reference so the coefficient name and the fold change
  # both read in the direction the user asked for.
  cond <- factor(as.character(coldata[[condition_col]]))
  if (!is.null(reference_level) && nzchar(reference_level) && reference_level %in% levels(cond)) {
    cond <- stats::relevel(cond, ref = reference_level)
  }
  coldata[[condition_col]] <- cond

  group_sizes <- table(cond)
  if (length(group_sizes) < 2) {
    stop("The chosen column has fewer than two groups, so there is nothing to compare.")
  }
  if (any(group_sizes < 2)) {
    stop(sprintf(
      "Every group needs at least 2 samples. '%s' has only %d.",
      names(group_sizes)[which.min(group_sizes)], min(group_sizes)
    ))
  }

  design_terms <- character(0)
  if (!is.null(adjust_for) && length(adjust_for) == 1 && !is.na(adjust_for) &&
      nzchar(adjust_for) && adjust_for != "none") {
    if (!adjust_for %in% colnames(coldata)) {
      stop("The selected adjustment variable is missing from the sample sheet.")
    }
    if (identical(adjust_for, condition_col)) {
      stop("The adjustment variable must differ from the condition variable.")
    }
    if (anyNA(coldata[[adjust_for]]) ||
        any(!nzchar(trimws(as.character(coldata[[adjust_for]]))))) {
      stop("The adjustment variable contains missing or empty values.")
    }
    coldata[[adjust_for]] <- factor(as.character(coldata[[adjust_for]]))
    if (nlevels(coldata[[adjust_for]]) < 2) {
      stop("The adjustment variable must contain at least two levels.")
    }
    design_terms <- adjust_for
  }
  design <- stats::as.formula(paste("~", paste(c(design_terms, condition_col), collapse = " + ")))

  # Reject aliased/confounded designs before DESeq2 is called. A full-rank
  # model matrix is necessary for the requested coefficients to be estimable.
  design_matrix <- stats::model.matrix(design, data = coldata)
  if (qr(design_matrix)$rank < ncol(design_matrix)) {
    stop("The design is not full rank: condition and adjustment variables may be confounded.")
  }
  if (nrow(design_matrix) <= ncol(design_matrix)) {
    stop("The design leaves no residual degrees of freedom; add biological replicates.")
  }

  dds <- DESeq2::DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = design)

  # --- 2. pre-filtering ----------------------------------------------------
  # Genes with almost no reads add nothing but noise and multiple-testing
  # burden. This is a filter on expression, not on the result, so it does not
  # bias the p-values. Independent filtering inside results() happens later.
  n_genes_before <- nrow(dds)
  keep <- rowSums(DESeq2::counts(dds) >= min_count) >= min(group_sizes)
  dds <- dds[keep, ]
  if (nrow(dds) < 10) {
    stop("Fewer than 10 genes are expressed enough to test. Check that the count matrix is raw read counts.")
  }

  # --- 3. the model --------------------------------------------------------
  dds <- DESeq2::DESeq(dds, quiet = TRUE)

  # --- 4. the contrast -----------------------------------------------------
  coef_name <- paste0(condition_col, "_", numerator, "_vs_", denominator)
  res <- DESeq2::results(dds, contrast = c(condition_col, numerator, denominator), alpha = alpha)

  # Shrinkage pulls the fold changes of low-count genes towards zero, which
  # makes ranking and the volcano plot less noisy. The p-values still come
  # from the Wald test, which is why `res` is handed over as the starting point.
  # apeglm is the method recommended in the current Bioconductor workflow, but
  # it is an extra package; when it is not installed we use DESeq2's built-in
  # "normal" prior instead, and the app reports which one ran.
  shrunk <- "none"
  if (isTRUE(shrink)) {
    if (requireNamespace("apeglm", quietly = TRUE) && coef_name %in% DESeq2::resultsNames(dds)) {
      shrunk_res <- try(
        DESeq2::lfcShrink(dds, coef = coef_name, res = res, type = "apeglm", quiet = TRUE),
        silent = TRUE
      )
      if (!inherits(shrunk_res, "try-error")) {
        res <- shrunk_res
        shrunk <- "apeglm"
      }
    }
    if (identical(shrunk, "none")) {
      shrunk_res <- try(
        DESeq2::lfcShrink(dds, contrast = c(condition_col, numerator, denominator),
                          res = res, type = "normal", quiet = TRUE),
        silent = TRUE
      )
      if (!inherits(shrunk_res, "try-error")) {
        res <- shrunk_res
        shrunk <- "normal prior"
      }
    }
  }

  list(
    dds = dds,
    res = res,
    shrunk = shrunk,
    design = design,
    n_genes_before = n_genes_before,
    n_genes_tested = nrow(dds),
    n_genes_filtered = n_genes_before - nrow(dds),
    group_sizes = group_sizes,
    contrast = c(numerator = numerator, denominator = denominator),
    alpha = alpha
  )
}

#' Turn a DESeqResults object into a plain data frame with a gene column.
#'
#' Also adds a `status` column used by the volcano plot: "up", "down" or
#' "ns", using the two cut-offs from the sidebar. When a gene-symbol lookup is
#' supplied, the readable symbol is added as `symbol` and used for plot labels.
results_dataframe <- function(res, padj_cut, lfc_cut, symbols = NULL) {
  df <- as.data.frame(res)
  df$gene <- rownames(df)
  df <- df[, c("gene", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]

  if (!is.null(symbols)) {
    df$symbol <- unname(symbols[df$gene])
    df$label <- ifelse(is.na(df$symbol) | df$symbol == "", df$gene, df$symbol)
    df <- df[, c("gene", "symbol", setdiff(colnames(df), c("gene", "symbol")))]
  } else {
    df$label <- df$gene
  }

  significant <- !is.na(df$padj) & df$padj < padj_cut
  df$status <- "ns"
  df$status[significant & df$log2FoldChange >= lfc_cut] <- "up"
  df$status[significant & df$log2FoldChange <= -lfc_cut] <- "down"

  df[order(df$padj, na.last = TRUE), , drop = FALSE]
}


#' Create the canonical downstream pathway-enrichment handoff table.
#'
#' Only rows with a finite signed test statistic are exported, making this file
#' directly usable as a preranked GSEA input after choosing the score column.
pathway_export_table <- function(df, organism = "unspecified", id_type = "unspecified",
                                 genome_assembly = "unspecified") {
  required <- c("gene", "baseMean", "log2FoldChange", "stat", "pvalue", "padj")
  missing <- setdiff(required, colnames(df))
  if (length(missing) > 0) stop(paste("Missing columns for enrichment export:", paste(missing, collapse = ", ")))
  keep <- !is.na(df$stat) & is.finite(df$stat)
  symbol <- if ("symbol" %in% colnames(df)) as.character(df$symbol[keep]) else rep("", sum(keep))
  data.frame(
    gene_id = as.character(df$gene[keep]), gene_symbol = symbol,
    baseMean = df$baseMean[keep], log2FoldChange = df$log2FoldChange[keep],
    stat = df$stat[keep], pvalue = df$pvalue[keep], padj = df$padj[keep],
    organism = organism, genome_assembly = genome_assembly, id_type = id_type,
    stringsAsFactors = FALSE, check.names = FALSE
  )
}

#' Return significant genes and the tested-gene universe for ORA.
ora_gene_lists <- function(df, padj_cut, lfc_cut) {
  if (!all(c("gene", "pvalue", "padj", "log2FoldChange") %in% colnames(df))) {
    stop("Results table lacks the columns required for ORA gene lists.")
  }
  tested <- !is.na(df$pvalue)
  significant <- tested & !is.na(df$padj) & !is.na(df$log2FoldChange) &
    df$padj < padj_cut & abs(df$log2FoldChange) >= lfc_cut
  list(background = as.character(df$gene[tested]),
       significant = as.character(df$gene[significant]))
}
