#!/usr/bin/env Rscript
# =============================================================================
#  tests/run-tests.R
#
#  Small checks that the pieces work without opening the app.
#  Run from the project root:   Rscript tests/run-tests.R
#
#  Base R only (no testthat), so nothing extra has to be installed.
# =============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})

source("R/data.R")
source("R/de.R")
source("R/plots.R")

passed <- 0
check <- function(label, expr) {
  ok <- isTRUE(tryCatch(expr, error = function(e) { message("  error: ", conditionMessage(e)); FALSE }))
  if (!ok) stop("FAILED: ", label, call. = FALSE)
  passed <<- passed + 1
  cat("ok -", label, "\n")
}

expect_error <- function(label, expr, pattern = NULL) {
  e <- tryCatch({ force(expr); NULL }, error = function(e) e)
  if (is.null(e)) stop("FAILED (no error raised): ", label, call. = FALSE)
  if (!is.null(pattern) && !grepl(pattern, conditionMessage(e))) {
    stop("FAILED (wrong message): ", label, " -> ", conditionMessage(e), call. = FALSE)
  }
  passed <<- passed + 1
  cat("ok -", label, "\n")
}

# ---- a tiny fake experiment: 4 samples, 2 groups, 200 genes ----------------
set.seed(42)
genes <- sprintf("gene%03d", 1:200)
samples <- c("s1", "s2", "s3", "s4")
# mean expression varies a lot between genes, and the counts are overdispersed
# (negative binomial), which is what DESeq2 expects to see in real data.
lambda <- 2^stats::rnorm(200, mean = 6, sd = 2)
mat <- matrix(stats::rnbinom(200 * 4, mu = lambda, size = 5), nrow = 200,
              dimnames = list(NULL, samples))
rownames(mat) <- genes
mat["gene001", c("s3", "s4")] <- mat["gene001", c("s3", "s4")] * 6  # true effect
meta <- data.frame(condition = c("control", "control", "treated", "treated"),
                   row.names = samples)

# ---- R/data.R --------------------------------------------------------------
tmp_counts <- tempfile(fileext = ".csv")
write.csv(data.frame(gene_id = genes, mat, check.names = FALSE), tmp_counts, row.names = FALSE)
counts <- read_counts_csv(tmp_counts)
check("read_counts_csv keeps the gene ids and sample names",
      identical(rownames(counts), genes) && identical(colnames(counts), samples))
check("read_counts_csv returns a numeric matrix", is.numeric(counts) && is.matrix(counts))

bad <- tempfile(fileext = ".csv")
write.csv(data.frame(gene_id = genes, s1 = c(1.5, rep(1, 199)), s2 = 1), bad, row.names = FALSE)
expect_error("read_counts_csv refuses non-integer counts", read_counts_csv(bad), "non-integer")

bad2 <- tempfile(fileext = ".csv")
write.csv(data.frame(gene_id = genes, s1 = c("x", rep("1", 199)), s2 = "1"), bad2, row.names = FALSE)
expect_error("read_counts_csv refuses non-numeric counts", read_counts_csv(bad2), "non-numeric")

tmp_meta <- tempfile(fileext = ".csv")
write.csv(data.frame(sample_id = samples, condition = meta$condition), tmp_meta, row.names = FALSE)
coldata <- read_coldata_csv(tmp_meta)
check("read_coldata_csv uses the first column as row names",
      identical(rownames(coldata), samples))

check("check_inputs accepts matching files", length(check_inputs(counts, coldata)) == 0)
shuffled_coldata <- coldata[c(4, 2, 1, 3), , drop = FALSE]
aligned_coldata <- align_coldata(counts, shuffled_coldata)
check("align_coldata reorders metadata to count-column order",
      identical(rownames(aligned_coldata), colnames(counts)))
check("align_coldata preserves each sample's metadata after reordering",
      identical(aligned_coldata["s1", "condition"], coldata["s1", "condition"]))
wrong_meta <- coldata
rownames(wrong_meta) <- c("s1", "s2", "s3", "sX")
check("check_inputs reports a sample missing from the sheet",
      length(check_inputs(counts, wrong_meta)) > 0)

# ---- R/de.R ----------------------------------------------------------------
fit <- run_deseq(counts, coldata[c(4, 2, 1, 3), , drop = FALSE],
                 "condition", "control", NULL, "treated", "control",
                 alpha = 0.05, shrink = TRUE)
check("run_deseq returns a DESeqDataSet and a results table",
      inherits(fit$dds, "DESeqDataSet") && inherits(fit$res, "DESeqResults"))
check("run_deseq reports which shrinkage ran",
      fit$shrunk %in% c("apeglm", "normal prior", "none"))
check("run_deseq aligns shuffled sample metadata before fitting",
      identical(rownames(SummarizedExperiment::colData(fit$dds)), samples))
expect_error("run_deseq rejects an unknown condition column",
             run_deseq(counts, coldata, "missing_condition", "control", NULL,
                       "treated", "control"), "condition column is missing")
expect_error("run_deseq rejects a missing adjustment variable",
             run_deseq(counts, coldata, "condition", "control", "missing_batch",
                       "treated", "control"), "adjustment variable is missing")
confounded <- coldata
confounded$batch <- confounded$condition
expect_error("run_deseq rejects a confounded design",
             run_deseq(counts, confounded, "condition", "control", "batch",
                       "treated", "control"), "not full rank")
check("run_deseq pre-filters genes", fit$n_genes_tested <= fit$n_genes_before)

df <- results_dataframe(fit$res, 0.05, 1)
check("results_dataframe has one row per tested gene", nrow(df) == fit$n_genes_tested)
check("results_dataframe adds a status column",
      all(c("gene", "padj", "status") %in% colnames(df)))
check("results_dataframe is sorted by adjusted p-value",
      !is.na(df$padj[1]) && df$padj[1] == min(df$padj, na.rm = TRUE))
pathway_export <- pathway_export_table(df, "Drosophila melanogaster", "FlyBase", "BDGP6")
check("pathway export uses the canonical gene_id and stat columns",
      all(c("gene_id", "gene_symbol", "log2FoldChange", "stat", "pvalue", "padj", "organism", "id_type") %in% colnames(pathway_export)))
check("pathway export contains only finite GSEA ranking statistics",
      all(is.finite(pathway_export$stat)))
ora_lists <- ora_gene_lists(df, 0.05, 1)
check("ORA significant genes are a subset of the tested-gene background",
      all(ora_lists$significant %in% ora_lists$background))
check("ORA background excludes genes without a test p-value",
      all(ora_lists$background %in% df$gene[!is.na(df$pvalue)]))
check("the spike-in gene is called up",
      df$status[df$gene == "gene001"][1] == "up")

expect_error("run_deseq refuses a single-sample group",
             run_deseq(counts[, 1:3], coldata[1:3, , drop = FALSE], "condition", "control",
                       NULL, "treated", "control"),
             "at least 2 samples")

# ---- R/plots.R -------------------------------------------------------------
check("plot_volcano returns a ggplot", inherits(plot_volcano(df, 0.05, 1, "treated", "control"), "ggplot"))
check("plot_ma returns a ggplot", inherits(plot_ma(df, 0.05, 1), "ggplot"))
check("plot_sample_correlation returns a ggplot", inherits(plot_sample_correlation(fit$dds), "ggplot"))
check("plot_pca returns a ggplot", inherits(plot_pca(fit$dds, "condition"), "ggplot"))
check("plot_heatmap returns a ggplot", inherits(plot_heatmap(fit$dds, df, 0.05, 20), "ggplot"))
check("plot_heatmap returns NULL when nothing is significant",
      is.null(plot_heatmap(fit$dds, df, 1e-300, 20)))

# ---- Paired airway example defaults and comparison ------------------------
airway_counts <- read_counts_csv("data/airway_counts.csv.gz")
airway_coldata <- read_coldata_csv("data/airway_coldata.csv")
check("default_adjust_for selects donor for the paired airway example",
      identical(default_adjust_for(airway_coldata, "condition", is_example = TRUE), "donor"))
check("default_adjust_for keeps none for uploaded data even if donor exists",
      identical(default_adjust_for(airway_coldata, "condition", is_example = FALSE), "none"))
check("default_adjust_for returns none when donor is itself the condition column",
      identical(default_adjust_for(airway_coldata, "donor", is_example = TRUE), "none"))

airway_unpaired <- run_deseq(airway_counts, airway_coldata, "condition", "untrt",
                             adjust_for = NULL, numerator = "trt", denominator = "untrt",
                             alpha = 0.05, shrink = TRUE)
airway_paired <- run_deseq(airway_counts, airway_coldata, "condition", "untrt",
                           adjust_for = "donor", numerator = "trt", denominator = "untrt",
                           alpha = 0.05, shrink = TRUE)
sig_unpaired <- sum(!is.na(airway_unpaired$res$padj) & airway_unpaired$res$padj < 0.05)
sig_paired <- sum(!is.na(airway_paired$res$padj) & airway_paired$res$padj < 0.05)
cat(sprintf("  airway padj < 0.05 (DESeq2 %s): ~ condition = %d (tested %d), ~ donor + condition = %d (tested %d), shrink = %s\n",
            as.character(utils::packageVersion("DESeq2")),
            sig_unpaired, airway_unpaired$n_genes_tested,
            sig_paired, airway_paired$n_genes_tested,
            airway_paired$shrunk))
check("airway unpaired run uses ~ condition",
      identical(all.vars(airway_unpaired$design), "condition"))
check("airway paired run uses ~ donor + condition",
      identical(all.vars(airway_paired$design), c("donor", "condition")))
check("adjusting for donor in paired airway data detects more genes at padj < 0.05",
      sig_paired > sig_unpaired && sig_unpaired > 1000 && sig_paired > 2000)

cat("\nall", passed, "checks passed\n")
