# =============================================================================
#  R/plots.R
#  Three ggplot2 plots and the small pieces they share.
#
#  Each function takes plain data in and returns a ggplot object, so they can
#  be tested (and reused) without starting the Shiny app.
# =============================================================================

#' Colours used for "higher in numerator" / "lower in numerator".
STATUS_COLOURS <- c(up = "#b03a2e", down = "#1f618d", ns = "grey75")

#' Variance-stabilise the counts for the PCA and the heatmap.
#'
#' vst() is the usual choice, but it subsamples genes (nsub) to fit its curve
#' and needs a reasonable number of samples. On a small experiment either of
#' those can fail, so we fall back to varianceStabilizingTransformation(), which
#' is the recommendation in the DESeq2 documentation for that case.
stabilise_counts <- function(dds, blind = TRUE) {
  nsub <- min(1000, nrow(dds))
  if (ncol(dds) >= 8 && nrow(dds) > 100) {
    DESeq2::vst(dds, blind = blind, nsub = nsub)
  } else {
    DESeq2::varianceStabilizingTransformation(dds, blind = blind)
  }
}

#' Volcano plot: fold change against significance.
#'
#' A gene is labelled significant when its adjusted p-value is below
#' `padj_cut` and its fold change passes `lfc_cut`.
plot_volcano <- function(df, padj_cut, lfc_cut, numerator, denominator, n_label = 8) {
  d <- df[!is.na(df$padj), , drop = FALSE]
  if (nrow(d) == 0) {
    return(NULL)
  }

  # A p-value of exactly 0 cannot be drawn on a log scale. Use the smallest
  # non-zero p-value divided by 10 as the floor, and say so in the caption.
  smallest <- min(d$padj[d$padj > 0], na.rm = TRUE)
  if (!is.finite(smallest)) smallest <- 1e-300
  d$neg_log10_padj <- -log10(pmax(d$padj, smallest / 10))

  d$status <- "ns"
  significant <- d$padj < padj_cut
  d$status[significant & d$log2FoldChange >= lfc_cut] <- "up"
  d$status[significant & d$log2FoldChange <= -lfc_cut] <- "down"
  d$status <- factor(d$status, levels = c("up", "down", "ns"))

  labels <- d[d$status != "ns", , drop = FALSE]
  labels <- labels[order(labels$padj), , drop = FALSE]
  labels <- utils::head(labels, n_label)

  ggplot2::ggplot(d, ggplot2::aes(x = .data$log2FoldChange, y = .data$neg_log10_padj,
                                  colour = .data$status)) +
    ggplot2::geom_point(size = 1.1, alpha = 0.55) +
    ggplot2::scale_colour_manual(
      values = STATUS_COLOURS,
      labels = c(up = sprintf("Higher in %s", numerator),
                 down = sprintf("Lower in %s", numerator),
                 ns = "Not significant"),
      drop = FALSE
    ) +
    ggplot2::geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed",
                        colour = "grey45", linewidth = 0.4) +
    ggplot2::geom_hline(yintercept = -log10(padj_cut), linetype = "dashed",
                        colour = "grey45", linewidth = 0.4) +
    ggrepel::geom_text_repel(data = labels, ggplot2::aes(label = .data$label),
                             size = 3, max.overlaps = 20, seed = 1,
                             min.segment.length = 0, show.legend = FALSE) +
    ggplot2::labs(
      x = sprintf("log2 fold change (%s / %s)", numerator, denominator),
      y = expression(-log[10]~"(adjusted p-value)"),
      colour = NULL,
      title = sprintf("%s vs %s", numerator, denominator)
    ) +
    ggplot2::theme_bw(base_size = 13) +
    ggplot2::theme(legend.position = "top")
}

#' PCA plot on variance-stabilised counts.
#'
#' vst() is used with blind = TRUE on purpose: the transformation does not look
#' at the groups, so the picture is an honest unsupervised view of the samples.
plot_pca <- function(dds, colour_col, shape_col = NULL, n_top = 500) {
  vsd <- stabilise_counts(dds, blind = TRUE)
  mat <- SummarizedExperiment::assay(vsd)

  # Use the most variable genes: otherwise a few very high-count genes decide
  # the whole projection.
  variances <- apply(mat, 1, stats::var)
  n_top <- min(n_top, nrow(mat))
  top_genes <- order(variances, decreasing = TRUE)[seq_len(n_top)]

  pca <- stats::prcomp(t(mat[top_genes, , drop = FALSE]), center = TRUE, scale. = FALSE)
  pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)

  d <- data.frame(pca$x[, 1:2, drop = FALSE],
                  SummarizedExperiment::colData(vsd),
                  check.names = FALSE)
  d$sample <- rownames(d)

  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$PC1, y = .data$PC2,
                                       colour = .data[[colour_col]]))
  if (!is.null(shape_col) && nzchar(shape_col)) {
    p <- p + ggplot2::aes(shape = .data[[shape_col]])
  }
  p +
    ggplot2::geom_point(size = 3.4) +
    ggplot2::labs(
      x = sprintf("PC1 (%.1f%% of variance)", pct[1]),
      y = sprintf("PC2 (%.1f%% of variance)", pct[2]),
      colour = colour_col, shape = if (is.null(shape_col)) NULL else shape_col,
      title = sprintf("PCA on %d most variable genes (vst counts)", n_top)
    ) +
    ggplot2::theme_bw(base_size = 13) +
    ggplot2::theme(legend.position = "top")
}

#' Heatmap of the most significant genes, drawn with ggplot2.
#'
#' Values are z-scored per gene, so the colours show how far each sample sits
#' from that gene's average across samples. Rows and columns are ordered by
#' hierarchical clustering; no dendrogram is drawn (a limitation, see README).
plot_heatmap <- function(dds, df, padj_cut, n_genes = 30, sample_labels = NULL) {
  significant <- df[!is.na(df$padj) & df$padj < padj_cut, , drop = FALSE]
  if (nrow(significant) == 0) {
    return(NULL)
  }
  genes <- utils::head(significant$gene, n_genes)
  labels <- utils::head(significant$label, n_genes)

  vsd <- stabilise_counts(dds, blind = FALSE)
  mat <- SummarizedExperiment::assay(vsd)[genes, , drop = FALSE]
  rownames(mat) <- make.unique(labels)
  z <- t(scale(t(mat)))
  z[z > 2] <- 2
  z[z < -2] <- -2

  # Cluster to group similar genes and similar samples together. hclust needs
  # at least two rows, which is not guaranteed when only one gene is significant.
  cluster_order <- function(m, margin) {
    if (dim(m)[margin] < 2) return(dimnames(m)[[margin]])
    d <- if (margin == 1) stats::dist(m) else stats::dist(t(m))
    dimnames(m)[[margin]][stats::hclust(d)$order]
  }
  row_order <- cluster_order(z, 1)

  # Sample columns are easier to read as "trt / N61311" than as an SRR id.
  if (!is.null(sample_labels)) {
    # make.unique guards against two samples getting the same label, which
    # would make the factor() below fail.
    colnames(z) <- make.unique(unname(sample_labels[colnames(z)]))
  }
  col_order <- cluster_order(z, 2)

  long <- data.frame(
    gene = rep(rownames(z), times = ncol(z)),
    sample = rep(colnames(z), each = nrow(z)),
    z = as.vector(z),
    stringsAsFactors = FALSE
  )
  long$gene <- factor(long$gene, levels = row_order)
  long$sample <- factor(long$sample, levels = col_order)

  ggplot2::ggplot(long, ggplot2::aes(x = .data$sample, y = .data$gene, fill = .data$z)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
    ggplot2::scale_fill_gradient2(low = "#1f618d", mid = "white", high = "#b03a2e",
                                  midpoint = 0, limits = c(-2, 2),
                                  name = "row z-score") +
    ggplot2::labs(x = NULL, y = NULL,
                  title = sprintf("Top %d genes by adjusted p-value", nrow(z))) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   panel.grid = ggplot2::element_blank())
}

#' MA plot: average normalized expression against log2 fold change.
#'
#' This plot helps reveal mean-dependent fold-change patterns. Genes without
#' an adjusted p-value are retained as grey points when baseMean and LFC exist.
plot_ma <- function(df, padj_cut = 0.05, lfc_cut = 1) {
  d <- df[is.finite(df$baseMean) & df$baseMean > 0 & is.finite(df$log2FoldChange), , drop = FALSE]
  if (nrow(d) == 0) return(NULL)
  d$status <- "ns"
  sig <- !is.na(d$padj) & d$padj < padj_cut
  d$status[sig & d$log2FoldChange >= lfc_cut] <- "up"
  d$status[sig & d$log2FoldChange <= -lfc_cut] <- "down"
  d$status <- factor(d$status, levels = c("up", "down", "ns"))
  ggplot2::ggplot(d, ggplot2::aes(x = .data$baseMean, y = .data$log2FoldChange,
                                  colour = .data$status)) +
    ggplot2::geom_point(alpha = 0.55, size = 1.1) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_colour_manual(values = STATUS_COLOURS, drop = FALSE) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45") +
    ggplot2::labs(x = "Mean normalized count (log10 scale)", y = "log2 fold change",
                  colour = NULL, title = "MA plot") +
    ggplot2::theme_bw(base_size = 13) +
    ggplot2::theme(legend.position = "top")
}

#' Pairwise Pearson correlation of variance-stabilized sample profiles.
plot_sample_correlation <- function(dds) {
  vsd <- stabilise_counts(dds, blind = TRUE)
  mat <- SummarizedExperiment::assay(vsd)
  correlation <- stats::cor(mat, method = "pearson", use = "pairwise.complete.obs")
  long <- as.data.frame(as.table(correlation), stringsAsFactors = FALSE)
  colnames(long) <- c("sample_1", "sample_2", "correlation")
  ggplot2::ggplot(long, ggplot2::aes(x = .data$sample_1, y = .data$sample_2,
                                    fill = .data$correlation)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(low = "#1f618d", mid = "white", high = "#b03a2e",
                                  midpoint = 0, limits = c(-1, 1), name = "Pearson r") +
    ggplot2::labs(x = NULL, y = NULL, title = "Sample correlation (vst counts)") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   panel.grid = ggplot2::element_blank())
}
