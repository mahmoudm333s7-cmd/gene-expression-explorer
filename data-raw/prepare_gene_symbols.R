#!/usr/bin/env Rscript
# =============================================================================
#  data-raw/prepare_gene_symbols.R
#
#  Builds data/airway_gene_symbols.csv.gz: a two-column lookup from Ensembl
#  gene id to HGNC gene symbol, covering only the genes in the airway count
#  matrix. It exists so the plots can label genes as DUSP1 instead of
#  ENSG00000120129; the app works fine without it (uploads simply keep their
#  own ids).
#
#  Source: the HGNC "complete set" download,
#    https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt
#  It is a plain TSV with one row per HGNC-approved gene. We use two columns
#  from it: `ensembl_gene_id` and `symbol`.
#
#  Run from the project root:  Rscript data-raw/prepare_gene_symbols.R
# =============================================================================

hgnc_url <- "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"

tmp <- tempfile(fileext = ".tsv")
utils::download.file(hgnc_url, tmp, quiet = TRUE)

hgnc <- utils::read.delim(tmp, quote = "", stringsAsFactors = FALSE,
                          colClasses = "character", check.names = FALSE)
unlink(tmp)

# One gene can list several Ensembl ids (separated by "|"); keep the first.
ids <- strsplit(hgnc$ensembl_gene_id, "|", fixed = TRUE)
lookup <- data.frame(
  gene_id = trimws(unlist(ids)),
  symbol  = rep(hgnc$symbol, lengths(ids)),
  stringsAsFactors = FALSE
)
lookup <- lookup[!is.na(lookup$gene_id) & lookup$gene_id != "" & !duplicated(lookup$gene_id), ]

# Only the genes that are actually in the count matrix.
counts_ids <- utils::read.csv("data/airway_counts.csv.gz", colClasses = "character")[[1]]
lookup <- lookup[lookup$gene_id %in% counts_ids, ]
lookup <- lookup[order(lookup$gene_id), ]

con <- gzfile("data/airway_gene_symbols.csv.gz", "w")
utils::write.csv(lookup, con, row.names = FALSE)
close(con)

cat("genes in the count matrix:", length(counts_ids), "\n")
cat("genes with an HGNC symbol: ", nrow(lookup), "\n")
cat("wrote data/airway_gene_symbols.csv.gz\n")
