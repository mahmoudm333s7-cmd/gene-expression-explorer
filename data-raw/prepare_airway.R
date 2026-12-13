#!/usr/bin/env Rscript
# =============================================================================
#  data-raw/prepare_airway.R
#
#  Rebuilds the two files in data/ from the Bioconductor "airway" package.
#  Run it from the project root:  Rscript data-raw/prepare_airway.R
#
#  The airway experiment (Himes et al. 2014, PLoS ONE 9(6):e99625,
#  PMID 24926665, GEO GSE52778) treated four primary human airway smooth
#  muscle cell lines with dexamethasone or a control vehicle, 18 hours, and
#  sequenced the RNA. That gives 8 samples: 4 donors x 2 conditions.
#
#  We copy the counts out of the package into plain CSV so the app does not
#  need the airway package installed just to read its example data, and so
#  anybody can open the numbers in Excel and see exactly what goes in.
# =============================================================================

suppressPackageStartupMessages({
  library(airway)
  library(SummarizedExperiment)
})

data("airway", package = "airway")

# ---- count matrix: one row per gene, one column per sample -----------------
counts <- as.data.frame(assay(airway, "counts"))
counts <- cbind(gene_id = rownames(counts), counts)

# ---- sample sheet: one row per sample --------------------------------------
cd <- as.data.frame(colData(airway))

# The count matrix columns are the SRA run ids (SRR...), which are also the
# row names of colData. SampleName is the GEO id (GSM...), so we keep it as a
# separate column instead of using it as the key.
stopifnot(identical(sort(rownames(cd)), sort(colnames(counts)[-1])))

coldata <- data.frame(
  sample_id = rownames(cd),    # SRR... run ids, matching the count columns
  donor     = cd$cell,         # N61311, N052611, N080611, N061011
  condition = cd$dex,          # untrt / trt
  albuterol = cd$albut,        # untrt / trt (not used by the app by default)
  gsm       = cd$SampleName,   # GEO sample accession
  stringsAsFactors = FALSE
)

dir.create("data", showWarnings = FALSE)

write.csv(coldata, "data/airway_coldata.csv", row.names = FALSE)

con <- gzfile("data/airway_counts.csv.gz", "w")
write.csv(counts, con, row.names = FALSE)
close(con)

cat("genes:", nrow(counts), " samples:", ncol(counts) - 1, "\n")
cat("conditions:", paste(names(table(coldata$condition)), table(coldata$condition),
                         sep = "=", collapse = ", "), "\n")
cat("wrote data/airway_counts.csv.gz and data/airway_coldata.csv\n")
