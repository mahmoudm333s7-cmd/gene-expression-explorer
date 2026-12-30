# Gene Expression Explorer

A small R/Shiny app for differential expression analysis with **DESeq2**. Load a
count matrix and a sample sheet, pick the two groups you want to compare, and the
app fits the DESeq2 model and shows the result as a volcano plot, a PCA, a
heatmap and a filterable table you can download as CSV.

![Screenshot of the app: volcano plot of dexamethasone-treated against untreated airway smooth muscle cells](docs/screenshot.png)

*The screenshot is the app running on its bundled example data: airway smooth
muscle cells treated with dexamethasone for 18 hours against untreated cells
(4 donors, 8 samples).*

## What it does

- **DESeq2, not a reimplementation.** The model fit, dispersion shrinkage,
  Wald test and Benjamini-Hochberg correction all come from the Bioconductor
  `DESeq2` package.
- **Volcano plot** with the cut-offs drawn on the plot and the most significant
  genes labelled (ggplot2 + ggrepel).
- **PCA** on variance-stabilised counts, coloured by the grouping column and
  optionally shaped by a covariate such as the donor.
- **Heatmap** of the most significant genes, z-scored per gene, clustered by
  Euclidean distance (ggplot2, no dendrogram).
- **Results table** with per-column filters and a CSV download.
- **Design control:** choose the grouping column, the baseline level, and
  optionally one covariate to adjust for (for example the donor in a paired
  experiment).
- **Fold-change shrinkage** with apeglm when it is installed, otherwise with
  DESeq2's built-in normal prior. The app shows which one ran.

## Quick start

You need R (4.2 or newer) and these packages:

```r
# CRAN
install.packages(c("shiny", "DT", "ggplot2", "ggrepel"))

# Bioconductor
install.packages("BiocManager")
BiocManager::install(c("DESeq2", "apeglm"))   # apeglm is optional
```

Then, from the project root:

```r
shiny::runApp()
```

or from a terminal:

```bash
Rscript -e 'shiny::runApp(".")'
```

The app opens with the example data already analysed under the paired design
`~ donor + condition`, so you can see all four views without preparing
anything. Because the airway experiment measures each of 4 donors under both
untreated and dexamethasone-treated conditions, the app defaults **Adjust for**
to `donor` **for the bundled example only** (uploaded datasets default to `none`
until you choose a pairing or batch column yourself). You can switch **Adjust
for** back to `none` to compare `~ donor + condition` against the unadjusted
`~ condition` model. In CI with Bioconductor `DESeq2` `1.46.0` (16,139 tested
genes, `normal prior` shrinkage), `~ donor + condition` detects **4,081** genes
at `padj < 0.05` versus **2,773** genes with `~ condition`.

## The example data

The bundled data is the Bioconductor **airway** experiment:

> Himes BE, Jiang X, Wagner P, Hu R, Wang Q, Klanderman B, Whitaker RM, Duan Q,
> Lasky-Su J, Nikolos C, Jester W, Johnson M, Panettieri R Jr, Tantisira KG,
> Weiss ST, Lu Q. *RNA-Seq transcriptome profiling identifies CRISPLD2 as a
> glucocorticoid responsive gene that modulates cytokine function in airway
> smooth muscle cells.* PLoS ONE 2014;9(6):e99625.
> PMID [24926665](https://pubmed.ncbi.nlm.nih.gov/24926665/) ·
> GEO [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778)

Four primary human airway smooth muscle cell lines, each treated with 1 µM
dexamethasone or vehicle for 18 hours. Eight samples, 63,677 genes.

The files in `data/` are plain CSV copies of that experiment, written by the
scripts in `data-raw/`:

| File | What it is |
| --- | --- |
| `data/airway_counts.csv.gz` | 63,677 genes × 8 samples, raw read counts |
| `data/airway_coldata.csv` | one row per sample: donor, condition, albuterol, GEO id |
| `data/airway_gene_symbols.csv.gz` | Ensembl id → HGNC symbol, so the plots can say `DUSP1` instead of `ENSG00000120129` |

`data-raw/prepare_airway.R` rebuilds the first two from the `airway` package;
`data-raw/prepare_gene_symbols.R` rebuilds the symbol table from the
[HGNC complete set](https://www.genenames.org/download/statistics-and-files/).
The symbols are a convenience for labelling only. Nothing in the analysis
depends on them.

## Using your own data

Two CSV files.

**Count matrix** - one row per gene, first column is the gene id, then one
column per sample:

```csv
gene_id,ctrl_1,ctrl_2,trt_1,trt_2
ENSG00000152583,679,448,873,408
ENSG00000148175,11206,10450,12033,11020
```

**Sample sheet** - one row per sample, first column is the sample id and must
match the count matrix column names exactly:

```csv
sample_id,condition,donor
ctrl_1,control,A
ctrl_2,control,B
trt_1,treated,A
trt_2,treated,B
```

Rules the app checks for you:

- counts must be **raw integers** - not FPKM, TPM, or already normalised values
- every sample in the matrix must appear in the sample sheet, and vice versa
- the grouping column needs at least two groups with at least two samples each
- duplicated gene ids are dropped with a message in the results

Then choose *Upload my own counts* in the sidebar, pick the two files, choose
the grouping column and the baseline level, and press **Run DESeq2**.

## How the analysis works

The order is the one from the DESeq2 vignette and the Bioconductor RNA-seq
workflow (Love et al.):

1. **Design** - the grouping column becomes a factor and the baseline you chose
   becomes the reference level, so every fold change reads "other group over
   baseline". An optional covariate is added to the formula, e.g. `~ donor +
   condition`. For the bundled paired airway example (4 donors × 2 conditions),
   **Adjust for** defaults to `donor` automatically; for uploaded data it
   defaults to `none`.
2. **Pre-filtering** - genes with fewer than 10 reads in fewer samples than the
   smallest group are dropped. This is a filter on expression, not on the
   result, so it does not bias the p-values.
3. **Size factors** - DESeq2 corrects for sequencing depth, so a sample with
   more reads is not mistaken for a sample with more expression.
4. **Dispersion** - estimated per gene, then shrunk towards a curve fitted
   across all genes.
5. **Test** - Wald test on the chosen contrast, Benjamini-Hochberg adjusted.
6. **Independent filtering** - DESeq2 drops genes with too little signal to
   reach significance at the chosen FDR. Those genes have `padj = NA`.
7. **Shrinkage** (optional, on by default) - log2 fold changes of low-count
   genes are pulled towards zero so the ranking is less noisy. The p-values
   still come from the Wald test.

## Project layout

```
app.R                      the Shiny app: UI and the wiring between inputs and functions
R/data.R                   reading and checking the count matrix and the sample sheet
R/de.R                     run_deseq(): the DESeq2 analysis, and the results data frame
R/plots.R                  volcano, PCA and heatmap as plain ggplot2 functions
data/                      the bundled airway data and the gene-symbol lookup
data-raw/                  the scripts that regenerate data/ from their sources
tests/run-tests.R          base R unit and airway paired-design checks
DEPLOY.md                  how to put the app online
```

## Tests

```bash
Rscript tests/run-tests.R
```

The tests check the file readers, input validation, sample alignment,
confounded-design rejection, covariate defaults (paired airway example vs
uploads), a small simulated DESeq2 fit, the real bundled airway dataset
(`~ donor + condition` vs `~ condition` at `padj < 0.05`), the results table,
pathway exports, and all plots. No test framework to install: it is base R.

## Limitations

- **One contrast at a time.** There is no loop over all pairwise comparisons,
  and no interaction terms beyond a single covariate in the design.
- **No gene-set or pathway analysis.** This app stops at the gene level.
- **Batch correction** is limited to adding one covariate to the design. It is
  not a substitute for proper batch-effect methods.
- **The heatmap has no dendrogram.** Rows and samples are clustered and shown
  in cluster order, but the tree itself is not drawn.
- **The plots are for reading, not for publication.** No figure export at
  journal resolution, no colour-blind-safe palette audit.
- **Only raw counts.** FPKM/TPM input will produce wrong answers; the app
  refuses non-integer values but cannot tell a normalised integer table from a
  raw one.
- **The example data is small.** Eight samples is enough to show the workflow,
  not enough to generalise the biology.
- **Shrinkage method depends on what is installed.** apeglm is the better
  choice and is used when present; otherwise the normal prior runs. The app
  reports which one was used rather than pretending they are the same.

## Publishing

See [DEPLOY.md](DEPLOY.md). Short version: the app is a single-directory Shiny
app, so it deploys to Posit Connect Cloud (free, deploys straight from this
GitHub repo) or to shinyapps.io with `rsconnect::deployApp()`.

## License

MIT - see [LICENSE](LICENSE).

## Additional diagnostics and design validation

The Shiny interface includes an MA plot (mean normalized counts versus log2 fold change) and a sample-correlation heatmap computed from variance-stabilized counts. The Results table tab provides downloads for the canonical GSEA-ready DE table, tested-gene ORA background and significant-gene list. Organism, identifier namespace and genome assembly are user-supplied metadata and are never inferred for uploaded data. These are exploratory diagnostics and do not replace inspection of the experimental design or model assumptions.

Before fitting DESeq2, the app now aligns metadata to the count-matrix columns, checks that the requested condition and contrast levels exist, rejects missing covariate values, and checks the model matrix for full rank and residual degrees of freedom. A batch/donor variable that is perfectly confounded with condition is rejected rather than silently fitted. Paired designs can be represented by adding donor as the adjustment variable (for example, `~ donor + condition`), provided the design is identifiable and has adequate biological replication.


## Pathway-enrichment handoff

In the Results table tab, the app provides downloads for a GSEA-ready TSV (finite signed test statistics), the ORA tested-gene background, and the ORA significant-gene list. The organism, identifier namespace and genome assembly fields in the sidebar are written into the TSV as metadata; replace the unspecified defaults with the correct values before using the export. The ORA background includes genes with a non-missing test p-value, while the significant list applies the selected adjusted-p-value and absolute log2-fold-change thresholds. The exported files can be used by Pathway Enrichment Studio.
