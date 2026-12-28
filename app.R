# =============================================================================
#  Gene Expression Explorer
#  A small Shiny app that runs a differential expression analysis with DESeq2
#  and shows the result as a volcano plot, a PCA, a heatmap and a table.
#
#  Run it with:      shiny::runApp()
#  Input formats:    see README.md ("Using your own data")
#  Publishing it:    see DEPLOY.md
#
#  app.R only wires the inputs to the functions in R/. The analysis lives in
#  R/de.R, the plots in R/plots.R and the file reading in R/data.R.
# =============================================================================

library(shiny)
library(DESeq2)
library(ggplot2)
library(ggrepel)
library(DT)

source("R/data.R")
source("R/de.R")
source("R/plots.R")

DEFAULT_COUNTS  <- "data/airway_counts.csv.gz"
DEFAULT_COLDATA <- "data/airway_coldata.csv"
DEFAULT_SYMBOLS <- "data/airway_gene_symbols.csv.gz"   # optional, for readable gene labels

# ---------------------------------------------------------------------------
# User interface
# ---------------------------------------------------------------------------
ui <- fluidPage(
  tags$head(tags$style(HTML("
    body { background: #f6f7f9; }
    .app-header { background: #1b2a41; color: #fff; padding: 18px 22px;
                  border-radius: 0 0 10px 10px; margin-bottom: 16px; }
    .app-header h1 { font-size: 23px; margin: 0 0 4px 0; }
    .app-header p { margin: 0; color: #c9d3e0; font-size: 14px; }
    .well { background: #fff; border: 1px solid #e3e6ea; box-shadow: none; }
    .stat { display: inline-block; background: #fff; border: 1px solid #e3e6ea;
            border-radius: 8px; padding: 8px 14px; margin: 0 8px 8px 0;
            min-width: 120px; vertical-align: top; }
    .stat b { display: block; font-size: 19px; line-height: 1.25; }
    .stat span { font-size: 12px; color: #667; }
    h4.section { font-size: 12px; text-transform: uppercase; letter-spacing: .05em;
                 color: #5a6b80; margin-top: 18px; }
    .note { color: #5a6b80; font-size: 13px; margin-top: 6px; }
  "))),

  div(class = "app-header",
      h1("Gene Expression Explorer"),
      p("Differential expression with DESeq2: volcano and MA plots, PCA, sample correlation, heatmap and a filterable results table.")),

  sidebarLayout(
    sidebarPanel(
      width = 3,

      h4(class = "section", "1. Data"),
      radioButtons("data_source", NULL,
                   choices = c("Example data (airway, 8 samples)" = "example",
                               "Upload my own counts" = "upload"),
                   selected = "example"),
      conditionalPanel(
        "input.data_source == 'upload'",
        fileInput("counts_file", "Count matrix (CSV)", accept = ".csv"),
        fileInput("coldata_file", "Sample sheet (CSV)", accept = ".csv"),
        helpText("Count matrix: one row per gene, first column = gene id, then one column per sample.",
                 "Sample sheet: first column = sample id (matching the count columns exactly), then the grouping columns.")
      ),

      h4(class = "section", "Downstream enrichment metadata"),
      textInput("organism", "Organism (scientific name)", value = "unspecified"),
      textInput("id_type", "Gene identifier namespace", value = "unspecified"),
      textInput("genome_assembly", "Genome assembly/version", value = "unspecified"),

      h4(class = "section", "2. Design"),
      uiOutput("design_ui"),

      h4(class = "section", "3. Contrast and cut-offs"),
      uiOutput("contrast_ui"),
      numericInput("padj_cut", "Adjusted p-value (FDR) cut-off",
                   value = 0.05, min = 0.001, max = 0.5, step = 0.005),
      numericInput("lfc_cut", "Minimum |log2 fold change|",
                   value = 1, min = 0, max = 10, step = 0.5),
      checkboxInput("shrink", "Shrink fold changes", value = TRUE),
      h4(class = "section", "4. Enrichment handoff metadata"),
      textInput("organism", "Organism", value = "unspecified"),
      textInput("id_type", "Gene ID type", value = "unspecified"),
      textInput("genome_assembly", "Genome assembly", value = "unspecified"),
      actionButton("run", "Run DESeq2", class = "btn-primary"),
      helpText("DESeq2 runs only when you press the button, so changing a cut-off or a plot setting does not repeat the model fit.")
    ),

    mainPanel(
      width = 9,
      htmlOutput("summary"),
      tabsetPanel(
        tabPanel("Volcano",
                 plotOutput("volcano", height = "520px"),
                 htmlOutput("volcano_note")),
        tabPanel("MA plot", plotOutput("ma", height = "520px")),
        tabPanel("PCA",
                 plotOutput("pca", height = "520px"),
                 htmlOutput("pca_note")),
        tabPanel("Sample correlation", plotOutput("correlation", height = "520px")),
        tabPanel("Heatmap",
                 plotOutput("heatmap", height = "620px"),
                 htmlOutput("heatmap_note")),
        tabPanel("Results table",
                 div(style = "margin: 10px 0;",
                     downloadButton("download", "Download results as CSV"),
                     downloadButton("download_pathway", "Download GSEA-ready TSV"),
                     downloadButton("download_ora_background", "Download ORA background"),
                     downloadButton("download_ora_significant", "Download ORA significant genes")),
                 DTOutput("table")),
        tabPanel("Methods and limits", htmlOutput("methods"))
      )
    )
  )
)

# ---------------------------------------------------------------------------
# Server
# ---------------------------------------------------------------------------
server <- function(input, output, session) {

  # ---- 1. read the input files -------------------------------------------
  # Reading is separated from analysis: the plots and the table all use this
  # one bundle, and a broken file produces a readable message instead of a
  # stack trace.
  data_bundle <- reactive({
    if (identical(input$data_source, "example")) {
      list(counts  = read_counts_csv(DEFAULT_COUNTS),
           coldata = read_coldata_csv(DEFAULT_COLDATA),
           symbols = read_gene_symbols(DEFAULT_SYMBOLS),
           label   = "airway example data (Bioconductor)")
    } else {
      req(input$counts_file, input$coldata_file)
      counts  <- read_counts_csv(input$counts_file$datapath)
      coldata <- read_coldata_csv(input$coldata_file$datapath)
      problems <- check_inputs(counts, coldata)
      if (length(problems) > 0) {
        stop(paste(problems, collapse = " "))
      }
      # Uploads keep their own gene ids: no symbol lookup is bundled for them.
      list(counts = counts, coldata = coldata, symbols = NULL,
           label = input$counts_file$name)
    }
  })

  safe_data <- reactive({
    tryCatch(data_bundle(), error = function(e) e)
  })

  # ---- 2. the sidebar choices, built from the sample sheet ---------------
  output$design_ui <- renderUI({
    d <- safe_data()
    if (inherits(d, "error")) return(helpText(conditionMessage(d)))

    cols <- colnames(d$coldata)
    default <- if ("condition" %in% cols) "condition" else cols[1]
    chosen <- if (is.null(input$condition_col) || !input$condition_col %in% cols) default else input$condition_col
    levels_now <- sort(unique(as.character(d$coldata[[chosen]])))

    # Pick the level that looks like a control as the baseline; if none of the
    # names look familiar, keep the first level alphabetically.
    control_like <- grep("^(untrt|untreated|control|ctrl|wt|wildtype|vehicle|mock|normal|healthy)$",
                         levels_now, ignore.case = TRUE, value = TRUE)
    ref_default <- if (length(control_like) > 0) control_like[1] else levels_now[1]
    if (!is.null(input$reference_level) && input$reference_level %in% levels_now) {
      ref_default <- input$reference_level
    }

    tagList(
      selectInput("condition_col", "Column with the groups to compare",
                  choices = cols, selected = chosen),
      selectInput("reference_level", "Reference level (baseline)",
                  choices = levels_now, selected = ref_default),
      selectInput("adjust_for", "Adjust for (optional)",
                  choices = c("none", setdiff(cols, chosen)), selected = "none"),
      if (length(levels_now) < 2)
        helpText("This column has one value only, so it cannot be compared.")
    )
  })

  group_levels <- reactive({
    d <- safe_data()
    req(!inherits(d, "error"))
    col <- input$condition_col
    req(!is.null(col), col %in% colnames(d$coldata))
    sort(unique(as.character(d$coldata[[col]])))
  })

  output$contrast_ui <- renderUI({
    lv <- group_levels()
    if (length(lv) < 2) return(helpText("Pick a column with at least two groups."))

    # The baseline chosen above is the denominator, so the fold change always
    # reads "the other group over the baseline".
    denominator <- if (!is.null(input$reference_level) && input$reference_level %in% lv) input$reference_level else lv[1]
    others <- setdiff(lv, denominator)
    numerator <- if (!is.null(input$numerator) && input$numerator %in% others) input$numerator else others[1]

    tagList(
      selectInput("numerator", "Numerator (the group of interest)",
                  choices = others, selected = numerator),
      selectInput("denominator", "Denominator (the baseline)",
                  choices = lv, selected = denominator)
    )
  })

  # ---- 3. run DESeq2 when the button is pressed (and once at start-up) ----
  trigger <- reactiveVal(0L)
  observeEvent(input$run, trigger(trigger() + 1L))

  # Run the example analysis once, as soon as the sidebar has finished building
  # its choices, so the page opens with a picture instead of an empty tab.
  observe({
    if (trigger() == 0 && !is.null(input$condition_col) && !is.null(input$denominator)) {
      trigger(1L)
    }
  })

  analysis <- eventReactive(trigger(), {
    d <- safe_data()
    if (inherits(d, "error")) stop(conditionMessage(d))
    req(input$condition_col, input$numerator, input$denominator)

    if (identical(input$numerator, input$denominator)) {
      stop("The numerator and the denominator must be two different groups.")
    }
    adjust <- if (is.null(input$adjust_for) || identical(input$adjust_for, "none")) NULL else input$adjust_for

    withProgress(message = "Running DESeq2", value = 0, {
      setProgress(0.2, detail = "Fitting the model (size factors, dispersions, Wald test)")
      fit <- run_deseq(
        counts = d$counts, coldata = d$coldata,
        condition_col = input$condition_col,
        reference_level = input$reference_level,
        adjust_for = adjust,
        numerator = input$numerator, denominator = input$denominator,
        alpha = input$padj_cut, shrink = isTRUE(input$shrink)
      )
      setProgress(0.95, detail = "Done")
      fit
    })
  })

  safe_analysis <- reactive({
    tryCatch(analysis(), error = function(e) {
      msg <- conditionMessage(e)
      if (!nzchar(msg)) msg <- "The analysis has not run yet."
      simpleError(msg)
    })
  })

  results_df <- reactive({
    a <- safe_analysis()
    if (inherits(a, "error")) return(NULL)
    d <- safe_data()
    symbols <- if (inherits(d, "error")) NULL else d$symbols
    results_dataframe(a$res, input$padj_cut, input$lfc_cut, symbols = symbols)
  })

  counts_by_status <- reactive({
    df <- results_df()
    if (is.null(df)) return(NULL)
    list(up = sum(df$status == "up"), down = sum(df$status == "down"),
         tested = nrow(df))
  })

  # ---- 4. outputs --------------------------------------------------------
  output$summary <- renderUI({
    a <- safe_analysis()
    if (inherits(a, "error")) {
      return(div(class = "alert alert-warning", conditionMessage(a)))
    }
    s <- counts_by_status()
    tagList(
      div(class = "stat", tags$b(s$up), tags$span(sprintf("higher in %s", a$contrast["numerator"]))),
      div(class = "stat", tags$b(s$down), tags$span(sprintf("lower in %s", a$contrast["numerator"]))),
      div(class = "stat", tags$b(s$tested), tags$span("genes tested")),
      div(class = "stat", tags$b(a$n_genes_filtered), tags$span("low-count genes removed")),
      div(class = "stat", tags$b(a$shrunk), tags$span("fold-change shrinkage"))
    )
  })

  output$volcano <- renderPlot({
    a <- safe_analysis()
    if (inherits(a, "error")) return(NULL)
    plot_volcano(results_df(), input$padj_cut, input$lfc_cut,
                 numerator = a$contrast["numerator"], denominator = a$contrast["denominator"])
  }, res = 105)

  output$volcano_note <- renderUI({
    a <- safe_analysis()
    if (inherits(a, "error")) return(NULL)
    div(class = "note", sprintf(
      "Dashed lines mark the cut-offs: adjusted p-value < %s and |log2 fold change| >= %s. The 8 significant genes with the smallest adjusted p-values are labelled. Points with no adjusted p-value (DESeq2's independent filtering) are not drawn.",
      input$padj_cut, input$lfc_cut))
  })

  output$ma <- renderPlot({
    a <- safe_analysis()
    if (inherits(a, "error")) return(NULL)
    plot_ma(results_df(), input$padj_cut, input$lfc_cut)
  }, res = 105)

  output$correlation <- renderPlot({
    a <- safe_analysis()
    if (inherits(a, "error")) return(NULL)
    plot_sample_correlation(a$dds)
  }, res = 105)

  output$pca <- renderPlot({
    a <- safe_analysis()
    if (inherits(a, "error")) return(NULL)
    shape_col <- if (!is.null(input$adjust_for) && input$adjust_for != "none") input$adjust_for else NULL
    plot_pca(a$dds, colour_col = input$condition_col, shape_col = shape_col)
  }, res = 105)

  output$pca_note <- renderUI({
    div(class = "note",
        "Variance-stabilised counts (vst, blind = TRUE), 500 most variable genes, samples coloured by the grouping column",
        if (!is.null(input$adjust_for) && input$adjust_for != "none")
          sprintf(" and shaped by '%s'.", input$adjust_for) else ".")
  })

  output$heatmap <- renderPlot({
    a <- safe_analysis()
    if (inherits(a, "error")) return(NULL)
    cd <- SummarizedExperiment::colData(a$dds)
    covariate <- if (!is.null(input$adjust_for) && input$adjust_for != "none") input$adjust_for else NULL
    sample_labels <- if (is.null(covariate)) {
      # group plus a running number, so two samples in the same group are still
      # distinguishable on the axis
      group <- as.character(cd[[input$condition_col]])
      stats::setNames(paste(group, stats::ave(seq_along(group), group, FUN = seq_along)),
                      rownames(cd))
    } else {
      stats::setNames(paste(cd[[input$condition_col]], cd[[covariate]], sep = " / "), rownames(cd))
    }
    p <- plot_heatmap(a$dds, results_df(), input$padj_cut, n_genes = 30,
                      sample_labels = sample_labels)
    if (is.null(p)) {
      plot.new()
      text(0.5, 0.5, "No gene passes the adjusted p-value cut-off, so there is nothing to draw.", cex = 1.1)
    } else {
      p
    }
  }, res = 105)

  output$heatmap_note <- renderUI({
    div(class = "note",
        "The 30 genes with the smallest adjusted p-values, vst counts z-scored per gene and capped at +/-2. Rows and samples are ordered by hierarchical clustering (Euclidean distance); no dendrogram is drawn. Sample columns are labelled with the group, and with the covariate when one is used.")
  })

  output$table <- renderDT({
    df <- results_df()
    if (is.null(df)) return(NULL)
    # `label` and `status` are helpers for the plots, not results, so the table
    # shows only the columns a reader cares about.
    show <- setdiff(colnames(df), c("label", "status"))
    datatable(
      df[, show, drop = FALSE],
      rownames = FALSE,
      filter = "top",
      options = list(pageLength = 15, scrollX = TRUE,
                     columnDefs = list(list(className = "dt-right", targets = seq_len(ncol(df[, show, drop = FALSE]) - 1)))),
      caption = "One row per gene. padj is the Benjamini-Hochberg adjusted p-value; NA means the gene was filtered out."
    ) |>
      formatSignif(columns = c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"), digits = 3)
  })

  output$download <- downloadHandler(
    filename = function() sprintf("deseq2_%s_vs_%s.csv", input$numerator, input$denominator),
    content = function(file) utils::write.csv(results_df(), file, row.names = FALSE)
  )


  output$download_pathway <- downloadHandler(
    filename = function() sprintf("pathway_handoff_%s_vs_%s.tsv", input$numerator, input$denominator),
    content = function(file) {
      df <- results_df()
      req(!is.null(df))
      export <- pathway_export_table(df, input$organism, input$id_type, input$genome_assembly)
      utils::write.table(export, file, sep = "\t", row.names = FALSE, quote = FALSE)
    }
  )

  output$download_ora_background <- downloadHandler(
    filename = function() sprintf("ora_background_%s_vs_%s.txt", input$numerator, input$denominator),
    content = function(file) {
      df <- results_df()
      req(!is.null(df))
      lists <- ora_gene_lists(df, input$padj_cut, input$lfc_cut)
      writeLines(lists$background, file)
    }
  )

  output$download_ora_significant <- downloadHandler(
    filename = function() sprintf("ora_significant_%s_vs_%s.txt", input$numerator, input$denominator),
    content = function(file) {
      df <- results_df()
      req(!is.null(df))
      lists <- ora_gene_lists(df, input$padj_cut, input$lfc_cut)
      writeLines(lists$significant, file)
    }
  )

  pathway_table <- reactive({
    df <- results_df()
    req(!is.null(df))
    pathway_export_table(df, input$organism, input$id_type, input$genome_assembly)
  })

  ora_lists <- reactive({
    df <- results_df()
    req(!is.null(df))
    ora_gene_lists(df, input$padj_cut, input$lfc_cut)
  })

  output$download_pathway_table <- downloadHandler(
    filename = function() "differential_expression_pathway_handoff.tsv",
    content = function(file) utils::write.table(pathway_table(), file, sep = "\t",
                                                 quote = FALSE, row.names = FALSE)
  )

  output$download_gsea_ranked <- downloadHandler(
    filename = function() "gsea_ranked_genes.tsv",
    content = function(file) utils::write.table(pathway_table()[, c("gene_id", "stat")],
                                                 file, sep = "\t", quote = FALSE,
                                                 row.names = FALSE)
  )

  output$download_ora_background <- downloadHandler(
    filename = function() "ora_tested_gene_universe.txt",
    content = function(file) writeLines(ora_lists()$background, file)
  )

  output$download_ora_significant <- downloadHandler(
    filename = function() "ora_significant_genes.txt",
    content = function(file) writeLines(ora_lists()$significant, file)
  )

  output$methods <- renderUI({
    a <- safe_analysis()
    design_text <- if (inherits(a, "error")) "not run yet" else paste(deparse(a$design), collapse = " ")
    d <- safe_data()
    label <- if (inherits(d, "error")) "unknown" else d$label
    HTML(sprintf("
      <h4>What this app does</h4>
      <p>It fits one DESeq2 model to a count matrix and shows the result. Nothing is precomputed:
      every press of <em>Run DESeq2</em> re-reads the counts and refits the model.</p>
      <h4>The steps, in order</h4>
      <ol>
        <li>DESeq2 estimates size factors, so samples with more reads are not mistaken for samples with more expression.</li>
        <li>Genes with fewer than 10 reads in fewer samples than the smallest group are dropped before fitting (pre-filtering).</li>
        <li>Dispersion is estimated per gene, then shrunk towards a trend fitted across all genes.</li>
        <li>The contrast is tested with a Wald test and the p-values are adjusted with Benjamini-Hochberg.</li>
        <li>Independent filtering (DESeq2's default) removes genes with too little counts to reach significance at the chosen FDR.</li>
      </ol>
      <h4>This run</h4>
      <p>Data: <b>%s</b><br>Design: <code>%s</code><br>Contrast: %s vs %s<br>
      FDR used for filtering: %s<br>Fold-change shrinkage: %s</p>
      <h4>What it does not do</h4>
      <ul>
        <li>No batch correction beyond adding one covariate to the design; confounded or rank-deficient designs are rejected.</li>
        <li>One contrast at a time; there is no loop over all pairwise comparisons.</li>
        <li>No gene-set enrichment, no pathway analysis, no isoform-level analysis.</li>
        <li>The heatmap has no dendrogram, and the plots are for reading, not for publication.</li>
        <li>Counts must be raw integers; FPKM/TPM or already-normalised values will give wrong answers.</li>
      </ul>
      <h4>Example data</h4>
      <p>Himes BE et al. RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid
      responsive gene that modulates cytokine function in airway smooth muscle cells.
      <em>PLoS ONE</em> 2014;9(6):e99625. PMID 24926665. GEO GSE52778.
      Four airway smooth muscle cell lines, each treated with dexamethasone or vehicle for 18 hours.</p>
    ", label, design_text,
       a$contrast["numerator"], a$contrast["denominator"],
       if (inherits(a, "error")) "-" else a$alpha,
       if (inherits(a, "error")) "-" else a$shrunk))
  })
}

shinyApp(ui, server)
