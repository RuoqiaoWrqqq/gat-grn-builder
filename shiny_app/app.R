# =======================================================
# GRN Analysis Dashboard
# Input DE genes in-app, select Reactome categories,
# query Harmonizome API, explore results.
# Run: shiny::runApp("shiny_app/")
# =======================================================

library(shiny)
library(shinydashboard)
library(ggplot2)
library(dplyr)
library(DT)
library(visNetwork)
library(igraph)
library(UpSetR)
library(jsonlite)

# ── Startup: load static assets once ────────────────────
REACTOME_DIR <- file.path("..", "data", "reactome")
GMT_FILE     <- file.path(REACTOME_DIR, "Reactome_human.gmt")

# Parse GMT → named list of gene vectors
parse_gmt <- function(path) {
  lines <- readLines(path, warn = FALSE)
  res   <- list()
  for (ln in lines) {
    parts <- strsplit(ln, "\t")[[1]]
    if (length(parts) >= 3) res[[parts[1]]] <- parts[3:length(parts)]
  }
  res
}

message("Loading GMT file…")
GMT_DATA <- parse_gmt(GMT_FILE)

# Build pathway → category map from hierarchy + BioBERT predictions
input_hier <- read.csv(file.path(REACTOME_DIR, "Reactome_pathway_hierarchy_input.csv"),
                       stringsAsFactors = FALSE)
pred_hier  <- read.csv(file.path(REACTOME_DIR, "Reactome_Pathway_Filled_BioBERT.csv"),
                       stringsAsFactors = FALSE)
pred_hier$top_level_pathway_name <- pred_hier$predicted_top_level_pathway_name

known_hier <- input_hier[!is.na(input_hier$top_level_pathway_name),
                         c("pathway_name", "top_level_pathway_name")]
unk_hier   <- pred_hier[, c("pathway_name", "top_level_pathway_name")]
PATHWAY_HIER <- rbind(known_hier, unk_hier) %>%
  distinct(pathway_name, .keep_all = TRUE)

# Species-level pathways (HIV)
SPECIES_DF <- read.csv(file.path(REACTOME_DIR, "Reactome_species.csv"),
                       stringsAsFactors = FALSE)

# Category list with pathway counts (for checkboxes)
CATEGORY_COUNTS <- PATHWAY_HIER %>%
  group_by(top_level_pathway_name) %>%
  summarise(n = n(), .groups = "drop") %>%
  arrange(desc(n))

CATEGORIES_ALL <- CATEGORY_COUNTS$top_level_pathway_name
DEFAULT_CATS   <- c("Signal Transduction", "Metabolism", "Immune System", "Hemostasis")

# Category descriptions shown in the UI
CATEGORY_DESCRIPTIONS <- c(
  "Signal Transduction"            = "MAPK, PI3K/AKT, Wnt, Notch, RTK, GPCR signalling cascades",
  "Metabolism"                     = "Lipid, carbohydrate, amino acid, nucleotide metabolism",
  "Immune System"                  = "Innate/adaptive immunity, cytokine signalling, complement",
  "Hemostasis"                     = "Platelet activation, coagulation, fibrinolysis",
  "Disease"                        = "Cancer pathways, infection, metabolic disease",
  "Cell Cycle"                     = "G1/S/G2/M checkpoints, mitosis, meiosis",
  "Gene expression (Transcription)"= "RNA Pol II/I/III, transcription factors, chromatin remodelling",
  "Neuronal System"                = "Neurotransmission, synaptic signalling",
  "Programmed Cell Death"          = "Apoptosis, necroptosis, pyroptosis",
  "DNA Repair"                     = "Base excision, NER, mismatch repair, DSB",
  "Metabolism of proteins"         = "Translation, folding, ubiquitin-proteasome",
  "Transport of small molecules"   = "SLC transporters, ABC transporters, ion channels",
  "Cellular responses to stimuli"  = "Stress response, cellular senescence, hypoxia",
  "Developmental Biology"          = "Morphogenesis, differentiation, Hedgehog/BMP/FGF"
)

# ── Harmonizome helper ────────────────────────────────────
query_harmonizome <- function(disease, dataset = "CTD+Gene-Disease+Associations") {
  url  <- paste0("https://maayanlab.cloud/Harmonizome/api/1.0/gene_set/",
                 URLencode(disease, reserved = TRUE), "/", dataset)
  tryCatch({
    data <- jsonlite::fromJSON(url, simplifyVector = TRUE)
    list(
      genes   = data$associations$gene$symbol,
      url     = url,
      n       = length(data$associations$gene$symbol),
      success = TRUE
    )
  }, error = function(e) {
    list(genes = character(0), url = url, n = 0, success = FALSE,
         error = conditionMessage(e))
  })
}

# ── UI ───────────────────────────────────────────────────
sidebar <- dashboardSidebar(
  width = 310,
  sidebarMenu(
    menuItem("Overview",         tabName = "overview",  icon = icon("chart-bar")),
    menuItem("Pathway Explorer", tabName = "pathways",  icon = icon("project-diagram")),
    menuItem("Gene Table",       tabName = "genes",     icon = icon("dna")),
    menuItem("Network",          tabName = "network",   icon = icon("circle-nodes"))
  ),
  tags$div(style = "padding: 10px 15px 0;",

    # ── Step 1: DE Genes ──────────────────────────────
    tags$h4(icon("vial"), " Step 1 — DE Genes"),
    radioButtons("de_input_mode", NULL,
                 choices  = c("Paste gene list" = "paste", "Upload file" = "file"),
                 selected = "paste", inline = TRUE),
    conditionalPanel("input.de_input_mode == 'paste'",
      textAreaInput("de_genes_text",
                    label       = NULL,
                    placeholder = "One gene symbol per line\ne.g.\nPF4\nGP1BB\nNRGN\n…",
                    rows        = 7)
    ),
    conditionalPanel("input.de_input_mode == 'file'",
      fileInput("de_genes_file", NULL,
                accept = c(".txt", ".csv"),
                placeholder = "Upload .txt or .csv")
    ),

    tags$hr(),

    # ── Step 2: Reactome categories ───────────────────
    tags$h4(icon("project-diagram"), " Step 2 — Reactome Categories"),
    tags$p(style = "font-size:11px; color:#aaa; margin-bottom:4px;",
           "GMT: Reactome_human.gmt · BioBERT annotations"),

    # 2a: top-level category checkboxes
    tags$p(style = "font-size:11px; color:#ddd; margin:4px 0 2px;",
           tags$b("① Select top-level categories:")),
    fluidRow(
      column(6, actionButton("cat_select_all",  "All",   class = "btn-xs btn-default", style = "width:100%")),
      column(6, actionButton("cat_select_none", "Clear", class = "btn-xs btn-default", style = "width:100%"))
    ),
    tags$div(style = "margin-top:4px; max-height:260px; overflow-y:auto;",
      checkboxGroupInput(
        "selected_cats", NULL,
        choiceNames = lapply(CATEGORIES_ALL, function(cat) {
          n   <- CATEGORY_COUNTS$n[CATEGORY_COUNTS$top_level_pathway_name == cat]
          tip <- CATEGORY_DESCRIPTIONS[cat][[1]]
          tags$span(
            tags$b(cat),
            tags$span(style = "color:#aaa; font-size:11px;", paste0(" (", n, ")")),
            if (!is.null(tip))
              tags$div(style = "color:#bbb; font-size:10px; line-height:1.2;", tip)
          )
        }),
        choiceValues = CATEGORIES_ALL,
        selected     = DEFAULT_CATS
      )
    ),

    # 2b: pathway-level sub-selection (dynamic, per selected categories)
    tags$p(style = "font-size:11px; color:#ddd; margin:8px 0 2px;",
           tags$b("② Fine-tune pathways within each category:")),
    tags$p(style = "font-size:10px; color:#888; margin-bottom:3px;",
           "All pathways pre-selected; remove any you don't need."),
    uiOutput("pathway_subselect_ui"),

    tags$hr(),

    # ── Step 3: Harmonizome ───────────────────────────
    tags$h4(icon("database"), " Step 3 — Harmonizome API"),
    tags$p(style = "font-size:11px; color:#aaa; margin-bottom:4px;",
           "Dataset: CTD Gene-Disease Associations · maayanlab.cloud"),

    # Dynamic disease list
    uiOutput("disease_list_ui"),

    # Add new disease
    fluidRow(
      column(8,
        textInput("new_disease_input", NULL,
                  placeholder = "e.g. HIV, Diabetes, Cancer…")
      ),
      column(4,
        actionButton("add_disease_btn", "Add",
                     class = "btn-info btn-sm",
                     style = "margin-top:1px; width:100%;")
      )
    ),

    tags$hr(),

    # ── Run ───────────────────────────────────────────
    actionButton("run_btn", "  Run Analysis",
                 icon  = icon("play"),
                 class = "btn-success",
                 style = "width:100%; font-size:15px; margin-bottom:10px;"),
    uiOutput("run_status")
  )   # end tags$div
)     # end dashboardSidebar

body <- dashboardBody(
  tabItems(

    # ── Overview ────────────────────────────────────
    tabItem(tabName = "overview",
      uiOutput("overview_boxes"),
      fluidRow(
        box(title = "DE Gene Overlap per Reactome Category",
            status = "primary", solidHeader = TRUE, width = 6,
            plotOutput("bar_de_overlap", height = "320px")),
        box(title = "Gene Set Overlap (UpSetR)",
            status = "primary", solidHeader = TRUE, width = 6,
            plotOutput("upset_plot", height = "320px"))
      ),
      fluidRow(
        box(title = "Category Summary",
            status = "info", solidHeader = TRUE, width = 12,
            DTOutput("cat_summary_table"))
      )
    ),

    # ── Pathway Explorer ────────────────────────────
    tabItem(tabName = "pathways",
      fluidRow(
        column(4, selectInput("pw_cat_filter", "Filter by category:",
                              choices = NULL, multiple = FALSE)),
        column(4, sliderInput("pw_de_min", "Min DE overlap:",
                              min = 0, max = 20, value = 0, step = 1)),
        column(4, selectInput("pw_rows", "Rows/page:",
                              choices = c(25, 50, 100, 200), selected = 50))
      ),
      fluidRow(
        box(title = "Pathways", status = "primary", solidHeader = TRUE, width = 12,
            DTOutput("pathway_table"))
      ),
      fluidRow(
        box(title = "DE Genes in Selected Pathway(s)",
            status = "info", solidHeader = TRUE, width = 12,
            uiOutput("selected_pw_genes"))
      )
    ),

    # ── Gene Table ──────────────────────────────────
    tabItem(tabName = "genes",
      fluidRow(
        column(12,
          checkboxGroupInput("gene_src", "Show genes from:",
            choices  = c("DE genes" = "DE", "Reactome" = "Reactome", "Harmonizome" = "Harmonizome"),
            selected = c("DE", "Reactome", "Harmonizome"), inline = TRUE)
        )
      ),
      fluidRow(
        valueBoxOutput("vbox_total",  width = 4),
        valueBoxOutput("vbox_de",     width = 4),
        valueBoxOutput("vbox_triple", width = 4)
      ),
      fluidRow(
        box(title = "Gene List", status = "primary", solidHeader = TRUE, width = 12,
            DTOutput("gene_table"))
      )
    ),

    # ── Network ─────────────────────────────────────
    tabItem(tabName = "network",
      fluidRow(
        column(4,
          selectInput("net_cat", "Pathway category:",
                      choices = NULL, multiple = FALSE)
        ),
        column(5,
          checkboxGroupInput("net_gene_src", "Show gene sources:",
            choices  = c("DE genes" = "de",
                         "Reactome pathway genes" = "reactome",
                         "Harmonizome genes" = "harmonizome"),
            selected = c("de", "reactome", "harmonizome"),
            inline   = TRUE)
        ),
        column(3,
          actionButton("net_redraw", "Draw Network",
                       icon  = icon("circle-nodes"),
                       class = "btn-primary",
                       style = "margin-top:25px; width:100%;")
        )
      ),
      fluidRow(
        tags$div(style = "padding: 4px 15px; font-size:12px; color:#888;",
          "Node colours: ",
          tags$span(style="color:tomato; font-weight:bold;",   "▢ Pathway  "),
          tags$span(style="color:#e74c3c; font-weight:bold;",  "● DE gene  "),
          tags$span(style="color:#6baed6; font-weight:bold;",  "● Reactome only  "),
          tags$span(style="color:#74c476; font-weight:bold;",  "● Harmonizome only  "),
          tags$span(style="color:#fd8d3c; font-weight:bold;",  "● DE + Harmonizome  "),
          tags$span(style="color:#9e1010; font-weight:bold;",  "● DE + Reactome  "),
          tags$span(style="color:#8856a7; font-weight:bold;",  "● All three sources")
        )
      ),
      fluidRow(
        valueBoxOutput("vbox_net_nodes", width = 4),
        valueBoxOutput("vbox_net_edges", width = 4),
        valueBoxOutput("vbox_net_pw",    width = 4)
      ),
      fluidRow(
        box(
          title = "GRN Network",
          status = "primary", solidHeader = TRUE, width = 12,
          visNetworkOutput("grn_network", height = "720px"),
          tags$hr(style = "margin: 8px 0;"),
          fluidRow(
            column(12,
              tags$span(style = "font-size:12px; color:#888; margin-right:10px;",
                        "Download network as:"),
              downloadButton("dl_edges_csv", "Edges CSV",
                             class = "btn-sm btn-default")
            )
          )
        )
      )
    )
  )
)

ui <- dashboardPage(
  dashboardHeader(title = "GRN Agent Dashboard"),
  sidebar,
  body,
  skin = "purple"
)

# ── Server ────────────────────────────────────────────────
server <- function(input, output, session) {

  # ── State ─────────────────────────────────────────────
  rv <- reactiveValues(
    r        = NULL,
    status   = "idle",
    diseases = "Atherosclerosis"   # list of Harmonizome disease queries
  )

  # ── Select-all / clear category buttons ───────────────
  observeEvent(input$cat_select_all,
    updateCheckboxGroupInput(session, "selected_cats", selected = CATEGORIES_ALL))
  observeEvent(input$cat_select_none,
    updateCheckboxGroupInput(session, "selected_cats", selected = character(0)))

  # ── Step 2b: per-category pathway sub-selection ───────
  output$pathway_subselect_ui <- renderUI({
    cats <- input$selected_cats
    if (is.null(cats) || length(cats) == 0)
      return(tags$p(style="color:#888;font-size:11px;", "No category selected."))

    lapply(cats, function(cat) {
      pws <- sort(PATHWAY_HIER$pathway_name[PATHWAY_HIER$top_level_pathway_name == cat])
      input_id <- paste0("pw_sub_", gsub("[^A-Za-z0-9]", "_", cat))
      tags$div(
        style = "margin-bottom:6px;",
        tags$details(
          tags$summary(
            style = "font-size:11px; color:#ccc; cursor:pointer;",
            tags$b(cat), tags$span(style="color:#888;", paste0(" (", length(pws), " pathways)"))
          ),
          tags$div(
            style = "margin-top:4px;",
            fluidRow(
              column(6,
                actionButton(paste0("pw_sub_all_",  gsub("[^A-Za-z0-9]","_",cat)),
                             "All",   class="btn-xs btn-default", style="width:100%")),
              column(6,
                actionButton(paste0("pw_sub_none_", gsub("[^A-Za-z0-9]","_",cat)),
                             "Clear", class="btn-xs btn-default", style="width:100%"))
            ),
            selectizeInput(
              inputId  = input_id,
              label    = NULL,
              choices  = pws,
              selected = pws,
              multiple = TRUE,
              options  = list(
                placeholder  = "Type to search pathways…",
                plugins      = list("remove_button"),
                maxOptions   = 500
              )
            )
          )
        )
      )
    })
  })

  # All/Clear buttons for each category's pathway sub-select
  observe({
    lapply(CATEGORIES_ALL, function(cat) {
      safe  <- gsub("[^A-Za-z0-9]", "_", cat)
      input_id <- paste0("pw_sub_", safe)
      pws      <- sort(PATHWAY_HIER$pathway_name[PATHWAY_HIER$top_level_pathway_name == cat])
      observeEvent(input[[paste0("pw_sub_all_",  safe)]],
        updateSelectizeInput(session, input_id, selected = pws), ignoreInit = TRUE)
      observeEvent(input[[paste0("pw_sub_none_", safe)]],
        updateSelectizeInput(session, input_id, selected = character(0)), ignoreInit = TRUE)
    })
  })

  # ── Step 3: Harmonizome disease list ──────────────────
  output$disease_list_ui <- renderUI({
    diseases <- rv$diseases
    if (length(diseases) == 0)
      return(tags$p(style="color:#888;font-size:11px;", "No diseases added."))

    tags$div(
      style = "margin-bottom:6px;",
      lapply(seq_along(diseases), function(i) {
        d <- diseases[i]
        fluidRow(
          style = "margin:2px 0;",
          column(8,
            tags$div(style="padding:3px 6px; background:#3a3a3a; border-radius:4px; font-size:12px;",
                     icon("circle", style="color:#74c476; font-size:9px;"), " ", d)
          ),
          column(4,
            actionButton(paste0("rm_disease_", i), "✕",
                         class = "btn-xs btn-danger",
                         style = "width:100%; padding:2px;")
          )
        )
      })
    )
  })

  observeEvent(input$add_disease_btn, {
    d <- trimws(input$new_disease_input)
    if (nchar(d) > 0 && !d %in% rv$diseases) {
      rv$diseases <- c(rv$diseases, d)
      updateTextInput(session, "new_disease_input", value = "")
    }
  })

  # Remove buttons (one per disease)
  observe({
    lapply(seq_along(rv$diseases), function(i) {
      observeEvent(input[[paste0("rm_disease_", i)]], {
        rv$diseases <- rv$diseases[-i]
      }, ignoreInit = TRUE, once = TRUE)
    })
  })

  # ── Run Analysis ──────────────────────────────────────
  observeEvent(input$run_btn, {
    rv$r      <- NULL
    rv$status <- "running"

    # --- 1. Parse DE genes ---
    de_raw <- if (input$de_input_mode == "paste") {
      input$de_genes_text
    } else {
      if (is.null(input$de_genes_file)) {
        showNotification("Please upload a gene file first.", type = "error"); return()
      }
      readLines(input$de_genes_file$datapath, warn = FALSE)
    }
    de_genes <- unique(trimws(unlist(strsplit(de_raw, "[,;[:space:]]+"))))
    de_genes <- de_genes[nchar(de_genes) > 0]
    if (length(de_genes) == 0) {
      showNotification("No DE genes found — please paste at least one gene symbol.", type = "error")
      rv$status <- "idle"; return()
    }
    if (length(input$selected_cats) == 0) {
      showNotification("Please select at least one Reactome category.", type = "error")
      rv$status <- "idle"; return()
    }

    showNotification("Computing Reactome gene sets…", id = "prog", duration = NULL)

    # --- 2. GMT filtering: use per-category pathway sub-selections ---
    cat_detail <- lapply(input$selected_cats, function(cat) {
      safe     <- gsub("[^A-Za-z0-9]", "_", cat)
      sub_id   <- paste0("pw_sub_", safe)
      # use sub-selected pathways if the UI is rendered, else fall back to all
      pw_names <- if (!is.null(input[[sub_id]]) && length(input[[sub_id]]) > 0)
                    input[[sub_id]]
                  else
                    PATHWAY_HIER$pathway_name[PATHWAY_HIER$top_level_pathway_name == cat]
      in_gmt    <- GMT_DATA[names(GMT_DATA) %in% pw_names]
      cat_genes <- unique(unlist(in_gmt))
      list(category   = cat,
           n_pathways = length(in_gmt),
           n_genes    = length(cat_genes),
           de_overlap = length(intersect(de_genes, cat_genes)))
    })
    cat_df <- do.call(rbind, lapply(cat_detail, as.data.frame))

    # Collect all selected pathway names across categories
    all_selected_pws <- unique(unlist(lapply(input$selected_cats, function(cat) {
      safe   <- gsub("[^A-Za-z0-9]", "_", cat)
      sub_id <- paste0("pw_sub_", safe)
      if (!is.null(input[[sub_id]]) && length(input[[sub_id]]) > 0)
        input[[sub_id]]
      else
        PATHWAY_HIER$pathway_name[PATHWAY_HIER$top_level_pathway_name == cat]
    })))
    selected_gmt <- GMT_DATA[names(GMT_DATA) %in% all_selected_pws]
    rxn_genes    <- unique(unlist(selected_gmt))

    # --- 3. Pathway detail table ---
    pw_df <- do.call(rbind, lapply(names(selected_gmt), function(pw) {
      genes  <- selected_gmt[[pw]]
      de_hit <- intersect(de_genes, genes)
      cat_v  <- PATHWAY_HIER$top_level_pathway_name[PATHWAY_HIER$pathway_name == pw][1]
      data.frame(pathway = pw, category = ifelse(is.na(cat_v), "", cat_v),
                 total_genes = length(genes), DE_overlap = length(de_hit),
                 DE_genes_in_pathway = paste(sort(de_hit), collapse = ";"),
                 stringsAsFactors = FALSE)
    }))

    # --- 4. Harmonizome API (multiple diseases) ---
    removeNotification("prog")
    diseases   <- rv$diseases
    harm_genes <- character(0)
    harm_log   <- list()

    for (d in diseases) {
      showNotification(paste0("Querying Harmonizome: ", d, "…"),
                       id = "harm", duration = NULL)
      res <- tryCatch(
        query_harmonizome(d),
        error = function(e) list(genes = character(0), url = "", success = FALSE,
                                 error = conditionMessage(e))
      )
      if (!res$success) {
        showNotification(paste0("Harmonizome failed for '", d, "': ", res$error),
                         type = "warning", duration = 5)
      }
      harm_genes <- unique(c(harm_genes, res$genes))
      harm_log[[d]] <- list(n = length(res$genes), success = res$success, url = res$url)
    }
    removeNotification("harm")

    # --- 5. Merge ---
    all_genes <- unique(c(de_genes, rxn_genes, harm_genes))
    gene_df   <- data.frame(
      gene           = all_genes,
      in_DE          = all_genes %in% de_genes,
      in_reactome    = all_genes %in% rxn_genes,
      in_harmonizome = all_genes %in% harm_genes,
      stringsAsFactors = FALSE
    )

    rv$r <- list(
      de_genes     = de_genes,
      rxn_genes    = rxn_genes,
      harm_genes   = harm_genes,
      harm_log     = harm_log,
      harm_success = all(sapply(harm_log, `[[`, "success")),
      all_genes    = all_genes,
      gene_df      = gene_df,
      pw_df        = pw_df,
      cat_df       = cat_df,
      selected_gmt = selected_gmt,
      diseases     = diseases
    )
    rv$status <- "done"

    # Update filters
    cats <- c("All", sort(unique(pw_df$category)))
    updateSelectInput(session, "pw_cat_filter", choices = cats)
    updateSelectInput(session, "net_cat",        choices = cats)
    updateSliderInput(session, "pw_de_min",
                      max = max(pw_df$DE_overlap, 1), value = 0)

    showNotification(
      paste0("Done — ", length(de_genes), " DE genes · ", length(all_genes), " merged genes"),
      type = "message", duration = 4
    )
  })

  # ── Run status label ──────────────────────────────────
  output$run_status <- renderUI({
    if (rv$status == "idle")
      return(tags$div(style="color:#888;font-size:11px;padding:2px 0;", "Waiting for input…"))
    if (rv$status == "running")
      return(tags$div(style="color:#f39c12;font-size:11px;padding:2px 0;", "Running…"))
    r <- rv$r
    if (is.null(r)) return(NULL)
    col <- if (r$harm_success) "#2ecc71" else "#e67e22"
    msg <- paste0(length(r$de_genes), " DE · ", length(r$all_genes), " merged")
    if (!r$harm_success) msg <- paste0(msg, " · Harmonizome failed")
    tags$div(style = paste0("color:", col, ";font-size:11px;padding:2px 0;"),
             icon("check"), " ", msg)
  })

  # ── Overview ──────────────────────────────────────────
  output$overview_boxes <- renderUI({
    req(rv$r)
    r <- rv$r
    fluidRow(
      valueBox(length(r$de_genes),  "Input DE Genes",        icon("vial"),            color = "red"),
      valueBox(nrow(r$pw_df),       "Reactome Pathways",     icon("project-diagram"), color = "purple"),
      valueBox(length(r$all_genes), "Merged Genes (unique)", icon("dna"),             color = "teal"),
      valueBox(
        tags$span(length(r$harm_genes),
                  tags$small(style="font-size:11px;",
                             paste0(" (", paste(r$diseases, collapse=" + "), ")"))),
        "Harmonizome Genes",
        icon("database"), color = "orange"
      )
    )
  })

  output$bar_de_overlap <- renderPlot({
    req(rv$r)
    r <- rv$r
    ggplot(r$cat_df, aes(x = reorder(category, de_overlap), y = de_overlap, fill = category)) +
      geom_col(show.legend = FALSE) +
      geom_text(aes(label = de_overlap), hjust = -0.2, size = 5) +
      coord_flip() +
      scale_fill_brewer(palette = "Set2") +
      theme_classic(base_size = 13) +
      labs(x = NULL, y = "DE genes overlapping category") +
      expand_limits(y = max(r$cat_df$de_overlap, 1) * 1.18)
  })

  output$upset_plot <- renderPlot({
    req(rv$r)
    df  <- rv$r$gene_df
    mat <- data.frame(
      DE          = as.integer(df$in_DE),
      Reactome    = as.integer(df$in_reactome),
      Harmonizome = as.integer(df$in_harmonizome),
      row.names   = df$gene
    )
    UpSetR::upset(mat, sets = c("DE", "Reactome", "Harmonizome"),
                  keep.order = TRUE, order.by = "freq",
                  main.bar.color = "violetred4",
                  sets.bar.color = c("#ff6b6d", "#6baed6", "#74c476"),
                  matrix.color = "black", shade.color = "grey", text.scale = 1.5)
  })

  output$cat_summary_table <- renderDT({
    req(rv$r)
    rv$r$cat_df %>%
      rename(Category = category, Pathways = n_pathways,
             `Total Genes` = n_genes, `DE Overlap` = de_overlap) %>%
      datatable(options = list(dom = "t", pageLength = 30), rownames = FALSE) %>%
      formatStyle("DE Overlap",
        background = styleColorBar(c(0, max(rv$r$cat_df$de_overlap, 1)), "#ffa725"),
        backgroundSize = "90% 70%", backgroundRepeat = "no-repeat",
        backgroundPosition = "center")
  })

  # ── Pathway Explorer ──────────────────────────────────
  filtered_pw <- reactive({
    req(rv$r)
    df <- rv$r$pw_df
    if (!is.null(input$pw_cat_filter) && input$pw_cat_filter != "All")
      df <- df[df$category == input$pw_cat_filter, ]
    df[df$DE_overlap >= input$pw_de_min, ]
  })

  output$pathway_table <- renderDT({
    df <- filtered_pw() %>%
      select(pathway, category, total_genes, DE_overlap, DE_genes_in_pathway) %>%
      rename(Pathway = pathway, Category = category,
             `Total Genes` = total_genes, `DE Overlap` = DE_overlap, `DE Genes` = DE_genes_in_pathway)
    datatable(df, filter = "top", selection = "multiple",
              extensions = "Buttons",
              options = list(pageLength = as.numeric(input$pw_rows),
                             dom = "Bfrtip", buttons = c("copy","csv"), scrollX = TRUE),
              rownames = FALSE) %>%
      formatStyle("DE Overlap",
        background = styleColorBar(c(0, max(filtered_pw()$DE_overlap, 1)), "#ff6b6d"),
        backgroundSize = "90% 70%", backgroundRepeat = "no-repeat",
        backgroundPosition = "center")
  })

  output$selected_pw_genes <- renderUI({
    sel <- input$pathway_table_rows_selected
    if (is.null(sel) || length(sel) == 0)
      return(tags$p(style = "color:#888;", "← Select pathway rows above to see DE genes"))
    rows    <- filtered_pw()[sel, ]
    de_list <- unique(unlist(strsplit(rows$DE_genes_in_pathway[nchar(rows$DE_genes_in_pathway) > 0], ";")))
    if (length(de_list) == 0) return(tags$p("No DE genes in selected pathways."))
    tagList(
      tags$p(strong(paste(length(de_list), "unique DE genes across", nrow(rows), "pathway(s):"))),
      tags$div(style = "column-count:6; column-gap:1em; font-size:13px;",
               lapply(sort(de_list), tags$div))
    )
  })

  # ── Gene Table ────────────────────────────────────────
  filtered_genes <- reactive({
    req(rv$r)
    df   <- rv$r$gene_df
    keep <- rep(FALSE, nrow(df))
    if ("DE"          %in% input$gene_src) keep <- keep | df$in_DE
    if ("Reactome"    %in% input$gene_src) keep <- keep | df$in_reactome
    if ("Harmonizome" %in% input$gene_src) keep <- keep | df$in_harmonizome
    df[keep, ]
  })

  output$vbox_total  <- renderValueBox({
    req(rv$r)
    valueBox(nrow(filtered_genes()), "Genes shown", icon("filter"), color = "teal")
  })
  output$vbox_de     <- renderValueBox({
    req(rv$r)
    valueBox(sum(filtered_genes()$in_DE), "DE genes", icon("vial"), color = "red")
  })
  output$vbox_triple <- renderValueBox({
    req(rv$r)
    valueBox(sum(filtered_genes()$in_DE & filtered_genes()$in_reactome & filtered_genes()$in_harmonizome),
             "In all 3 sources", icon("circle-nodes"), color = "purple")
  })

  output$gene_table <- renderDT({
    req(rv$r)
    filtered_genes() %>%
      rename(Gene = gene, `DE Gene` = in_DE,
             `In Reactome` = in_reactome, `In Harmonizome` = in_harmonizome) %>%
      datatable(filter = "top", extensions = "Buttons",
                options = list(pageLength = 50, dom = "Bfrtip",
                               buttons = c("copy","csv"), scrollX = TRUE),
                rownames = FALSE) %>%
      formatStyle(c("DE Gene","In Reactome","In Harmonizome"),
        backgroundColor = styleEqual(c(TRUE, FALSE), c("#ffe0e0", "white")))
  })

  # ── Network ───────────────────────────────────────────
  net_data <- eventReactive(input$net_redraw, {
    req(rv$r)
    r   <- rv$r
    src <- input$net_gene_src   # c("de","reactome","harmonizome")

    # 1. Filter GMT by selected category
    gmt <- r$selected_gmt
    if (!is.null(input$net_cat) && input$net_cat != "All") {
      cat_pws <- r$pw_df$pathway[r$pw_df$category == input$net_cat]
      gmt     <- gmt[names(gmt) %in% cat_pws]
    }

    # 2. Build pathway → gene edges (Reactome)
    rxn_edges <- do.call(rbind, lapply(names(gmt), function(pw) {
      genes <- gmt[[pw]]
      # Filter gene side by selected sources
      keep <- rep(FALSE, length(genes))
      if ("de"        %in% src) keep <- keep | (genes %in% r$de_genes)
      if ("reactome"  %in% src) keep <- keep | TRUE   # all pathway genes are reactome
      genes <- genes[keep]
      if (length(genes) == 0) return(NULL)
      data.frame(from = pw, to = genes,
                 color = "#cccccc", dashes = FALSE,
                 stringsAsFactors = FALSE)
    }))

    # 3. Harmonizome genes: connect to a hub node "Harmonizome DB"
    harm_edges <- NULL
    if ("harmonizome" %in% src && length(r$harm_genes) > 0) {
      harm_genes_show <- r$harm_genes
      harm_edges <- data.frame(
        from   = "[ Harmonizome DB ]",
        to     = harm_genes_show,
        color  = "#74c476",
        dashes = TRUE,
        stringsAsFactors = FALSE
      )
    }

    all_edges <- rbind(rxn_edges, harm_edges)
    if (is.null(all_edges) || nrow(all_edges) == 0) return(NULL)

    # 4. Build node table
    pw_ids   <- names(gmt)
    rxn_gene_ids  <- if (!is.null(rxn_edges))  unique(rxn_edges$to)  else character(0)
    harm_gene_ids <- if (!is.null(harm_edges)) unique(harm_edges$to) else character(0)
    harm_hub      <- if ("harmonizome" %in% src) "[ Harmonizome DB ]" else character(0)
    all_ids  <- unique(c(pw_ids, rxn_gene_ids, harm_gene_ids, harm_hub))

    de   <- r$de_genes
    rxn  <- r$rxn_genes
    harm <- r$harm_genes

    node_df <- data.frame(id = all_ids, stringsAsFactors = FALSE) %>%
      mutate(
        is_pw   = id %in% pw_ids,
        is_hub  = id == "[ Harmonizome DB ]",
        is_de   = id %in% de,
        in_rxn  = id %in% rxn,
        in_harm = id %in% harm,
        # gene source combination
        src_code = case_when(
          is_pw | is_hub        ~ "pw",
          is_de & in_rxn & in_harm ~ "all3",
          is_de & in_rxn        ~ "de_rxn",
          is_de & in_harm       ~ "de_harm",
          is_de                 ~ "de_only",
          in_harm & in_rxn      ~ "rxn_harm",
          in_harm               ~ "harm_only",
          TRUE                  ~ "rxn_only"
        ),
        color = case_when(
          is_hub                ~ "#2ecc71",
          src_code == "pw"      ~ "tomato",
          src_code == "all3"    ~ "#8856a7",
          src_code == "de_rxn"  ~ "#9e1010",
          src_code == "de_harm" ~ "#fd8d3c",
          src_code == "de_only" ~ "#e74c3c",
          src_code == "rxn_harm"~ "#3182bd",
          src_code == "harm_only"~ "#74c476",
          TRUE                  ~ "#6baed6"
        ),
        shape = case_when(is_pw ~ "box", is_hub ~ "diamond", TRUE ~ "dot"),
        size  = case_when(is_pw ~ 18, is_hub ~ 30, is_de ~ 14, TRUE ~ 8),
        label = ifelse(is_pw | is_hub | is_de, id, ""),
        font.size = ifelse(is_pw, 13, ifelse(is_de, 11, 0)),
        title = paste0(
          "<b>", id, "</b>",
          ifelse(is_pw,   "<br>Pathway",         ""),
          ifelse(is_hub,  "<br>Harmonizome source",""),
          ifelse(is_de,   "<br>✓ DE gene",        ""),
          ifelse(in_rxn & !is_pw, "<br>In Reactome pathway",""),
          ifelse(in_harm, "<br>In Harmonizome",   "")
        )
      )

    list(nodes = node_df, edges = all_edges,
         n_pw = length(pw_ids), n_harm = length(harm_gene_ids))
  }, ignoreNULL = TRUE)

  output$vbox_net_nodes <- renderValueBox({
    nd <- net_data()
    valueBox(if (is.null(nd)) 0 else nrow(nd$nodes),
             "Total nodes", icon("circle-nodes"), color = "teal")
  })
  output$vbox_net_edges <- renderValueBox({
    nd <- net_data()
    valueBox(if (is.null(nd)) 0 else nrow(nd$edges),
             "Total edges", icon("bezier-curve"), color = "purple")
  })
  output$vbox_net_pw <- renderValueBox({
    nd <- net_data()
    valueBox(if (is.null(nd)) 0 else nd$n_pw,
             "Pathways", icon("project-diagram"), color = "red")
  })

  output$grn_network <- renderVisNetwork({
    nd <- net_data()
    shiny::req(!is.null(nd))
    visNetwork(nd$nodes, nd$edges, height = "720px", width = "100%") %>%
      visPhysics(
        solver = "forceAtlas2Based",
        forceAtlas2Based = list(gravitationalConstant = -50,
                                centralGravity = 0.01,
                                springLength = 100,
                                springConstant = 0.08,
                                damping = 0.4),
        stabilization = list(enabled = TRUE, iterations = 200,
                             updateInterval = 50, fit = TRUE)
      ) %>%
      visOptions(
        highlightNearest = list(enabled = TRUE, degree = 1, hover = TRUE),
        nodesIdSelection = list(enabled = TRUE, main = "Search gene / pathway")
      ) %>%
      visInteraction(navigationButtons = TRUE, dragNodes = TRUE,
                     tooltipDelay = 80, zoomView = TRUE) %>%
      visEdges(smooth = list(enabled = FALSE), color = list(inherit = FALSE))
  })

  # ── Network downloads ─────────────────────────────────
  output$dl_edges_csv <- downloadHandler(
    filename = function() paste0("GRN_edges_", Sys.Date(), ".csv"),
    content  = function(file) {
      nd <- net_data()
      shiny::req(!is.null(nd))
      out <- nd$edges[, c("from", "to", "color", "dashes")]
      names(out) <- c("source", "target", "color", "is_harmonizome_edge")
      write.csv(out, file, row.names = FALSE)
    }
  )
}

shinyApp(ui, server)
