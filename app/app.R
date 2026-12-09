# Skin Intervention Atlas: observed effects of skin treatments on genes, cell-cell communication and pathways.
# Run from the repository root:  shiny::runApp("app")
suppressPackageStartupMessages({
  library(shiny)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(DT)
  library(bslib)
})

data_dir <- if (dir.exists("data")) "data" else file.path("..", "data")
rd <- function(f) read.csv(file.path(data_dir, f), stringsAsFactors = FALSE, na.strings = c("", "NA"), check.names = FALSE)

interventions <- rd("interventions.csv")
studies <- rd("studies.csv")
effects <- rd("effects.csv")
lr <- rd("lr_pairs.csv")
pathways <- rd("pathways.csv")
geo_file <- file.path(data_dir, "geo_log2fc.csv")
geo <- if (file.exists(geo_file)) rd("geo_log2fc.csv") else NULL
opt <- function(f) if (file.exists(file.path(data_dir, f))) rd(f) else NULL
sc_lr <- opt("scrna_lr_expression.csv")      # per cell type x timepoint expression of ligands/receptors (scRNA)
ct_fc <- opt("celltype_log2fc.csv")          # pseudobulk log2FC per cell type
ct_ab <- opt("celltype_abundance.csv")       # cell type fractions per patient x timepoint
stim <- opt("stimulation_log2fc.csv")        # in vitro cytokine stimulation of keratinocytes / fibroblasts
stim_st <- opt("stimulation_studies.csv")
if (!is.null(stim)) stim <- stim |> mutate(cond = gsub(" +", " ", trimws(paste(stimulus, ifelse(is.na(dose), "", dose),
                                                                                         ifelse(is.na(time), "", time)))))
pa <- opt("pathway_activity.csv")            # CytoSig / PROGENy activity per contrast (scripts/pathway_activity.R)
if (!is.null(pa)) pa <- pa |> mutate(label = sub("_vs_baseline|_vs_day0", "", contrast),
                                     wk = suppressWarnings(as.numeric(sub(".*(wk|day)([0-9]+).*", "\\2", label))) /
                                       ifelse(grepl("day", label), 7, 1),
                                     comp = ifelse(grepl(" ", label), sub(" .*", "", label), "biopsy"))
CYTO_DEFAULT <- c("IL17A", "IL22", "IL36", "TNFA", "IFNG", "IFN1", "IL13", "IL4", "IL1B", "IL6", "TGFB1")

effects <- effects |>
  left_join(studies |> select(study_id, short), by = "study_id") |>
  mutate(is_gene = grepl("^[A-Z][A-Z0-9]+(-[A-Z0-9]+)?$", feature),
         sign = suppressWarnings(as.numeric(sign)))
# timepoint text -> weeks -> bin, so the gene heatmap can be split by time
tp_weeks <- function(tp) {
  t <- tolower(tp)
  n <- suppressWarnings(as.numeric(sub("^[^0-9]*([0-9.]+).*$", "\\1", t)))
  w <- ifelse(grepl("year", t), n * 52, ifelse(grepl("day", t), n / 7, ifelse(grepl(" h$|hour", t), NA, n)))
  w[grepl("resolved", t)] <- 52
  w
}
TIME_BINS <- c("\u2264 2 wk", "3-8 wk", "\u2265 12 wk", "other")
effects <- effects |> mutate(weeks = tp_weeks(timepoint),
                             time_bin = factor(case_when(is.na(weeks) ~ "other", weeks <= 2.5 ~ TIME_BINS[1],
                                                         weeks < 10 ~ TIME_BINS[2], TRUE ~ TIME_BINS[3]), levels = TIME_BINS))
# one row per model cell type
eff_cell <- effects |> separate_rows(cell_type_model, sep = ";")
pw_long <- pathways |> separate_rows(genes, sep = ";") |> rename(gene = genes)

CELL_POS <- data.frame(
  cell = c("KCs", "KCb", "NEU", "TH17", "T", "NK", "DC", "MAC", "MAST", "FIB", "END", "PER"),
  label = c("KC suprabasal", "KC basal", "Neutrophil", "Th17/Tc17", "T cell", "NK/ILC", "DC", "Macrophage", "Mast cell",
            "Fibroblast", "Endothelium", "Pericyte"),
  x = c(3, 3, 4.6, 1.2, 1.6, 0.4, 4.4, 5.4, 5.8, 2.4, 3.8, 5.0),
  y = c(5, 4, 4.4, 2.7, 1.8, 2.2, 2.7, 1.9, 1.0, 0.9, 0.5, 0.2))
STATUS_COL <- c("blocked by drug" = "#5b2a86", "down" = "#2166ac", "up" = "#b2182b", "mixed" = "#e08214",
                "unchanged" = "#9e9e9e", "no data" = "#d9d9d9")
arrow_lab <- function(s) ifelse(is.na(s), "", ifelse(s < -0.2, "↓", ifelse(s > 0.2, "↑", "=")))
sign_scale <- scale_fill_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b", midpoint = 0, limits = c(-1, 1),
                                   na.value = "#d9d9d9", name = "mean sign\n(-1 down, +1 up)\ngrey = no data")

iv_choices <- setNames(interventions$intervention_id, interventions$drug)
dis_choices <- c("all", sort(unique(effects$disease)))
side <- function(...) sidebar(width = 300, bg = "#f8f9fa", ...)
theme <- bs_theme(version = 5, bootswatch = "flatly", primary = "#2c3e50", base_font = font_collection("system-ui", "sans-serif"),
                  font_scale = 0.92)

ui <- page_navbar(
  title = "Skin Intervention Atlas", theme = theme, fillable = FALSE,
  sidebar = sidebar(width = 280, title = "Main settings", open = "always",
    selectInput("g_disease", "Disease", dis_choices, "all"),
    selectizeInput("g_iv", "Interventions", iv_choices, multiple = TRUE,
                   selected = c("ixekizumab", "secukinumab", "brodalumab", "bimekizumab", "risankizumab", "etanercept", "dupilumab")),
    checkboxInput("g_measured", "Only cell types measured in the study (scRNA, IHC, sorted cells)", FALSE),
    checkboxInput("g_invitro", "Hide in vitro stimulation", TRUE),
    helpText("Applies to all tabs. Tab-specific options are in the panel inside each tab.")),
  nav_panel("Genes",
    layout_sidebar(
      sidebar = side(selectInput("g_mode", "Values", c("Literature: direction by time" = "lit", "GEO: paired log2FC" = "geo")),
           selectInput("gene_set", "Gene set", c("all genes", pathways$pathway), "IL-17 response (KC)"),
           conditionalPanel("input.g_mode == 'lit'",
             selectInput("cellf", "Cell type", c("all", CELL_POS$cell, "tissue"), "all"),
             sliderInput("min_iv", "Genes reported for at least N drugs", 1, 6, 1, step = 1))),
      card(card_header(textOutput("gene_title", inline = TRUE)), plotOutput("gene_heat", height = "720px")),
      card(card_header("Rows behind the tiles"), DTOutput("gene_tab")))),
  nav_panel("Cell-cell communication",
    navset_card_underline(
      nav_panel("From literature",
        layout_sidebar(
          sidebar = side(selectInput("iv_cci", "Intervention", iv_choices, "ixekizumab"),
               checkboxInput("hide_nd", "Hide pairs with no data", TRUE),
               uiOutput("iv_info"),
               helpText("Edge = ligand-receptor pair, sender to receiver. Colour = observed change of ligand (in sender) and",
                        "receptor (in receiver); dashed purple = the drug neutralises this ligand or receptor.",
                        "Node colour = change in abundance.")),
          plotOutput("cci_plot", height = "620px"), DTOutput("cci_tab"))),
      nav_panel("From scRNA", uiOutput("sc_ui")))),
  nav_panel("Cell types (scRNA)", uiOutput("ct_ui")),
  nav_panel("Pathways",
    navset_card_underline(
      nav_panel("Activity (CytoSig / PROGENy)",
        layout_sidebar(
          sidebar = side(radioButtons("pa_res", "Signatures", c("Cytokine response (CytoSig)" = "CytoSig", "Signalling pathways (PROGENy)" = "PROGENy")),
               radioButtons("pa_level", "Level", c("Whole biopsy (GEO)" = "bulk", "Cell types (scRNA)" = "celltype", "In vitro stimulation (positive control)" = "stimulation")),
               uiOutput("pa_src_ui"),
               conditionalPanel("input.pa_level == 'bulk'", checkboxInput("pa_biopsy", "Whole biopsies only (hide sorted T cells)", TRUE)),
               helpText("Activity = t-value of the footprint regression (ULM): negative means the genes a cytokine or pathway",
                        "normally induces went down after treatment. Treat it as a ranking: p-values ignore gene-gene correlation.",
                        "Computed by scripts/pathway_activity.R.")),
          card(plotOutput("pa_heat", height = "520px")),
          conditionalPanel("input.pa_level == 'bulk'", card(card_header("Over time"), plotOutput("pa_line", height = "380px"))))),
      nav_panel("Literature vote",
        layout_sidebar(
          sidebar = side(checkboxInput("by_time", "Split by time", FALSE),
               helpText("Score = mean direction (-1..+1) of the pathway genes reported in the literature; number = genes with data.",
                        "Coarse: use it only for drugs without transcriptome data.")),
          card(plotOutput("pw_heat", height = "520px")), DTOutput("pw_tab"))))),
  nav_panel("Stimulation (in vitro)", uiOutput("stim_ui")),
  nav_panel("Volcano (GEO)", uiOutput("geo_ui")),
  nav_panel("Sources",
    card(card_header("Interventions"), DTOutput("iv_tab")),
    card(card_header("Studies"), DTOutput("st_tab")))
)

server <- function(input, output, session) {
  filt_by <- function(dis, iv, meas, invitro = TRUE) {
    d <- eff_cell
    if (!is.null(dis) && dis != "all") d <- filter(d, disease == dis)
    if (length(iv)) d <- filter(d, intervention_id %in% iv)
    if (isTRUE(meas)) d <- filter(d, cell_assignment == "measured")
    if (isTRUE(invitro)) d <- filter(d, intervention_id != "il17_tnf_in_vitro")
    d
  }
  filt <- reactive(filt_by(input$g_disease, input$g_iv, input$g_measured, input$g_invitro))
  observeEvent(list(input$g_iv, input$g_disease), {
    ch <- interventions |> filter(is.null(input$g_iv) | intervention_id %in% input$g_iv,
                                  input$g_disease == "all" | grepl(input$g_disease, diseases, fixed = TRUE) |
                                    intervention_id %in% effects$intervention_id[effects$disease == input$g_disease])
    sel <- if (isTRUE(input$iv_cci %in% ch$intervention_id)) input$iv_cci else ch$intervention_id[1]
    updateSelectInput(session, "iv_cci", choices = setNames(ch$intervention_id, ch$drug), selected = sel)
  }, ignoreNULL = FALSE)

  # ---------------- genes
  gene_rows <- reactive({
    d <- filt() |> filter(is_gene, !is.na(sign))
    if (input$gene_set != "all genes") d <- filter(d, feature %in% pw_long$gene[pw_long$pathway == input$gene_set])
    if (input$cellf != "all") d <- filter(d, cell_type_model == input$cellf)
    d
  })
  set_genes <- reactive(if (input$gene_set == "all genes") NULL else pw_long$gene[pw_long$pathway == input$gene_set])
  output$gene_title <- renderText(if (input$g_mode == "lit")
    "Direction reported in the literature (lesional skin, after vs before), split by time since start of treatment" else
    "Paired log2 fold change from GEO (lesional skin, after vs before); * FDR < 0.05")
  output$gene_heat <- renderPlot({
    if (input$g_mode == "geo") {
      validate(need(!is.null(geo), "No GEO results in data/geo_log2fc.csv."))
      g <- set_genes()
      validate(need(length(g), "Choose a gene set for the GEO view."))
      d <- geo |> filter(gene %in% g, is.null(input$g_iv) | intervention_id %in% input$g_iv)
      validate(need(nrow(d) > 0, "No GEO data for these drugs (GEO covers ixekizumab, brodalumab, guselkumab, etanercept, secukinumab)."))
      d <- d |> mutate(col = sub("_vs_baseline", "", contrast),
                       wk = suppressWarnings(as.numeric(sub(".*wk([0-9]+).*", "\\1", col))),
                       comp = ifelse(grepl(" ", col), sub(" .*", "", col), ""))
      ord <- d |> distinct(col, comp, wk) |> arrange(comp != "biopsy" & comp != "", comp, wk) |> pull(col) |> unique()
      lim <- min(6, max(1, quantile(abs(d$log2fc), .95, na.rm = TRUE)))
      return(ggplot(d, aes(factor(col, levels = ord), gene, fill = log2fc)) + geom_tile(colour = "white") +
        geom_text(aes(label = ifelse(!is.na(padj) & padj < .05, "*", "")), vjust = .75) +
        scale_fill_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b", limits = c(-lim, lim), oob = scales::squish, name = "log2FC") +
        facet_grid(. ~ intervention_id, scales = "free_x", space = "free_x") +
        theme(strip.text = element_text(face = "bold")) +
        labs(x = NULL, y = NULL) + theme_minimal(base_size = 12) +
        theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 9), panel.grid = element_blank()))
    }
    d <- gene_rows() |> distinct(effect_id, .keep_all = TRUE) |>
      group_by(feature, intervention_id, time_bin) |> summarise(s = mean(sign), n = n(), .groups = "drop")
    keep <- d |> distinct(feature, intervention_id) |> count(feature) |> filter(n >= input$min_iv) |> pull(feature)
    d <- filter(d, feature %in% keep)
    validate(need(nrow(d) > 0, "No gene-level rows for this selection."))
    ord <- d |> group_by(feature) |> summarise(m = mean(s)) |> arrange(m) |> pull(feature)
    # show every drug x time column that has any data, with grey tiles where a gene was not reported
    cols <- d |> distinct(intervention_id, time_bin)
    d <- cols |> cross_join(distinct(d, feature)) |> left_join(d, by = c("intervention_id", "time_bin", "feature"))
    ggplot(d, aes(intervention_id, factor(feature, levels = ord), fill = s)) +
      geom_tile(colour = "white") + geom_text(aes(label = arrow_lab(s)), size = 3.6) + sign_scale +
      facet_grid(. ~ time_bin, scales = "free_x", space = "free_x") +
      labs(x = NULL, y = NULL) + theme_minimal(base_size = 12) +
      theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank(),
            strip.text = element_text(face = "bold"), panel.spacing = unit(10, "pt"))
  })
  output$gene_tab <- renderDT({
    gene_rows() |> distinct(effect_id, .keep_all = TRUE) |>
      select(intervention_id, feature, direction, magnitude, timepoint, time_bin, cell_type_reported, cell_assignment, assay, short, note) |>
      datatable(rownames = FALSE, filter = "top", options = list(pageLength = 15, scrollX = TRUE))
  })

  # ---------------- CCI
  sign_of <- function(d, gene, cell) {
    r <- d |> filter(feature == gene)
    if (!nrow(r)) return(NA_real_)
    rc <- r |> filter(cell_type_model == cell)
    if (nrow(rc)) r <- rc
    mean(r$sign, na.rm = TRUE)
  }
  cci <- reactive({
    iv <- input$iv_cci
    d <- eff_cell |> filter(intervention_id == iv, !is.na(sign))
    if (isTRUE(input$g_measured)) d <- filter(d, cell_assignment == "measured")
    tg <- strsplit(interventions$direct_target_genes[interventions$intervention_id == iv], ";")[[1]]
    tg <- tg[!is.na(tg)]
    e <- lr |> separate_rows(sources, sep = ";") |> separate_rows(targets, sep = ";") |>
      rename(source = sources, target = targets)
    e$lig_s <- mapply(function(g, c) sign_of(d, g, c), e$ligand, e$source)
    e$rec_s <- mapply(function(g, c) sign_of(d, g, c), e$receptor, e$target)
    e |> mutate(
      blocked = ligand %in% tg | receptor %in% tg,
      score = ifelse(blocked, -1, rowMeans(cbind(lig_s, rec_s), na.rm = TRUE)),
      score = ifelse(is.nan(score), NA, score),
      status = case_when(blocked ~ "blocked by drug",
                         is.na(lig_s) & is.na(rec_s) ~ "no data",
                         (lig_s < 0 | is.na(lig_s)) & (rec_s < 0 | is.na(rec_s)) ~ "down",
                         (lig_s > 0 | is.na(lig_s)) & (rec_s > 0 | is.na(rec_s)) ~ "up",
                         (lig_s == 0 | is.na(lig_s)) & (rec_s == 0 | is.na(rec_s)) ~ "unchanged",
                         TRUE ~ "mixed"))
  })
  abund <- reactive({
    eff_cell |> filter(intervention_id == input$iv_cci, grepl("abundance", feature_type), !is.na(sign)) |>
      group_by(cell = cell_type_model) |> summarise(a = mean(sign), .groups = "drop")
  })
  output$iv_info <- renderUI({
    r <- interventions[interventions$intervention_id == input$iv_cci, ]
    tags$div(tags$b(r$drug), tags$br(), r$drug_class, tags$br(), "Target: ", r$direct_target_genes, tags$br(),
             "Studio: ", tags$code(r$model_perturbation))
  })
  output$cci_plot <- renderPlot({
    e <- cci()
    if (input$hide_nd) e <- filter(e, status != "no data")
    validate(need(nrow(e) > 0, "No ligand or receptor data for this intervention."))
    e <- e |> left_join(CELL_POS |> select(cell, x, y), by = c("source" = "cell")) |>
      left_join(CELL_POS |> select(cell, xend = x, yend = y), by = c("target" = "cell"))
    self <- filter(e, source == target)
    e <- filter(e, source != target)
    nodes <- CELL_POS |> left_join(abund(), by = "cell")
    ggplot() +
      annotate("rect", xmin = -0.2, xmax = 6.4, ymin = 3.5, ymax = 5.5, fill = "#fbf3e9", alpha = .8) +
      annotate("text", x = -0.1, y = 5.35, label = "epidermis", hjust = 0, colour = "grey40") +
      annotate("text", x = -0.1, y = 3.35, label = "dermis", hjust = 0, colour = "grey40") +
      geom_curve(data = filter(e, status != "blocked by drug"), aes(x, y, xend = xend, yend = yend, colour = status),
                 curvature = .18, linewidth = .9, arrow = arrow(length = unit(7, "pt"), type = "closed"), alpha = .75) +
      geom_curve(data = filter(e, status == "blocked by drug"), aes(x, y, xend = xend, yend = yend, colour = status),
                 curvature = .18, linewidth = 2.2, linetype = "22", arrow = arrow(length = unit(9, "pt"), type = "closed")) +
      geom_point(data = self, aes(x + .25, y + .3, colour = status), shape = 1, size = 9, stroke = 1.2) +
      geom_point(data = nodes, aes(x, y, fill = a), shape = 21, size = 17, colour = "grey30") +
      geom_text(data = nodes, aes(x, y, label = cell), size = 3.6, fontface = "bold") +
      scale_colour_manual(values = STATUS_COL, drop = FALSE, name = "Interaction") +
      scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-1, 1), na.value = "#d9d9d9",
                           name = "Cell abundance\n(grey = no data)") +
      coord_equal(xlim = c(-0.3, 6.5), ylim = c(-0.2, 5.6)) + theme_void(base_size = 13) +
      theme(legend.position = "right")
  })
  output$cci_tab <- renderDT({
    cci() |> filter(status != "no data") |>
      transmute(lr_id, source, target, pathway, ligand_change = arrow_lab(lig_s), receptor_change = arrow_lab(rec_s), status,
                studio_lr) |>
      datatable(rownames = FALSE, filter = "top", options = list(pageLength = 15))
  })

  # ---------------- CCI from scRNA expression
  no_file <- function(f, script) tags$div(h4("No data yet"), p("Run ", tags$code(script), " to create ", tags$code(file.path("data", f)), " and restart the app."))
  output$sc_ui <- renderUI({
    if (is.null(sc_lr)) return(no_file("scrna_lr_expression.csv", "scripts/scrna_pseudobulk"))
    tps <- sort(unique(sc_lr$timepoint))
    tagList(
      fluidRow(column(3, selectInput("sc_gse", "Dataset", unique(paste(sc_lr$gse, sc_lr$intervention_id, sep = " | ")))),
               column(3, selectInput("sc_before", "Before", tps, if ("LS_day0" %in% tps) "LS_day0" else tps[1])),
               column(3, selectInput("sc_after", "After", tps, if ("LS_day14" %in% tps) "LS_day14" else tail(tps, 1))),
               column(3, sliderInput("sc_top", "Show strongest changes (edges)", 10, 150, 40, step = 5))),
      fluidRow(column(3, selectInput("sc_pw", "Pathway", c("all", sort(unique(lr$pathway))))),
               column(9, helpText("Edge score = mean ligand expression in the sender x mean receptor expression in the receiver",
                                  "(log-normalised, from scRNA). Colour = log2(after / before) of that score; width = max score.",
                                  "Node colour = log2 change of the cell type's fraction (if abundance file is present)."))),
      plotOutput("sc_plot", height = "640px"), DTOutput("sc_tab"))
  })
  sc_edges <- reactive({
    req(input$sc_gse, input$sc_before, input$sc_after)
    g <- strsplit(input$sc_gse, " | ", fixed = TRUE)[[1]][1]
    x <- filter(sc_lr, gse == g)
    ex <- function(tp) x |> filter(timepoint == tp) |> select(cell_type_model, gene, mean_expr)
    e <- lr |> separate_rows(sources, sep = ";") |> separate_rows(targets, sep = ";") |> rename(source = sources, target = targets)
    if (!is.null(input$sc_pw) && input$sc_pw != "all") e <- filter(e, pathway == input$sc_pw)
    for (tp in c(before = input$sc_before, after = input$sc_after)) {
      m <- ex(tp)
      L <- m |> rename(source = cell_type_model, ligand = gene, l = mean_expr)
      R <- m |> rename(target = cell_type_model, receptor = gene, r = mean_expr)
      sc <- e |> left_join(L, by = c("source", "ligand")) |> left_join(R, by = c("target", "receptor")) |> transmute(v = l * r)
      e[[if (tp == input$sc_before) "before" else "after"]] <- sc$v
    }
    eps <- 1e-3
    e |> filter(!is.na(before) | !is.na(after)) |>
      mutate(before = coalesce(before, 0), after = coalesce(after, 0), lfc = log2((after + eps) / (before + eps)),
             strength = pmax(before, after)) |>
      filter(strength > 0)
  })
  output$sc_plot <- renderPlot({
    e <- sc_edges()
    validate(need(nrow(e) > 0, "No ligand-receptor expression for this selection."))
    e <- e |> arrange(desc(abs(lfc) * sqrt(strength))) |> head(input$sc_top) |>
      left_join(CELL_POS |> select(cell, x, y), by = c("source" = "cell")) |>
      left_join(CELL_POS |> select(cell, xend = x, yend = y), by = c("target" = "cell")) |> filter(!is.na(x), !is.na(xend))
    self <- filter(e, source == target); e2 <- filter(e, source != target)
    nodes <- CELL_POS
    if (!is.null(ct_ab)) {
      g <- strsplit(input$sc_gse, " | ", fixed = TRUE)[[1]][1]
      ab <- ct_ab |> filter(gse == g, timepoint %in% c(input$sc_before, input$sc_after)) |>
        group_by(cell_type_model, timepoint) |> summarise(f = mean(fraction), .groups = "drop") |>
        tidyr::pivot_wider(names_from = timepoint, values_from = f)
      if (all(c(input$sc_before, input$sc_after) %in% names(ab)))
        nodes <- nodes |> left_join(ab |> transmute(cell = cell_type_model,
                                                     a = log2((.data[[input$sc_after]] + 1e-4) / (.data[[input$sc_before]] + 1e-4))), by = "cell")
    }
    if (!"a" %in% names(nodes)) nodes$a <- NA_real_
    lim <- min(4, max(1, quantile(abs(e$lfc), .95, na.rm = TRUE)))
    ggplot() +
      annotate("rect", xmin = -0.2, xmax = 6.4, ymin = 3.5, ymax = 5.5, fill = "#fbf3e9", alpha = .8) +
      annotate("text", x = -0.1, y = 5.35, label = "epidermis", hjust = 0, colour = "grey40") +
      annotate("text", x = -0.1, y = 3.35, label = "dermis", hjust = 0, colour = "grey40") +
      geom_curve(data = e2, aes(x, y, xend = xend, yend = yend, colour = lfc, linewidth = strength), curvature = .18,
                 arrow = arrow(length = unit(7, "pt"), type = "closed"), alpha = .85) +
      geom_point(data = self, aes(x + .25, y + .3, colour = lfc), shape = 1, size = 9, stroke = 1.4) +
      geom_point(data = nodes, aes(x, y, fill = a), shape = 21, size = 17, colour = "grey30") +
      geom_text(data = nodes, aes(x, y, label = cell), size = 3.6, fontface = "bold") +
      scale_colour_gradient2(low = "#2166ac", mid = "grey85", high = "#b2182b", limits = c(-lim, lim), oob = scales::squish,
                             name = "log2 change\nof LR score") +
      scale_linewidth(range = c(.4, 2.6), name = "LR score") +
      scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", na.value = "#d9d9d9", name = "log2 change\nof cell fraction\n(grey = no data)") +
      coord_equal(xlim = c(-0.3, 6.5), ylim = c(-0.2, 5.6)) + theme_void(base_size = 13)
  })
  output$sc_tab <- renderDT({
    sc_edges() |> arrange(lfc) |> transmute(lr_id, source, target, pathway, before = signif(before, 3), after = signif(after, 3),
                                            log2_change = round(lfc, 2)) |>
      datatable(rownames = FALSE, filter = "top", options = list(pageLength = 15))
  })

  # ---------------- per cell type log2FC (pseudobulk) and abundance
  output$ct_ui <- renderUI({
    if (is.null(ct_fc) && is.null(ct_ab)) return(no_file("celltype_log2fc.csv", "scripts/scrna_pseudobulk"))
    tagList(
      if (!is.null(ct_fc)) tagList(
        fluidRow(column(4, selectInput("ct_c", "Dataset / contrast", unique(paste(ct_fc$gse, ct_fc$contrast, sep = " | ")))),
                 column(4, selectInput("ct_set", "Genes", c(pathways$pathway, "ligands and receptors (lr_pairs)"))),
                 column(4, numericInput("ct_fdr", "Mark FDR below", .05, 0, 1, .01))),
        plotOutput("ct_heat", height = "620px"),
        p("Pseudobulk per patient and cell type, paired model; * = FDR below cutoff.")),
      if (!is.null(ct_ab)) tagList(h4("Cell type fractions"), plotOutput("ct_ab_plot", height = "420px")))
  })
  output$ct_heat <- renderPlot({
    req(input$ct_c)
    k <- strsplit(input$ct_c, " | ", fixed = TRUE)[[1]]
    genes <- if (input$ct_set == "ligands and receptors (lr_pairs)") unique(c(lr$ligand, lr$receptor)) else
      pw_long$gene[pw_long$pathway == input$ct_set]
    d <- ct_fc |> filter(gse == k[1], contrast == k[2], gene %in% genes)
    validate(need(nrow(d) > 0, "None of these genes were tested in this dataset."))
    lim <- max(1, quantile(abs(d$log2fc), .95, na.rm = TRUE))
    ggplot(d, aes(cell_type_model, gene, fill = log2fc)) + geom_tile(colour = "white") +
      geom_text(aes(label = ifelse(!is.na(padj) & padj < input$ct_fdr, "*", "")), size = 5, vjust = .75) +
      scale_fill_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b", limits = c(-lim, lim), oob = scales::squish,
                           name = "log2FC") +
      labs(x = NULL, y = NULL) + theme_minimal(base_size = 12) + theme(panel.grid = element_blank())
  })
  output$ct_ab_plot <- renderPlot({
    ggplot(ct_ab, aes(timepoint, fraction)) + geom_boxplot(outlier.shape = NA, fill = "grey92") +
      geom_point(position = position_jitter(width = .12, height = 0), size = 1.4, alpha = .7) +
      facet_wrap(~ cell_type_model, scales = "free_y", nrow = 2) + labs(x = NULL, y = "fraction of cells") +
      theme_minimal(base_size = 12) + theme(axis.text.x = element_text(angle = 35, hjust = 1))
  })

  # ---------------- in vitro stimulation (separate from patient data)
  output$stim_ui <- renderUI({
    if (is.null(stim)) return(no_file("stimulation_log2fc.csv", "scripts/geo_stimulation.R"))
    drug_c <- if (!is.null(geo)) unique(paste(geo$intervention_id, geo$contrast, sep = " | ")) else character(0)
    tagList(
      div(class = "alert alert-warning", "Cultured cells stimulated with cytokines (gain of function). Not patient skin:",
          "use it to see which genes a cytokine drives, and as the mirror image of a blocking drug."),
      navset_card_underline(
        nav_panel("Responses",
          layout_sidebar(
            sidebar = side(selectizeInput("st_cell", "Cell type", sort(unique(stim$cell_type_model)), multiple = TRUE),
                 selectizeInput("st_cond", "Stimulus / time", sort(unique(stim$cond)), multiple = TRUE),
                 selectInput("st_set", "Genes", c(pathways$pathway, "ligands and receptors (lr_pairs)"), "IL-17 response (KC)")),
            plotOutput("st_heat", height = "620px"))),
        nav_panel("Drug vs stimulation",
          layout_sidebar(
            sidebar = side(selectInput("st_x", "Stimulation (x)", sort(unique(paste(stim$gse, stim$cell_type_model, stim$cond, sep = " | ")))),
                 selectInput("st_y", "Patients after treatment (y)", drug_c),
                 radioButtons("st_genes", "Genes", c("responsive to the stimulus (|log2FC| > 1, FDR < 0.05)" = "resp", "all" = "all")),
                 helpText("If the drug blocks the stimulus, its responsive genes should fall: points in the lower right",
                          "and upper left, negative correlation.")),
            plotOutput("st_scatter", height = "560px"))),
        nav_panel("Studies", DTOutput("st_studies"))))
  })
  output$st_heat <- renderPlot({
    d <- stim
    if (length(input$st_cell)) d <- filter(d, cell_type_model %in% input$st_cell)
    if (length(input$st_cond)) d <- filter(d, cond %in% input$st_cond)
    genes <- if (input$st_set == "ligands and receptors (lr_pairs)") unique(c(lr$ligand, lr$receptor)) else pw_long$gene[pw_long$pathway == input$st_set]
    d <- d |> filter(gene %in% genes) |> group_by(gene, cell_type_model, cond, gse) |>
      summarise(log2fc = mean(log2fc), padj = min(padj), .groups = "drop") |> mutate(col = paste(cond, gse, sep = "\n"))
    validate(need(nrow(d) > 0, "No genes for this selection."))
    lim <- min(6, max(1, quantile(abs(d$log2fc), .95, na.rm = TRUE)))
    ggplot(d, aes(col, gene, fill = log2fc)) + geom_tile(colour = "white") +
      geom_text(aes(label = ifelse(!is.na(padj) & padj < .05, "*", "")), vjust = .75) +
      scale_fill_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b", limits = c(-lim, lim), oob = scales::squish,
                           name = "log2FC\n(stimulated vs\ncontrol)") +
      facet_grid(. ~ cell_type_model, scales = "free_x", space = "free_x") + labs(x = NULL, y = NULL) + theme_minimal(base_size = 12) +
      theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 9), panel.grid = element_blank(), strip.text = element_text(face = "bold"))
  })
  output$st_scatter <- renderPlot({
    req(input$st_x, input$st_y)
    kx <- strsplit(input$st_x, " | ", fixed = TRUE)[[1]]; ky <- strsplit(input$st_y, " | ", fixed = TRUE)[[1]]
    x <- stim |> filter(gse == kx[1], cell_type_model == kx[2], cond == kx[3]) |> group_by(gene) |>
      summarise(x = mean(log2fc), xq = min(padj), .groups = "drop")
    y <- geo |> filter(intervention_id == ky[1], contrast == ky[2]) |> group_by(gene) |> summarise(y = mean(log2fc), .groups = "drop")
    d <- inner_join(x, y, by = "gene")
    if (input$st_genes == "resp") d <- filter(d, abs(x) > 1, xq < .05)
    validate(need(nrow(d) >= 5, "Too few shared genes for this pair."))
    r <- suppressWarnings(cor.test(d$x, d$y, method = "spearman"))
    lab <- d |> arrange(desc(abs(x) + abs(y))) |> head(20)
    ggplot(d, aes(x, y)) + geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") +
      geom_point(alpha = .45, size = 1.4, colour = "#2c3e50") + geom_smooth(method = "lm", se = FALSE, colour = "#b2182b", formula = y ~ x) +
      geom_text(data = lab, aes(label = gene), size = 3, vjust = -0.6, check_overlap = TRUE) +
      labs(x = paste("log2FC after", kx[3], "in", kx[2], "(in vitro)"), y = paste("log2FC after", ky[1], ky[2], "(patients)"),
           subtitle = sprintf("Spearman rho = %.2f, p = %.2g, n = %d genes", r$estimate, r$p.value, nrow(d))) +
      theme_minimal(base_size = 13)
  })
  output$st_studies <- renderDT({
    validate(need(!is.null(stim_st), "No data/stimulation_studies.csv."))
    datatable(stim_st, rownames = FALSE, options = list(pageLength = 15, scrollX = TRUE))
  })

  # ---------------- pathway activity
  output$pa_src_ui <- renderUI({
    req(pa)
    ch <- sort(unique(pa$source[pa$resource == input$pa_res]))
    sel <- if (input$pa_res == "CytoSig") intersect(CYTO_DEFAULT, ch) else ch
    selectizeInput("pa_src", "Show", ch, sel, multiple = TRUE)
  })
  pa_sel <- reactive({
    validate(need(!is.null(pa), "No data/pathway_activity.csv yet: run Rscript scripts/pathway_activity.R"))
    d <- pa |> filter(resource == input$pa_res, level == input$pa_level, source %in% input$pa_src)
    if (length(input$g_iv) && input$pa_level != "stimulation") d <- filter(d, intervention_id %in% input$g_iv)
    if (input$pa_level == "bulk" && isTRUE(input$pa_biopsy)) d <- filter(d, comp == "biopsy")
    d
  })
  pa_fill <- function(d) {
    lim <- min(20, max(2, quantile(abs(d$score), .95, na.rm = TRUE)))
    scale_fill_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b", limits = c(-lim, lim), oob = scales::squish,
                         name = "activity\n(after vs before)")
  }
  output$pa_heat <- renderPlot({
    d <- pa_sel()
    validate(need(nrow(d) > 0, "No activity for this selection (check the drugs in the main panel)."))
    star <- geom_text(aes(label = ifelse(padj < .05, "*", "")), vjust = .75)
    if (input$pa_level == "bulk") {
      ord <- d |> distinct(label, comp, wk) |> arrange(comp != "biopsy", comp, wk) |> pull(label) |> unique()
      p <- ggplot(d, aes(factor(label, levels = ord), source, fill = score)) + facet_grid(. ~ intervention_id, scales = "free_x", space = "free_x")
    } else if (input$pa_level == "stimulation") {
      d <- d |> mutate(col = paste(intervention_id, gse, sep = " | "))
      d <- d |> group_by(source, cell_type_model, col) |> slice_max(abs(score), n = 1, with_ties = FALSE) |> ungroup()
      p <- ggplot(d, aes(col, source, fill = score)) + facet_grid(. ~ cell_type_model, scales = "free_x", space = "free_x")
    } else {
      p <- ggplot(d, aes(cell_type_model, source, fill = score)) + facet_grid(. ~ paste(intervention_id, label), scales = "free_x", space = "free_x")
    }
    p + geom_tile(colour = "white") + star + pa_fill(d) + labs(x = NULL, y = NULL) + theme_minimal(base_size = 12) +
      theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank(), strip.text = element_text(face = "bold"))
  })
  output$pa_line <- renderPlot({
    d <- pa_sel() |> filter(comp == "biopsy", !is.na(wk))
    validate(need(nrow(d) > 0, "No whole-biopsy time courses for this selection."))
    d <- bind_rows(d, d |> distinct(source, intervention_id) |> mutate(wk = 0, score = 0))
    ggplot(d, aes(wk, score, colour = intervention_id)) + geom_hline(yintercept = 0, colour = "grey60") +
      geom_line(linewidth = .9) + geom_point(size = 2) + facet_wrap(~ source, nrow = 2) +
      scale_x_continuous(breaks = c(0, 1, 2, 4, 6, 12)) + labs(x = "weeks after start", y = "activity", colour = NULL) +
      theme_minimal(base_size = 12) + theme(legend.position = "bottom")
  })

  # ---------------- pathways
  pw <- reactive({
    d <- filt() |> filter(is_gene, !is.na(sign)) |>
      distinct(effect_id, .keep_all = TRUE) |>
      inner_join(pw_long, by = c("feature" = "gene"), relationship = "many-to-many")
    grp <- if (input$by_time) c("pathway", "intervention_id", "time_bin") else c("pathway", "intervention_id")
    d |> group_by(across(all_of(c(grp, "feature")))) |> summarise(s = mean(sign), .groups = "drop") |>
      group_by(across(all_of(grp))) |>
      summarise(score = mean(s), n_genes = n(), up = sum(s > 0), down = sum(s < 0),
                genes = paste(feature, collapse = ", "), .groups = "drop")
  })
  output$pw_heat <- renderPlot({
    d <- pw()
    validate(need(nrow(d) > 0, "No pathway genes for this selection."))
    if (input$by_time) d$intervention_id <- paste(d$intervention_id, d$time_bin, sep = " | ")
    ggplot(d, aes(intervention_id, pathway, fill = score)) + geom_tile(colour = "white") +
      geom_text(aes(label = n_genes), size = 3.4) + sign_scale + labs(x = NULL, y = NULL) +
      theme_minimal(base_size = 12) + theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid = element_blank())
  })
  output$pw_tab <- renderDT(datatable(pw() |> mutate(score = round(score, 2)), rownames = FALSE, filter = "top",
                                      options = list(pageLength = 15, scrollX = TRUE)))

  # ---------------- GEO log2FC
  output$geo_ui <- renderUI({
    if (is.null(geo)) {
      return(tags$div(h4("No GEO results yet"),
                      p("Run ", tags$code("Rscript scripts/geo_log2fc.R"), " from the repository root to download the before/after",
                        "datasets from GEO and write ", tags$code("data/geo_log2fc.csv"), ". Then restart the app.")))
    }
    tagList(fluidRow(column(4, selectInput("geo_c", "Dataset / contrast", unique(paste(geo$gse, geo$contrast, sep = " | ")))),
                     column(4, selectInput("geo_pw", "Highlight gene set", c("none", pathways$pathway))),
                     column(4, numericInput("geo_fdr", "FDR cutoff", .05, 0, 1, .01))),
            plotOutput("volcano", height = "560px"), DTOutput("geo_tab"))
  })
  geo_sel <- reactive({
    req(input$geo_c)
    k <- strsplit(input$geo_c, " | ", fixed = TRUE)[[1]]
    filter(geo, gse == k[1], contrast == k[2])
  })
  output$volcano <- renderPlot({
    d <- geo_sel() |> mutate(sig = padj < input$geo_fdr,
                             hl = input$geo_pw != "none" & gene %in% pw_long$gene[pw_long$pathway == input$geo_pw])
    ggplot(d, aes(log2fc, -log10(pval))) + geom_point(aes(colour = sig), size = .8, alpha = .5) +
      geom_point(data = filter(d, hl), colour = "#5b2a86", size = 2) +
      geom_text(data = filter(d, hl), aes(label = gene), vjust = -0.7, size = 3.2) +
      scale_colour_manual(values = c(`FALSE` = "grey70", `TRUE` = "#b2182b"), name = paste("FDR <", input$geo_fdr)) +
      geom_vline(xintercept = 0, colour = "grey50") + labs(x = "log2 fold change (after vs before)") + theme_minimal(base_size = 13)
  })
  output$geo_tab <- renderDT(datatable(geo_sel() |> arrange(pval) |> mutate(across(where(is.numeric), ~ signif(.x, 3))),
                                       rownames = FALSE, filter = "top", options = list(pageLength = 15)))

  # ---------------- sources
  output$iv_tab <- renderDT(datatable(interventions, rownames = FALSE, options = list(pageLength = 20, scrollX = TRUE)))
  output$st_tab <- renderDT({
    studies |> mutate(url = sprintf('<a href="%s" target="_blank">link</a>', url),
                      pmid = ifelse(is.na(pmid), "", sprintf('<a href="https://pubmed.ncbi.nlm.nih.gov/%s/" target="_blank">%s</a>', pmid, pmid))) |>
      datatable(escape = FALSE, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
  })
}

shinyApp(ui, server)
