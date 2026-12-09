# In vitro cytokine stimulation of human skin cells (keratinocytes, fibroblasts): log2 fold change vs matched control.
#
#   Rscript scripts/geo_stimulation.R
#
# Writes data/stimulation_log2fc.csv (gse, cell_type_model, stimulus, dose, time, contrast, gene, log2fc, pval, padj,
# n_rep) and data/stimulation_studies.csv. Downloads go to data/geo_cache/stim (not in git).
# Needs: BiocManager::install(c("GEOquery", "limma", "edgeR", "org.Hs.eg.db")); install.packages(c("dplyr", "readxl"))
#
# Model per dataset x cell type x experiment block: limma (arrays, log2 intensities) or limma-voom (RNA-seq counts),
# ~ donor + group when every donor has a control (paired), otherwise ~ group; each stimulus vs the untreated /
# vehicle control of the same block. One probe per gene (highest mean expression). Monolayer keratinocytes are
# mapped to KCb (none of the datasets used differentiated / organotypic cultures), dermal fibroblasts to FIB.
# Doses and times are taken from the GEO records; NA where GEO does not give them.
suppressPackageStartupMessages({
  library(GEOquery)
  library(limma)
  library(edgeR)
  library(dplyr)
})
options(timeout = 1200)
cache <- file.path("data", "geo_cache", "stim")
dir.create(cache, showWarnings = FALSE, recursive = TRUE)

symbol_col <- function(fd) {
  c <- grep("^(Gene[ ._]?Symbol|GENE_SYMBOL|Symbol|ILMN_Gene)$", names(fd), ignore.case = TRUE, value = TRUE)
  if (!length(c)) stop("no gene symbol column in platform annotation: ", paste(names(fd), collapse = ", "))
  s <- trimws(sub(" ///.*", "", as.character(fd[[c[1]]])))
  u <- unique(s[!is.na(s) & s != ""])
  cur <- suppressMessages(limma::alias2SymbolTable(u, species = "Hs"))   # retired symbols (IL8 -> CXCL8, ...)
  ifelse(is.na(s) | s == "", NA, coalesce(cur[match(s, u)], s))
}
load_array <- function(gse) {
  es <- getGEO(gse, GSEMatrix = TRUE, returnType = "ExpressionSet", destdir = cache)[[1]]
  x <- exprs(es)
  if (max(x, na.rm = TRUE) > 50) x <- log2(pmax(x, 1))
  list(x = x, gene = symbol_col(fData(es)), pd = pData(es), platform = annotation(es))
}

# ---- sample annotation per dataset: gsm, cell, block, donor, stimulus ("control" for controls), dose, time
ANN <- list(
  # Swindell et al. 2013 (BMC Genomics). IL-4/IL-13/IFNa/IFNg/TNF on three donors with paired untreated controls;
  # IL-17A on three other donors with their own unpaired untreated controls (separate block).
  GSE36287 = function(pd) {
    tr <- pd$`treatment:ch1`
    data.frame(gsm = rownames(pd), cell = "KCb",
               block = ifelse(grepl("replicate", pd$title), "IL17A set", "cytokine set"),
               # IL-17A set: controls come from other donors, so every sample is its own donor (unpaired)
               donor = ifelse(grepl("replicate", pd$title), pd$title, sub(".*_subject", "subject", pd$title)),
               stimulus = c(`untreated control` = "control", `IFNa-treated` = "IFNA", `IFNg-treated` = "IFNG",
                            `IL13-treated` = "IL13", `IL17A-treated` = "IL17A", `IL4-treated` = "IL4", `TNF-treated` = "TNF")[tr],
               dose = NA_character_, time = "24h")
  },
  # Nograles et al. 2008 (Br J Dermatol). Three keratinocyte donors, IL-17, IL-22, IFNg or untreated, 24 h.
  GSE12109 = function(pd) {
    data.frame(gsm = rownames(pd), cell = "KCb", block = "all", donor = sub(" .*", "", pd$title),
               stimulus = c(control = "control", IL17 = "IL17A", IL22 = "IL22", IFNg = "IFNG")[pd$`Cytokine:ch1`],
               dose = NA_character_, time = "24h")
  },
  # Chiricozzi et al. 2011 (J Invest Dermatol). Five donors; IL-17 200 ng/ml, TNF 1 or 10 ng/ml, alone or combined, 24 h.
  GSE24767 = function(pd) {
    tr <- pd$`treatment:ch1`
    stim <- case_when(tr == "none" ~ "control", tr == "IL17" ~ "IL17A", grepl("^IL17 \\+", tr) ~ "IL17A+TNF",
                      grepl("TNF", tr) ~ "TNF")
    tnf <- sub(".*?([0-9]+) ?ng/ml TNF.*", "\\1", tr)
    dose <- case_when(stim == "IL17A" ~ "IL-17A 200 ng/ml", stim == "TNF" ~ paste0("TNF ", tnf, " ng/ml"),
                      stim == "IL17A+TNF" ~ paste0("IL-17A 200 + TNF ", tnf, " ng/ml"))
    data.frame(gsm = rownames(pd), cell = "KCb", block = "all", donor = pd$`ID:ch1`, stimulus = stim, dose = dose, time = "24h")
  }
)

res <- list(); studies <- list()
fit_block <- function(y, a, gse, counts = FALSE) {
  a$group <- factor(make.names(a$stimulus_key)); a$group <- relevel(a$group, "control")
  paired <- all(tapply(a$stimulus == "control", a$donor, any)) && n_distinct(a$donor) > 1
  design <- if (paired) model.matrix(~ 0 + group + donor, a) else model.matrix(~ 0 + group, a)
  colnames(design) <- make.names(sub("^group", "", colnames(design)))
  if (counts) {
    d <- DGEList(y); d <- normLibSizes(d[filterByExpr(d, design), , keep.lib.sizes = FALSE])
    fit <- lmFit(voom(d, design), design)
  } else fit <- lmFit(y, design)
  out <- list()
  for (g in setdiff(levels(a$group), "control")) {
    cf <- eBayes(contrasts.fit(fit, makeContrasts(contrasts = paste0(g, " - control"), levels = design)))
    tt <- topTable(cf, number = Inf, sort.by = "none")
    s <- a[a$group == g, ][1, ]
    out[[g]] <- data.frame(gse = gse, cell_type_model = s$cell, stimulus = s$stimulus, dose = s$dose, time = s$time,
                           contrast = paste0(s$stimulus, if (!is.na(s$dose) && grepl("TNF [0-9]", s$dose))
                             paste0(" (TNF ", sub(".*TNF ([0-9]+).*", "\\1", s$dose), " ng/ml)") else "",
                             " ", s$time, " vs control"),
                           gene = rownames(tt), log2fc = tt$logFC, ave = tt$AveExpr, pval = tt$P.Value,
                           padj = tt$adj.P.Val, n_rep = sum(a$group == g))
    message(sprintf("  %-8s %-4s %-30s n=%d vs %d control%s, %5d genes at FDR<0.05", gse, s$cell, out[[g]]$contrast[1],
                    sum(a$group == g), sum(a$group == "control"), if (paired) " (paired)" else "", sum(tt$adj.P.Val < .05)))
  }
  bind_rows(out)
}

# ---- microarrays
for (gse in names(ANN)) {
  arr <- load_array(gse)
  ann <- ANN[[gse]](arr$pd)
  ann <- ann[!is.na(ann$stimulus), ]
  ann$stimulus_key <- ifelse(is.na(ann$dose) | ann$stimulus == "control", ann$stimulus, paste(ann$stimulus, ann$dose))
  for (b in unique(ann$block)) {
    a <- ann[ann$block == b, ]
    x <- arr$x[, a$gsm]
    keep <- !is.na(arr$gene)
    d <- fit_block(x[keep, ], a, gse)
    d$gene <- arr$gene[keep][match(d$gene, rownames(x)[keep])]
    res[[paste(gse, b)]] <- d |> group_by(contrast, gene) |>
      slice_max(ave, n = 1, with_ties = FALSE) |> ungroup()
  }
  studies[[gse]] <- arr$platform
}

# ---- GSE315599 (2026): RNA-seq, fibroblasts and keratinocytes from 4 donors each; vehicle, IL-17A 100 ng/ml,
# TNF 10 ng/ml, IL-17A + TNF, 24 h. Counts are in an xlsx supplementary file.
gse <- "GSE315599"
f <- file.path(cache, "GSE315599_Rawcounts.xlsx")
if (!file.exists(f)) download.file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE315nnn/GSE315599/suppl/GSE315599_Rawcounts.xlsx", f, mode = "wb")
cnt <- as.data.frame(readxl::read_excel(f))
m <- as.matrix(cnt[, -(1:2)]); rownames(m) <- cnt$GeneID
sym <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, sub("\\..*", "", rownames(m)), "SYMBOL", "ENSEMBL"))
m <- rowsum(m[!is.na(sym), ], sym[!is.na(sym)])
cn <- colnames(m)
ann <- data.frame(col = cn, donor = sub(" .*", "", cn), cell = ifelse(grepl("Fibroblast", cn), "FIB", "KCb"),
                  stimulus = case_when(grepl("Vehicle", cn) ~ "control", grepl("TNF \\+ IL-+17A", cn) ~ "IL17A+TNF",
                                       grepl("IL-17A", cn) ~ "IL17A", grepl("TNF", cn) ~ "TNF"), time = "24h")
ann$dose <- c(control = NA, IL17A = "IL-17A 100 ng/ml", TNF = "TNF 10 ng/ml", `IL17A+TNF` = "IL-17A 100 + TNF 10 ng/ml")[ann$stimulus]
ann$stimulus_key <- ann$stimulus
stopifnot(!anyNA(ann$stimulus))
for (ct in unique(ann$cell)) {
  a <- ann[ann$cell == ct, ]
  res[[paste(gse, ct)]] <- fit_block(m[, a$col], a, gse, counts = TRUE)
}

out <- bind_rows(res) |> filter(!is.na(gene), gene != "") |> select(-ave) |>
  mutate(across(c(log2fc, pval, padj), ~ signif(.x, 4))) |> arrange(gse, cell_type_model, contrast, gene)
write.csv(out, file.path("data", "stimulation_log2fc.csv"), row.names = FALSE, quote = FALSE)  # no commas in fields; keeps the file small
message("wrote data/stimulation_log2fc.csv: ", nrow(out), " rows, ", n_distinct(paste(out$gse, out$cell_type_model, out$contrast)), " contrasts")

st <- data.frame(
  gse = c("GSE36287", "GSE12109", "GSE24767", "GSE315599"),
  title = c("Expression data from primary human keratinocytes exposed to cytokines in vitro (IL-4, IL-13, IL-17A, IFN-alpha, IFN-gamma, TNF)",
            "Th17 cytokines interleukin (IL)-17 and IL-22 modulate distinct inflammatory and keratinocyte-response pathways",
            "Integrative responses to IL-17 and TNF-alpha in human keratinocytes account for key inflammatory pathogenic circuits in psoriasis",
            "Primary human fibroblasts and keratinocytes stimulated with IL-17A and/or TNF"),
  citation = c("Swindell WR et al. BMC Genomics 2013 (GEO pubmed_id 22479649)",
               "Nograles KE et al. Br J Dermatol 2008;159:1092-1102",
               "Chiricozzi A et al. J Invest Dermatol 2011;131:677-687",
               "GEO GSE315599 (2026)"),
  pmid = c("22479649", "18684158", "21085185", "41755670"),
  cell_source = c("primary normal human keratinocytes, monolayer, growth-factor starved 24 h",
                  "primary normal human keratinocytes (3 donors)",
                  "primary normal human keratinocytes, Epilife, 80% confluent (5 donors)",
                  "primary dermal fibroblasts (4 donors) and epidermal keratinocytes (4 donors) from plastic surgery skin"),
  stimuli = c("IL-4; IL-13; IFN-alpha; IFN-gamma; TNF; IL-17A", "IL-17; IL-22; IFN-gamma", "IL-17; TNF (1 and 10 ng/ml); IL-17 + TNF",
              "IL-17A; TNF; IL-17A + TNF"),
  doses = c("not given in GEO", "not given in GEO", "IL-17 200 ng/ml; TNF 1 or 10 ng/ml", "IL-17A 100 ng/ml; TNF 10 ng/ml"),
  times = "24h",
  n_per_group = c("3 (IL-17A: 3 vs 3 unpaired controls from other donors)", "3 (paired)", "3-5 (paired by donor)", "4 (paired by donor)"),
  platform = c(studies$GSE36287, studies$GSE12109, studies$GSE24767, "GPL24676 RNA-seq (Illumina NovaSeq 6000)"))
write.csv(st, file.path("data", "stimulation_studies.csv"), row.names = FALSE)
