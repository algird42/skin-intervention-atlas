# Paired log2 fold changes from public GEO RNA-seq count tables (lesional skin after vs before treatment).
#
#   Rscript scripts/geo_rnaseq.R
#
# Replaces the rows of the datasets below in data/geo_log2fc.csv and data/geo_samples.csv (rows of other
# datasets, e.g. the microarray series from scripts/geo_log2fc.R, are kept).
# Needs: BiocManager::install(c("GEOquery", "limma", "edgeR", "org.Hs.eg.db")); install.packages("dplyr")
#
# GSE171012 (Liu et al., JID Innov 2021): secukinumab 300 mg, open label. RNA-seq of whole lesional biopsies
# ("biopsy") and of FACS-sorted skin T cells (CD8, Teff = CD4 non-Treg, Treg) at weeks 0, 2, 4, 12; healthy
# controls are not used. Only samples flagged "used for analysis: TRUE" by the authors are kept.
# Model per compartment: limma-voom, ~ patient + time (paired), lesional samples, patients with baseline plus
# at least one later time point. Contrast names carry the compartment: "<compartment> wkN_vs_baseline".
suppressPackageStartupMessages({
  library(GEOquery)
  library(limma)
  library(edgeR)
  library(dplyr)
})
options(timeout = 1200)
cache <- file.path("data", "geo_cache")
dir.create(cache, showWarnings = FALSE, recursive = TRUE)

gse <- "GSE171012"; intervention <- "secukinumab"
counts_url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE171nnn/GSE171012/suppl/GSE171012_CountData_SecukinumabPsoRnaSeq_20210324.tsv.gz"
counts_file <- file.path(cache, basename(counts_url))
if (!file.exists(counts_file)) download.file(counts_url, counts_file, mode = "wb")

pd <- pData(getGEO(gse, GSEMatrix = TRUE, returnType = "ExpressionSet", destdir = cache)[[1]])
time_map <- c(Psoriasis_PreTreatment = "baseline", Psoriasis_SecukinumabTreatmentWeek2 = "wk2",
              Psoriasis_SecukinumabTreatmentWeek4 = "wk4", Psoriasis_SecukinumabTreatmentWeek12 = "wk12")
comp_map <- c(bulk = "biopsy", CD8 = "CD8", Teff = "Teff", Treg = "Treg")
ann <- data.frame(gse = gse, intervention_id = intervention, gsm = rownames(pd), title = pd$title,
                  patient = pd$`subject id:ch1`, compartment = unname(comp_map[pd$`cell type:ch1`]),
                  tissue = ifelse(pd$`tissue:ch1` == "lesion", "LS", "healthy"),
                  time = unname(time_map[pd$`clinical status:ch1`]),
                  used = pd$`used for analysis:ch1` == "TRUE")
ann$dropped <- is.na(ann$time) | ann$tissue != "LS" | !ann$used

cnt <- read.delim(gzfile(counts_file), check.names = FALSE, row.names = 1)
stopifnot(all(ann$title %in% colnames(cnt)))
# Ensembl (versioned) -> HGNC symbol; counts of IDs that share a symbol are summed
ens <- sub("\\..*", "", rownames(cnt))
sym <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, ens, "SYMBOL", "ENSEMBL", multiVals = "first"))
keep_g <- !is.na(sym)
cnt <- rowsum(as.matrix(cnt[keep_g, ]), sym[keep_g])
message(gse, ": ", nrow(cnt), " genes with a symbol, ", ncol(cnt), " samples")

res <- list()
for (comp in unname(comp_map)) {
  a <- ann[!ann$dropped & ann$compartment == comp, ]
  ok_pat <- a |> group_by(patient) |> filter(any(time == "baseline"), n_distinct(time) > 1) |> pull(patient) |> unique()
  a <- a[a$patient %in% ok_pat, ]
  ann$dropped[ann$gsm %in% setdiff(ann$gsm[!ann$dropped & ann$compartment == comp], a$gsm)] <- TRUE
  y <- DGEList(cnt[, a$title])
  time <- relevel(factor(a$time), "baseline"); patient <- factor(a$patient)
  design <- model.matrix(~ patient + time)
  y <- calcNormFactors(y[filterByExpr(y, design), , keep.lib.sizes = FALSE])
  fit <- eBayes(lmFit(voom(y, design), design))
  message(sprintf("== %s: %d samples, %d patients, %d genes after filterByExpr", comp, ncol(y), length(ok_pat), nrow(y)))
  for (tc in grep("^time", colnames(design), value = TRUE)) {
    tp <- sub("^time", "", tc)
    tt <- topTable(fit, coef = tc, number = Inf, sort.by = "none")
    n_pair <- length(intersect(a$patient[a$time == "baseline"], a$patient[a$time == tp]))
    res[[paste(comp, tp)]] <- data.frame(gse = gse, intervention_id = intervention,
                                         contrast = paste0(comp, " ", tp, "_vs_baseline"), gene = rownames(tt),
                                         log2fc = tt$logFC, pval = tt$P.Value, padj = tt$adj.P.Val, n_patients = n_pair)
    message(sprintf("   %s: %d paired patients, %d genes at FDR<0.05", tp, n_pair, sum(tt$adj.P.Val < .05)))
  }
}
out <- bind_rows(res) |> mutate(across(c(log2fc, pval, padj), ~ signif(.x, 4)))
# keep the contrast order wk2, wk4, wk12 within each compartment
out <- out[order(match(sub(" .*", "", out$contrast), comp_map),
                 match(sub(".* (wk[0-9]+)_.*", "\\1", out$contrast), c("wk2", "wk4", "wk12"))), ]

f <- file.path("data", "geo_log2fc.csv")
old <- if (file.exists(f)) read.csv(f, check.names = FALSE) else NULL
write.csv(bind_rows(old[old$gse != gse, ], out), f, row.names = FALSE)
message("data/geo_log2fc.csv: ", nrow(out), " rows for ", gse)

f <- file.path("data", "geo_samples.csv")
old <- if (file.exists(f)) read.csv(f, check.names = FALSE) else NULL
smp <- ann |> transmute(gse, intervention_id, gsm, patient, tissue, time = paste(compartment, time), dropped)
write.csv(bind_rows(old[old$gse != gse, ], smp), f, row.names = FALSE)
