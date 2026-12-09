# Paired pseudobulk differential expression per cell type, GSE228421 (risankizumab scRNA-seq).
#
#   Rscript scripts/scrna_pseudobulk_de.R      # after scripts/scrna_pseudobulk.py
#
# Input: data/geo_cache/GSE228421/pseudobulk_counts.csv.gz + pseudobulk_meta.csv (summed raw UMI counts per
# patient x cell type x time point, groups with >= 20 cells). Model per cell type: edgeR quasi-likelihood,
# ~ patient + time on lesional samples (LS_day0, LS_day3, LS_day14) of patients with day 0 and a later time.
# Output: data/celltype_log2fc.csv. All tested genes are kept when the file stays below 50 MB, otherwise
# rows with p < 0.2 plus all rows of the genes in data/lr_pairs.csv and data/pathways.csv.
# Needs: BiocManager::install("edgeR"); install.packages("dplyr")
suppressPackageStartupMessages({
  library(edgeR)
  library(dplyr)
})
gse <- "GSE228421"; intervention <- "risankizumab"
dir <- file.path("data", "geo_cache", gse)
meta <- read.csv(file.path(dir, "pseudobulk_meta.csv"))
cnt <- as.matrix(read.csv(gzfile(file.path(dir, "pseudobulk_counts.csv.gz")), row.names = 1, check.names = FALSE))
stopifnot(identical(colnames(cnt), meta$group))
meta <- meta[grepl("^LS_", meta$timepoint), ]

res <- list()
for (ct in sort(unique(meta$cell_type_model))) {
  a <- meta[meta$cell_type_model == ct, ]
  ok <- a |> group_by(patient) |> filter(any(timepoint == "LS_day0"), n_distinct(timepoint) > 1) |> pull(patient) |> unique()
  a <- a[a$patient %in% ok, ]
  if (length(ok) < 3) { message(ct, ": fewer than 3 paired patients, skipped"); next }
  time <- relevel(factor(sub("^LS_", "", a$timepoint)), "day0"); patient <- factor(a$patient)
  design <- model.matrix(~ patient + time)
  y <- DGEList(cnt[, a$group])
  y <- normLibSizes(y[filterByExpr(y, design), , keep.lib.sizes = FALSE])
  fit <- glmQLFit(estimateDisp(y, design), design, robust = TRUE)
  for (tc in grep("^time", colnames(design), value = TRUE)) {
    tp <- sub("^time", "", tc)
    tt <- topTags(glmQLFTest(fit, coef = tc), n = Inf, sort.by = "none")$table
    n_pair <- length(intersect(a$patient[a$timepoint == "LS_day0"], a$patient[a$timepoint == paste0("LS_", tp)]))
    if (n_pair < 3) { message(ct, " ", tp, "_vs_day0: fewer than 3 paired patients, skipped"); next }
    res[[paste(ct, tp)]] <- data.frame(gse = gse, intervention_id = intervention, cell_type_model = ct,
                                       contrast = paste0(tp, "_vs_day0"), gene = rownames(tt), log2fc = tt$logFC,
                                       pval = tt$PValue, padj = tt$FDR, n_patients = n_pair)
    message(sprintf("%-5s %-14s %d paired patients, %5d genes tested, %4d at FDR<0.05", ct, paste0(tp, "_vs_day0"),
                    n_pair, nrow(tt), sum(tt$FDR < .05)))
  }
}
out <- bind_rows(res) |> mutate(across(c(log2fc, pval, padj), ~ signif(.x, 4))) |>
  arrange(cell_type_model, factor(contrast, c("day3_vs_day0", "day14_vs_day0")))
f <- file.path("data", "celltype_log2fc.csv")
write.csv(out, f, row.names = FALSE)
if (file.size(f) > 50e6) {
  keep_genes <- unique(c(unlist(read.csv(file.path("data", "lr_pairs.csv"))[, c("ligand", "receptor")]),
                         unlist(strsplit(read.csv(file.path("data", "pathways.csv"))$genes, ";"))))
  out <- out |> filter(pval < 0.2 | gene %in% keep_genes)
  write.csv(out, f, row.names = FALSE)
  message("file > 50 MB: kept rows with p < 0.2 plus all rows of LR / pathway genes")
}
message(sprintf("wrote %s: %d rows, %.1f MB", f, nrow(out), file.size(f) / 1e6))
