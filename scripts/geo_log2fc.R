# Paired log2 fold changes (lesional skin after vs before treatment) from public GEO microarray datasets.
#
#   Rscript scripts/geo_log2fc.R inspect   # print the sample annotation of every dataset, to check the parsing rules below
#   Rscript scripts/geo_log2fc.R           # compute and write data/geo_log2fc.csv + data/geo_samples.csv
#
# Needs: BiocManager::install(c("GEOquery", "limma", "org.Hs.eg.db" [optional, symbol aliases])); install.packages(c("dplyr"))
# Model per dataset: expression ~ patient + time (paired, limma, lesional samples of the drug arm only).
suppressPackageStartupMessages({
  library(GEOquery)
  library(limma)
  library(dplyr)
})
options(timeout = 1200)
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "run"
cache <- file.path("data", "geo_cache")
dir.create(cache, showWarnings = FALSE, recursive = TRUE)

# Parsing rules work on one text string per sample (title + source + all characteristics).
# 'patient' is a regex with one capture group; 'time' maps regex -> label (first match wins); 'drop' removes samples
# (placebo arm, other drugs); optional 'tissue' forces the tissue label when the series does not annotate it.
# Rules were checked against the GEO annotation with `Rscript scripts/geo_log2fc.R inspect` (2026-12-09).
CONFIG <- list(
  # Krueger 2012 (JACI), LY2439821 = ixekizumab. Only the 150 mg and placebo arms are deposited. Repeat biopsies
  # from the same lesion (no tissue field in GEO, so tissue is forced to LS). Weeks 0 and 2; week 6 not deposited.
  list(gse = "GSE31652", intervention = "ixekizumab",
       patient = "(?i)patient: *([0-9]+)",
       time = c("(?i)week ?0\\b" = "baseline", "(?i)week ?2\\b" = "wk2"),
       drop = "(?i)placebo", tissue = "LS"),
  # Russell 2014 (J Immunol). Active doses 140/350/700 mg are pooled (one brodalumab arm); placebo dropped.
  # Pre-dose biopsy has no treatment label, so placebo patients fall out at the pairing step. day 8/15/43 -> wk1/2/6.
  list(gse = "GSE53552", intervention = "brodalumab",
       patient = "(?i)patient: *([A-Za-z0-9]+)",
       time = c("(?i)pre-dose" = "baseline", "(?i)day ?8\\b" = "wk1", "(?i)day ?15\\b" = "wk2", "(?i)day ?43\\b" = "wk6"),
       drop = "(?i)placebo"),
  # Sofen 2014 (JACI), phase 1 single dose. CAVEAT: the deposited annotation does not give the arm (dose / placebo),
  # so placebo patients cannot be removed; the contrasts are a mix of guselkumab doses and a few placebo patients.
  list(gse = "GSE51440", intervention = "guselkumab",
       patient = "(?i)subject: *([0-9-]+)",
       time = c("(?i)baseline" = "baseline", "(?i)week ?1\\b" = "wk1", "(?i)week ?12\\b" = "wk12"),
       drop = "(?i)placebo"),
  # Zaba 2009 (JID), etanercept 50 mg twice weekly, open label (no placebo arm). Responders and
  # non-responders are both kept (treatment effect across all treated patients).
  list(gse = "GSE11903", intervention = "etanercept",
       patient = "(?i)patient: *([A-Za-z0-9]+)",
       time = c("(?i)time ?:? ?0\\b" = "baseline", "(?i)wk1\\b" = "wk1", "(?i)wk2\\b" = "wk2",
                "(?i)wk4\\b" = "wk4", "(?i)wk12\\b" = "wk12"),
       drop = "(?i)placebo")
)

sample_text <- function(pd) {
  cols <- grep("^(title|source_name|characteristics|description)", names(pd), value = TRUE)
  apply(pd[, cols, drop = FALSE], 1, paste, collapse = " | ")
}
tissue_of <- function(txt) ifelse(grepl("(?i)non[- _]?lesion|uninvolved|\\bNL\\b|normal[- ]appearing", txt, perl = TRUE), "NL",
                           ifelse(grepl("(?i)lesion|involved|\\bLS\\b|\\bLES\\b", txt, perl = TRUE), "LS", NA))
time_of <- function(txt, map) {
  out <- rep(NA_character_, length(txt))
  for (rx in names(map)) out[is.na(out) & grepl(rx, txt, perl = TRUE)] <- map[[rx]]
  out
}
symbol_col <- function(fd) {
  c <- grep("^(Gene[ ._]?Symbol|GENE_SYMBOL|Symbol|gene_assignment)$", names(fd), ignore.case = TRUE, value = TRUE)
  if (!length(c)) stop("no gene symbol column in platform annotation: ", paste(names(fd), collapse = ", "))
  s <- as.character(fd[[c[1]]])
  if (c[1] == "gene_assignment") s <- vapply(strsplit(s, " // "), function(x) if (length(x) > 1) x[2] else NA_character_, "")
  s <- trimws(sub(" ///.*", "", s))
  # older platform annotations use retired symbols (IL8, DEFB4, ...): map to current HGNC symbols when possible
  if (requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    u <- unique(s[!is.na(s) & s != ""])
    cur <- suppressMessages(limma::alias2SymbolTable(u, species = "Hs"))
    s <- ifelse(is.na(s) | s == "", s, coalesce(cur[match(s, u)], s))
  }
  s
}

res <- list(); smp <- list()
for (cf in CONFIG) {
  message("== ", cf$gse, " (", cf$intervention, ")")
  es <- getGEO(cf$gse, GSEMatrix = TRUE, returnType = "ExpressionSet", destdir = cache)[[1]]
  pd <- pData(es); txt <- sample_text(pd)
  ann <- data.frame(gse = cf$gse, intervention_id = cf$intervention, gsm = rownames(pd),
                    patient = sub(".*", "", txt), tissue = tissue_of(txt), time = time_of(txt, cf$time),
                    dropped = grepl(cf$drop, txt, perl = TRUE), text = txt, stringsAsFactors = FALSE)
  m <- regmatches(txt, regexec(cf$patient, txt, perl = TRUE))
  ann$patient <- vapply(m, function(x) if (length(x) > 1) x[2] else NA_character_, "")
  if (!is.null(cf$tissue)) ann$tissue <- cf$tissue
  smp[[cf$gse]] <- ann
  if (mode == "inspect") {
    print(table(tissue = ann$tissue, time = ann$time, dropped = ann$dropped, useNA = "ifany"))
    print(head(ann[, c("gsm", "patient", "tissue", "time", "dropped", "text")], 12))
    next
  }
  keep <- with(ann, !dropped & tissue %in% "LS" & !is.na(time) & !is.na(patient))
  a <- ann[keep, ]
  # paired: keep patients that have baseline + at least one later time
  ok_pat <- a |> group_by(patient) |> filter(any(time == "baseline"), n_distinct(time) > 1) |> pull(patient) |> unique()
  a <- a[a$patient %in% ok_pat, ]
  if (length(ok_pat) < 3) { warning(cf$gse, ": fewer than 3 paired patients after parsing; run 'inspect' and fix CONFIG"); next }
  x <- exprs(es)[, a$gsm]
  if (max(x, na.rm = TRUE) > 50) x <- log2(pmax(x, 1))          # series matrix not yet on log scale
  sym <- symbol_col(fData(es))
  time <- relevel(factor(a$time), "baseline"); patient <- factor(a$patient)
  design <- model.matrix(~ patient + time)
  fit <- eBayes(lmFit(x, design))
  for (tc in grep("^time", colnames(design), value = TRUE)) {
    tt <- topTable(fit, coef = tc, number = Inf, sort.by = "none")
    d <- data.frame(gse = cf$gse, intervention_id = cf$intervention, contrast = paste0(sub("^time", "", tc), "_vs_baseline"),
                    gene = sym, log2fc = tt$logFC, ave_expr = tt$AveExpr, pval = tt$P.Value, padj = tt$adj.P.Val,
                    n_patients = n_distinct(a$patient[a$time == sub("^time", "", tc)]))
    d <- d[!is.na(d$gene) & d$gene != "", ]
    d <- d |> group_by(gene) |> slice_max(ave_expr, n = 1, with_ties = FALSE) |> ungroup()   # one probe per gene
    res[[paste(cf$gse, tc)]] <- d
    message(sprintf("   %s: %d genes, %d paired patients, %d at FDR<0.05", tc, nrow(d), d$n_patients[1], sum(d$padj < .05)))
  }
}
# rows of datasets not in CONFIG (e.g. RNA-seq series from scripts/geo_rnaseq.R) are kept
keep_other <- function(f) if (file.exists(f)) { o <- read.csv(f, check.names = FALSE); o[!o$gse %in% sapply(CONFIG, `[[`, "gse"), ] }
write.csv(bind_rows(bind_rows(smp) |> select(-text), keep_other(file.path("data", "geo_samples.csv"))),
          file.path("data", "geo_samples.csv"), row.names = FALSE)
if (mode != "inspect" && length(res)) {
  out <- bind_rows(res) |> select(-ave_expr) |> mutate(across(c(log2fc, pval, padj), ~ signif(.x, 4)))
  write.csv(bind_rows(out, keep_other(file.path("data", "geo_log2fc.csv"))), file.path("data", "geo_log2fc.csv"), row.names = FALSE)
  message("wrote data/geo_log2fc.csv: ", nrow(out), " rows")
}
