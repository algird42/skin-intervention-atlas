# Pathway / cytokine-signalling activity for every contrast (footprint method, decoupleR-style ULM).
#
#   Rscript scripts/pathway_activity.R
#
# Input : data/geo_log2fc.csv (bulk, per drug x time), data/celltype_log2fc.csv (scRNA pseudobulk, per cell type x time)
#         and data/stimulation_log2fc.csv (in vitro cytokine stimulation; level "stimulation", intervention_id = stimulus)
# Output: data/pathway_activity.csv
#
# Per contrast, gene-level statistic t = sign(log2FC) * qnorm(p/2, lower = FALSE) (signed z of the paired test).
# Activity of a source = t-value of the slope in the univariate linear model  t_gene ~ weight_gene  (ULM, as in decoupleR),
# so a negative score means the genes that the cytokine / pathway normally induces went down after treatment.
#   CytoSig : 43 cytokine response signatures (Jiang et al., Nat Methods 2021), all genes, dense weights.
#   PROGENy : 14 signalling pathways (Schubert et al., Nat Commun 2018), top 500 genes per pathway by p-value.
# Only base R + dplyr needed; signature files are downloaded once into data/geo_cache/signatures.
suppressPackageStartupMessages(library(dplyr))
cache <- file.path("data", "geo_cache", "signatures")
dir.create(cache, showWarnings = FALSE, recursive = TRUE)
get <- function(url, f) { p <- file.path(cache, f); if (!file.exists(p)) download.file(url, p, mode = "wb", quiet = TRUE); p }

cs <- read.delim(get("https://raw.githubusercontent.com/data2intelligence/CytoSig/master/CytoSig/signature.centroid",
                     "cytosig_signature.centroid"), check.names = FALSE)
cs <- as.matrix(cs)
load(get("https://raw.githubusercontent.com/saezlab/progeny/master/data/model_human_full.rda", "progeny_model_human_full.rda"))
pg <- model_human_full |> group_by(pathway) |> slice_min(p.value, n = 500, with_ties = FALSE) |> ungroup()
pg_w <- tidyr::pivot_wider(pg |> select(gene, pathway, weight), names_from = pathway, values_from = weight, values_fill = 0)
pg_m <- as.matrix(pg_w[, -1]); rownames(pg_m) <- pg_w$gene

ulm <- function(stat, W, min_genes = 10) {
  g <- intersect(names(stat), rownames(W))
  y <- stat[g]; W <- W[g, , drop = FALSE]
  res <- lapply(colnames(W), function(s) {
    x <- W[, s]; keep <- x != 0 & is.finite(y)
    if (sum(keep) < min_genes) return(NULL)
    f <- summary(lm(y[keep] ~ x[keep]))$coefficients
    if (nrow(f) < 2) return(NULL)
    data.frame(source = s, score = f[2, 3], pval = f[2, 4], n_genes = sum(keep))
  })
  bind_rows(res)
}

contrast_stats <- function(d) {
  d <- d |> filter(!is.na(pval), !is.na(log2fc), pval > 0) |>
    mutate(t = sign(log2fc) * qnorm(pmin(pval, 1) / 2, lower.tail = FALSE)) |>
    group_by(gene) |> slice_max(abs(t), n = 1, with_ties = FALSE) |> ungroup()
  setNames(d$t, d$gene)
}

run <- function(tab, level) {
  keys <- tab |> distinct(across(any_of(c("gse", "intervention_id", "cell_type_model", "contrast"))))
  out <- vector("list", nrow(keys))
  for (i in seq_len(nrow(keys))) {
    k <- keys[i, , drop = FALSE]
    st <- contrast_stats(semi_join(tab, k, by = names(k)))
    if (length(st) < 200) next
    a <- bind_rows(ulm(st, cs) |> mutate(resource = "CytoSig"), ulm(st, pg_m) |> mutate(resource = "PROGENy"))
    out[[i]] <- cbind(k[rep(1, nrow(a)), , drop = FALSE], a, row.names = NULL)
    message(sprintf("%s %s %s: %d genes", k$gse, if ("cell_type_model" %in% names(k)) k$cell_type_model else "bulk", k$contrast, length(st)))
  }
  bind_rows(out) |> mutate(level = level)
}

res <- list()
f1 <- file.path("data", "geo_log2fc.csv")
if (file.exists(f1)) res$bulk <- run(read.csv(f1, stringsAsFactors = FALSE), "bulk") |> mutate(cell_type_model = "tissue")
f2 <- file.path("data", "celltype_log2fc.csv")
if (file.exists(f2)) res$sc <- run(read.csv(f2, stringsAsFactors = FALSE), "celltype")
f3 <- file.path("data", "stimulation_log2fc.csv")   # in vitro stimulation (scripts/geo_stimulation.R)
if (file.exists(f3)) res$stim <- run(read.csv(f3, stringsAsFactors = FALSE) |> mutate(intervention_id = stimulus), "stimulation")
out <- bind_rows(res) |> group_by(level, resource) |> mutate(padj = p.adjust(pval, "BH")) |> ungroup() |>
  mutate(across(c(score, pval, padj), ~ signif(.x, 4))) |>
  select(level, resource, source, gse, intervention_id, cell_type_model, contrast, score, pval, padj, n_genes)
write.csv(out, file.path("data", "pathway_activity.csv"), row.names = FALSE)
message("wrote data/pathway_activity.csv: ", nrow(out), " rows")
