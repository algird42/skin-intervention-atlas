# Skin Intervention Atlas

A reference database and R Shiny app showing **what actually changes in human skin under treatment**. It covers which cytokines, ligands, receptors and genes go up or down, in which cell types, and how cell-cell communication (CCI) and signalling pathways change. Everything comes from published before/after biopsy studies and public GEO datasets, not from a model, so it can serve as an observed reference for checking intervention models such as SkinSignal. How strong that reference is depends on the row: see *Strength of evidence* below.

Diseases covered: psoriasis, generalized pustular psoriasis, atopic dermatitis and prurigo nodularis. Interventions: anti-IL-17A/F/RA, anti-IL-23, anti-TNF, cyclosporine, JAK/TYK2 inhibitors, anti-IL-36R, dupilumab, tralokinumab, abrocitinib, fezakinumab and nemolizumab. A separate in vitro section covers cytokine stimulation of keratinocytes and fibroblasts.

## Strength of evidence

- **Curated literature table** (`effects.csv`, 251 rows from 21 studies). In 108 rows the cell type was measured in the study itself (scRNA-seq, IHC, sorted cells). In the other 143 rows the biopsy was bulk, and the cell type is inferred from the gene's known source in skin. Of the 21 studies, 7 were read in full text, 13 from the abstract only and 1 from a secondary citation (`source_read` in `studies.csv`). For a cell-type-level check of a model, use only `cell_assignment = measured` (the app's *Only cell types measured in the study* filter).
- **GEO re-analyses** (`geo_log2fc.csv`, `celltype_log2fc.csv`, `stimulation_log2fc.csv`) give gene-level paired statistics computed here from raw public data. Cohorts are small (5–20 patients), so read them as directions and effect sizes rather than relying on FDR alone.

## Run

**Live app:** https://01a25bb1-9194-8671-5d0c-260b7de46725.share.connect.posit.cloud/ (Posit Connect Cloud, redeployed on every push to `main` from `app.R` + `manifest.json` at the repository root; the first load may take a minute).

```r
install.packages(c("shiny", "bslib", "dplyr", "tidyr", "ggplot2", "DT", "scales"))
shiny::runApp()           # from the repository root (or shiny::runApp("app"))
```

The left sidebar holds the shared settings (disease, interventions, cell-type filters). Each tab adds its own options.

| Tab | What it shows |
|---|---|
| **Genes** | Gene × drug heatmap. *Literature*: direction reported in papers (↓/↑/=), split by time since start of treatment (≤ 2, 3–8, ≥ 12 weeks); grey = not reported. *GEO*: paired log2 fold changes per drug and week, * = FDR < 0.05. |
| **Cell-cell communication** | Ligand-receptor graph between cell types, laid out by skin layer. *From literature*: edge colour = observed change of ligand and receptor; dashed purple = the drug neutralises that ligand or receptor; node colour = change in cell abundance (grey = no data). *From scRNA*: ligand × receptor expression score before vs after (risankizumab, GSE228421). |
| **Cell types (scRNA)** | Pseudobulk log2FC per cell type and cell-type fractions over time (risankizumab). |
| **Pathways** | *Activity*: cytokine-response (CytoSig) and pathway (PROGENy) activity per drug and week, per cell type for scRNA, plus in vitro stimulation as a positive control. *Literature vote*: mean direction of pathway genes from papers, for drugs without transcriptome data. |
| **Stimulation (in vitro)** | Responses of cultured keratinocytes and fibroblasts to IL-17A, TNF, IL-17A+TNF, IL-22, IFNG, IFNA, IL-4 and IL-13. *Drug vs stimulation* compares the genes a cytokine induces in vitro with what a drug does in patients. Kept separate from patient data. |
| **Volcano (GEO)** | Volcano plots per dataset and contrast. |
| **Sources** | Interventions and studies with links. |

After changing the app's package dependencies, regenerate `manifest.json` from the repository root with `rsconnect::writeManifest(appPrimaryDoc = "app.R", appFiles = c("app.R", list.files("app", recursive = TRUE, full.names = TRUE), list.files("data", pattern = "\\.(csv|json)$", full.names = TRUE)))`. `deploy/huggingface/` holds a Docker Space alternative (Hugging Face now requires PRO for Docker Spaces).

## Data (`data/`)

| File | Contents |
|---|---|
| `interventions.csv` | Drug → direct target (HGNC) → what it blocks → matching perturbation in SkinSignal Studio. |
| `studies.csv` | Citation, PMID, DOI, design, biopsy timepoints, assay, GEO accession, `source_read` (full text or abstract). |
| `effects.csv` | One row per gene or feature: direction, sign (−1/0/+1), magnitude, timepoint, cell type (`cell_type_model`), `cell_assignment`, and links to model fields and ligand-receptor pairs. `cell_assignment` is `measured` when the study resolved the cell type and `inferred` when the biopsy was bulk and the cell type was assigned from the gene's known source. |
| `intervention_effects.json` | The same records as a nested structure (`skinsignal.intervention_effects/v1`). |
| `lr_pairs.csv` | Curated skin ligand-receptor pairs: sender and receiver cell types, pathway. |
| `pathways.csv` | Gene sets used for the literature view. |
| `geo_log2fc.csv` | Paired log2FC in lesional skin, after vs before. Microarrays come from `scripts/geo_log2fc.R`; RNA-seq GSE171012 (secukinumab) comes from `scripts/geo_rnaseq.R`, with the compartment in `contrast` (`biopsy`, `CD8`, `Teff`, `Treg`). |
| `geo_samples.csv` | Parsed GEO sample annotation: patient, lesional or not, timepoint, excluded or not. |
| `celltype_log2fc.csv` | scRNA-seq GSE228421 (risankizumab): paired pseudobulk per cell type, `day3_vs_day0` and `day14_vs_day0`, lesional only. |
| `scrna_lr_expression.csv` | GSE228421: mean log-normalised expression and % expressing cells for ligand and receptor genes, by cell type and timepoint (`LS_day0`, `LS_day3`, `LS_day14`, `NL_day0`). |
| `celltype_abundance.csv` | GSE228421: number and fraction of cells of each type per patient and timepoint. |
| `stimulation_log2fc.csv` | In vitro: keratinocytes (`KCb`) and fibroblasts (`FIB`) after cytokine stimulation vs matched controls (GSE36287, GSE12109, GSE24767, GSE315599). |
| `stimulation_studies.csv` | Stimulation sources: cells, stimuli, doses, times, replicates, platform. |
| `pathway_activity.csv` | CytoSig and PROGENy activity for every contrast (bulk, cell type, stimulation). |

The curated literature records live in `curation/build.py`. Edit them there, then rebuild with `python curation/build.py data` and check with `python curation/check.py data`. CI (`.github/workflows/check-data.yml`) rebuilds the tables on every push, fails if the committed files differ from the rebuild, and checks ids, cross-references and cell-type codes.

## Recomputing from GEO

```r
BiocManager::install(c("GEOquery", "limma", "edgeR", "org.Hs.eg.db"))
```
```bash
Rscript scripts/geo_log2fc.R inspect   # check how sample annotation is parsed (patient, timepoint, lesional)
Rscript scripts/geo_log2fc.R           # microarrays: GSE31652 ixekizumab, GSE53552 brodalumab, GSE51440 guselkumab, GSE11903 etanercept
Rscript scripts/geo_rnaseq.R           # RNA-seq GSE171012 secukinumab, limma-voom ~ patient + time per compartment
Rscript scripts/geo_stimulation.R      # in vitro stimulation: stimulus vs control, blocked by donor
Rscript scripts/pathway_activity.R     # CytoSig / PROGENy activity; signatures are downloaded into data/geo_cache
```
The paired model for every dataset is limma `~ patient + time`, using lesional samples of the active arm only.

GEO has only raw 10x matrices for scRNA-seq GSE228421 (risankizumab, days 0, 3 and 14; Francis et al. 2024), with no cell annotation. The script therefore does QC, clustering and marker-based annotation itself. The archive is 2.6 GB and peak memory is about 5 GB.
```bash
conda create -n scrna python=3.11 && conda run -n scrna pip install scanpy harmonypy leidenalg igraph scikit-misc "pynndescent<0.6"
conda run -n scrna python -I scripts/scrna_pseudobulk.py   # cells, types, pseudobulk, LR expression, abundance
Rscript scripts/scrna_pseudobulk_de.R                       # edgeR ~ patient + time per cell type
```

**Pathway activity.** For each contrast (drug × time, and also × cell type for scRNA), the gene-level statistic is `sign(log2FC) · z(p)`. A source's activity is the t-value of the slope in `t_gene ~ weight_gene` (univariate linear model, as in decoupleR). The signatures are CytoSig cytokine-response signatures (43 cytokines) and PROGENy pathways (14 pathways, top 500 genes each). A negative value means the genes this cytokine or pathway normally induces went down after treatment. The p-values ignore gene-gene correlation, so read the scores as a ranking.

## Key observations

1. **IL-17A / IL-17RA blockade** (ixekizumab, secukinumab, brodalumab, bimekizumab). Keratinocyte response genes fall first, within 1–2 weeks: `DEFB4A`, `S100A7/8/9`, `LCN2`, `IL19`, `CXCL1`, `CXCL8`, `CCL20`, `IL36G`, `KRT16`. Neutrophils leave the epidermis by week 2. T cells and DCs clear slowly, over 6–12 weeks. TNF barely changes, and mast cells do not change.
2. **Feedback.** After IL-17A blockade, upstream signals also fall: `IL23A`, `IL12B`, `IFNG`, `IL22` and `IL17A/F` themselves. This is the keratinocyte → DC/T-cell loop. The current SkinSignal Studio model does not include it.
3. **IL-23 blockade** (risankizumab, guselkumab). The keratinocyte endpoints are the same. scRNA also shows loss of the inflammatory WNT5A+/IL24+ fibroblast state; these fibroblasts express `IL17RA/RC` and `TNFRSF1A` but not `IL23R`. DC3 cells keep expressing `IL23A`, because the antibody neutralises the ligand but does not remove the producer cell.
4. **TNF blockade** (etanercept). Inflammatory DC products (`IL23A`, `NOS2`) fall first, then the Th17 axis, and Th1 genes (`IFNG`, `MX1`) fall late. CytoSig IL-17A activity is already down at week 1.
5. **Residual disease.** Clinically resolved skin keeps resident αβ T-cell clones that make IL-17A and IL-22 (Matos 2017). After 12 weeks of secukinumab an IFN signature (`OAS1-3`) persists and metallothioneins stay low.
6. **Atopic dermatitis** (dupilumab, tralokinumab, abrocitinib, fezakinumab). Th2 chemokines fall (`CCL17`, `CCL18`, `CCL22`, `CCL26`) and barrier genes rise (`FLG`, `LOR`, `CLDN1`). The Th17/Th22 axis also decreases. With fezakinumab the effect depends on baseline IL-22, so comparisons need stratification.
7. **JAK / TYK2.** The earliest proximal marker is pSTAT1/3 in keratinocytes, which falls on day 1 with tofacitinib.
8. **Drug vs stimulation.** Genes induced by IL-17A+TNF in cultured keratinocytes fall after 12 weeks of secukinumab in patients (Spearman ρ = −0.51 over 916 responsive genes).

## Limitations

- Magnitudes from papers are often given only as percent normalisation of a disease signature. Gene-level values come from the GEO re-analyses.
- For studies with `source_read = abstract`, gene lists are incomplete.
- Small cohorts: scRNA has 5 patients per timepoint and the sorted T-cell RNA-seq has 7–13 pairs, so read directions and p-values rather than FDR alone.
- GSE51440 (guselkumab) does not annotate the treatment arm, so placebo patients could not be removed.
- In the scRNA data, neutrophils are not captured by 10x and Th17 cells are too few for pseudobulk. Ambient RNA may cause weak apparent changes of keratinocyte genes in other cell types.
- In vitro stimulation shows cultured cells, not patient skin. IL-13 in GSE36287 has almost no effect, and IL-22 has only 3 donors.
