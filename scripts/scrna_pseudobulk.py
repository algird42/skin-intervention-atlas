"""Single-cell RNA-seq of psoriasis skin under risankizumab (GSE228421, Francis et al., Nat Commun 2024).

    ~/miniconda3/envs/scrna/bin/python -I scripts/scrna_pseudobulk.py      # run from the repository root
    Rscript scripts/scrna_pseudobulk_de.R                                   # paired pseudobulk DE (edgeR)

Needs: pip install scanpy harmonypy leidenalg igraph scikit-misc "pynndescent<0.6"   (Python >= 3.10;
       pynndescent 0.6+ returns sparse arrays that scanpy 1.11 neighbours cannot read)

GEO holds only the raw (unfiltered) 10x matrices per sample, without cell annotation, so this script:
  1. calls cells (UMI / gene thresholds), removes low-quality cells and Scrublet doublets per sample;
  2. clusters all cells (HVG -> PCA -> Harmony over samples -> Leiden) and annotates clusters with canonical
     markers into the model cell types KCb, KCs, TH17, T, NK, DC, MAC, MAST, NEU, FIB, END, PER, MEL, other;
     keratinocytes and lymphocytes are re-clustered at higher resolution to split KCb/KCs and T/NK;
     TH17 = T cells with IL17A or IL17F UMI > 0;
  3. writes
       data/scrna_lr_expression.csv   ligand/receptor genes of data/lr_pairs.csv per cell type and time point
       data/celltype_abundance.csv    cells per patient x time point x cell type
       data/geo_cache/GSE228421/pseudobulk_counts.csv.gz + pseudobulk_meta.csv  (input of the DE script)
       data/geo_cache/GSE228421/cluster_annotation.csv  (cluster -> type, marker means; for review)
Time points: LS_day0, LS_day3, LS_day14 (lesional, visits V1/V2/V3) and NL_day0 (non-lesional, V1).
"""
import gzip
import os
import re
import sys
import tarfile

import harmonypy
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

GSE = "GSE228421"
INTERVENTION = "risankizumab"
CACHE = os.path.join("data", "geo_cache", GSE)
TAR = os.path.join(CACHE, f"{GSE}_RAW.tar")
RAW = os.path.join(CACHE, "raw")
PROC = os.path.join(CACHE, "cells")

# cell calling / QC (the raw 10x matrices contain every barcode)
MIN_UMI, MIN_GENES, MAX_GENES, MAX_MT = 1000, 300, 8000, 20.0
MIN_CELLS_PB = 20  # pseudobulk groups with fewer cells are skipped
DOUBLET_SCORE = 0.25  # Scrublet score above which a cell is called a doublet (automatic threshold fails here)

TIMEPOINT = {("V1", "L"): "LS_day0", ("V2", "L"): "LS_day3", ("V3", "L"): "LS_day14", ("V1", "NL"): "NL_day0"}

# canonical markers for cluster annotation (first pass, all cells)
MARKERS = {
    "KC": ["KRT5", "KRT14", "KRT1", "KRT10", "KRTDAP", "DMKN", "SFN", "PERP"],
    "Tlym": ["CD3D", "CD3E", "CD2", "TRAC", "IL7R"],
    "NK": ["NKG7", "GNLY", "KLRD1", "KLRF1", "PRF1"],
    "DC": ["CD1C", "CLEC10A", "FCER1A", "CLEC9A", "XCR1", "LAMP3", "CCR7", "CD207", "CD1A", "HLA-DQA1"],
    "MAC": ["CD163", "C1QA", "C1QB", "C1QC", "CD14", "FCGR3A", "MS4A7", "F13A1"],
    "MAST": ["TPSAB1", "TPSB2", "CPA3", "KIT", "HDC"],
    "NEU": ["FCGR3B", "CSF3R", "CXCR2", "S100P", "CMTM2"],
    "FIB": ["COL1A1", "COL1A2", "DCN", "LUM", "PDGFRA", "COL3A1"],
    "END": ["PECAM1", "VWF", "CDH5", "CLDN5", "LYVE1", "PROX1", "CCL21", "TFF3"],
    "PER": ["RGS5", "ACTA2", "MYH11", "TAGLN", "PDGFRB", "NOTCH3"],
    "MEL": ["PMEL", "MLANA", "TYRP1", "DCT", "TYR"],
    "B": ["MS4A1", "CD79A", "JCHAIN", "MZB1", "IGKC"],
    "SWEAT": ["DCD", "SCGB2A2", "SCGB1D2", "MUCL1", "KRT19", "KRT7"],
    "SCHWANN": ["SCN7A", "NRXN1", "S100B", "PLP1", "MPZ"],
}
FIRST_PASS = {"KC": "KC", "Tlym": "LYM", "NK": "LYM", "DC": "DC", "MAC": "MAC", "MAST": "MAST", "NEU": "NEU",
              "FIB": "FIB", "END": "END", "PER": "PER", "MEL": "MEL", "B": "other", "SWEAT": "other",
              "SCHWANN": "other"}
KC_BASAL = ["KRT5", "KRT14", "KRT15", "COL17A1", "CXCL14", "TP63", "MKI67", "TOP2A", "ITGB4", "POSTN"]
KC_SUPRA = ["KRT1", "KRT10", "KRTDAP", "DMKN", "SBSN", "LORICRIN", "LOR", "FLG", "SPRR2A", "KRT2", "CALML5"]
LYM_T = ["CD3D", "CD3E", "CD3G", "TRAC", "CD2", "CD5", "CD28", "IL7R"]
LYM_NK = ["KLRF1", "NCAM1", "FCGR3A", "SH2D1B", "KIR2DL4", "TYROBP", "FCER1G", "NKG7", "GNLY", "XCL1", "KLRD1"]
GATE_GENES = ["PTPRC", "FCGR3B", "CSF3R", "KRT1", "KRT10", "MKI67", "KRT14", "COL1A1", "CD3D"]
IMMUNE = {"Tlym", "NK", "DC", "MAC", "NEU", "B"}
# gates on cluster means of log-normalised expression (checked against the marker tables of this dataset):
#  - immune types need PTPRC > 0.3; NEU also needs mean(FCGR3B, CSF3R) > 0.5 (otherwise S100A8/9-high
#    suprabasal keratinocytes are called neutrophils; real neutrophils are barely captured by 10x);
#  - KC subclusters: KCs if mean(KRT1, KRT10) > 2.5 and MKI67 < 0.5, else KCb (cycling cells -> KCb);
#  - lymphocyte subclusters are NK when the NK score beats the T score and CD3D < 1 (else T, incl. CD8 CTL);
#  - KC / lymphocyte subclusters with mean COL1A1 > 1.5, or lymphocyte subclusters with KRT14 > 3, are
#    doublets / contaminated and go to "other".


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def extract():
    os.makedirs(RAW, exist_ok=True)
    if len([f for f in os.listdir(RAW) if f.endswith("matrix.mtx.gz")]) == 20:
        return
    with tarfile.open(TAR) as t:
        for m in t.getmembers():
            if re.fullmatch(r"GSM\d+_P\d_V\d_N?L\.(barcodes|features|matrix)\.(tsv|mtx)\.gz", m.name):
                t.extract(m, RAW, filter="data")


def samples():
    out = []
    for f in sorted(os.listdir(RAW)):
        m = re.fullmatch(r"(GSM\d+)_(P\d)_(V\d)_(N?L)\.matrix\.mtx\.gz", f)
        if m:
            gsm, pat, visit, les = m.groups()
            out.append(dict(gsm=gsm, patient=pat, visit=visit, lesion=les, timepoint=TIMEPOINT[(visit, les)],
                            prefix=os.path.join(RAW, f[: -len("matrix.mtx.gz")]), sample=f"{pat}_{visit}_{les}"))
    return pd.DataFrame(out)


def read_raw(prefix):
    feats = pd.read_csv(prefix + "features.tsv.gz", sep="\t", header=None)
    bcs = pd.read_csv(prefix + "barcodes.tsv.gz", sep="\t", header=None)[0].values
    with gzip.open(prefix + "matrix.mtx.gz", "rt") as fh:
        line = fh.readline()
        while line.startswith("%"):
            line = fh.readline()
        ng, nb, _ = map(int, line.split())
        e = pd.read_csv(fh, sep=" ", header=None, dtype=np.int32, engine="c").values
    x = sp.csr_matrix((e[:, 2].astype(np.float32), (e[:, 1] - 1, e[:, 0] - 1)), shape=(nb, ng))
    del e
    return x, bcs, feats


def call_cells(s):
    out = os.path.join(PROC, s.sample + ".h5ad")
    if os.path.exists(out):
        return
    x, bcs, feats = read_raw(s.prefix)
    ge = (feats[2] == "Gene Expression").values  # P1-P5 also carry 10 antibody-capture (ADT) features: dropped
    x, feats = x[:, ge], feats[ge]
    umi = np.asarray(x.sum(1)).ravel()
    keep = umi >= MIN_UMI
    a = sc.AnnData(x[keep], obs=pd.DataFrame(index=[f"{s.sample}:{b}" for b in bcs[keep]]),
                   var=pd.DataFrame({"gene_id": feats[0].values}, index=feats[1].values))
    del x
    a.var_names_make_unique()
    a.var["mt"] = a.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
    n0 = a.n_obs
    a = a[(a.obs.n_genes_by_counts >= MIN_GENES) & (a.obs.n_genes_by_counts <= MAX_GENES)
          & (a.obs.pct_counts_mt <= MAX_MT)].copy()
    n1 = a.n_obs
    sc.pp.scrublet(a, threshold=DOUBLET_SCORE, random_state=0)
    a = a[~a.obs.predicted_doublet].copy()
    sc.pp.highly_variable_genes(a, n_top_genes=3000, flavor="seurat_v3")
    for k in ("gsm", "patient", "visit", "lesion", "timepoint", "sample"):
        a.obs[k] = getattr(s, k)
    a.obs = a.obs[["gsm", "patient", "timepoint", "sample", "total_counts", "n_genes_by_counts", "pct_counts_mt",
                   "doublet_score"]]
    a.var = a.var[["gene_id", "highly_variable_rank"]]
    log(f"{s.sample}: barcodes>= {MIN_UMI} UMI {n0}, after QC {n1}, after doublets {a.n_obs}")
    a.write_h5ad(out, compression="gzip")


def group_mean(x, labels):
    """mean of rows of x per label -> DataFrame (labels x columns)"""
    lab = pd.Categorical(labels)
    ind = sp.csr_matrix((np.ones(len(lab)), (lab.codes, np.arange(len(lab)))), shape=(len(lab.categories), len(lab)))
    s = ind @ x
    s = s.toarray() if sp.issparse(s) else s
    return pd.DataFrame(s / np.asarray(ind.sum(1)), index=lab.categories)


def score_clusters(ad, clusters, marker_sets):
    """z-scored (across clusters) mean log-expression per marker set"""
    rows = {}
    for k, genes in marker_sets.items():
        g = [x for x in genes if x in ad.var_names]
        m = group_mean(ad[:, g].X, clusters)
        z = (m - m.mean()) / (m.std() + 1e-9)
        rows[k] = z.mean(1)
    return pd.DataFrame(rows)


def subcluster(ad, mask, key, res):
    sub = sc.AnnData(obs=ad.obs.loc[mask, []].copy(), obsm={"X_harmony": ad.obsm["X_harmony"][mask]})
    sc.pp.neighbors(sub, use_rep="X_harmony", n_neighbors=20, random_state=0)
    sc.tl.leiden(sub, resolution=res, key_added=key, flavor="igraph", n_iterations=2, random_state=0)
    return sub.obs[key].astype(str)


def load_lognorm(sample, genes):
    """cells of one sample, restricted to `genes`, log1p(counts / total * 1e4) with totals over all genes"""
    a = sc.read_h5ad(os.path.join(PROC, sample + ".h5ad"))
    tot = np.asarray(a.X.sum(1)).ravel()
    b = a[:, genes].copy()
    b.X = sp.csr_matrix(sp.diags(1e4 / tot) @ b.X).log1p().astype(np.float32)
    b.layers["counts"] = a[:, genes].X.copy()
    return b


def main():
    extract()
    smp = samples()
    assert len(smp) == 20, smp
    os.makedirs(PROC, exist_ok=True)
    for s in smp.itertuples():
        call_cells(s)

    # ---- the full matrix (~10^5 cells x 36k genes) is never held in memory: cells are joined on a gene subset
    # (HVG + marker / LR / pathway genes); pseudobulk sums are taken sample by sample from the full per-sample files.
    ranks, genes = [], None
    for smpl in smp["sample"]:
        v = sc.read_h5ad(os.path.join(PROC, smpl + ".h5ad"), backed="r").var
        genes = v.index if genes is None else genes.intersection(v.index, sort=False)
        ranks.append(v["highly_variable_rank"].rename(smpl))
    ranks = pd.concat(ranks, axis=1).loc[genes]
    hv_stat = pd.DataFrame({"n": ranks.notna().sum(1), "med": ranks.median(1)}).sort_values(["n", "med"],
                                                                                            ascending=[False, True])
    hvg = [g for g in hv_stat.index[:3000] if not g.startswith(("MT-", "RPL", "RPS"))]
    lr = pd.read_csv(os.path.join("data", "lr_pairs.csv"))
    pw = pd.read_csv(os.path.join("data", "pathways.csv"))
    extra = set(sum(MARKERS.values(), []) + KC_BASAL + KC_SUPRA + LYM_T + LYM_NK + GATE_GENES + list(lr.ligand) + list(lr.receptor)
                + sum((g.split(";") for g in pw.genes), []) + ["IL17A", "IL17F", "CCL27", "KRT15", "IL23A"])
    sub_genes = list(dict.fromkeys(hvg + [g for g in genes if g in extra]))
    ad = sc.concat([load_lognorm(smpl, sub_genes) for smpl in smp["sample"]], join="inner", merge="first")
    for k in ("gsm", "patient", "timepoint", "sample"):
        ad.obs[k] = ad.obs[k].astype(str)
    log(f"all samples: {ad.n_obs} cells; {len(genes)} genes, {len(hvg)} HVG, {ad.n_vars} genes kept in memory")
    log(ad.obs.groupby(["timepoint", "patient"]).size().unstack().to_string())

    # ---- clustering: HVG scaled to unit variance (sparse, no centering; PCA centres implicitly), Harmony, Leiden
    hv = ad[:, hvg].X.copy()
    sd = np.sqrt(np.asarray(hv.power(2).mean(0)).ravel() - np.asarray(hv.mean(0)).ravel() ** 2)
    hv = sp.csr_matrix(hv @ sp.diags(1 / np.maximum(sd, 1e-6)))
    hv.data = np.minimum(hv.data, 10).astype(np.float32)
    hva = sc.AnnData(hv, obs=ad.obs[["sample"]].copy())
    sc.pp.pca(hva, n_comps=40, random_state=0)
    # harmonypy is called directly: its Z_corr is (PCs x cells) in older and (cells x PCs) in newer releases
    z = np.asarray(harmonypy.run_harmony(hva.obsm["X_pca"], hva.obs, "sample", random_state=0).Z_corr)
    ad.obsm["X_harmony"] = z if z.shape[0] == hva.n_obs else z.T
    del hv, hva
    sc.pp.neighbors(ad, use_rep="X_harmony", n_neighbors=20, random_state=0)
    sc.tl.leiden(ad, resolution=1.0, key_added="leiden", flavor="igraph", n_iterations=2, random_state=0)

    # ---- first-pass annotation per cluster
    sc_tab = score_clusters(ad, ad.obs["leiden"].values, MARKERS)
    gm = group_mean(ad[:, GATE_GENES].X, ad.obs["leiden"].values)
    gm.columns = GATE_GENES

    def pick(c):
        for t in sc_tab.loc[c].sort_values(ascending=False).index:
            if t in IMMUNE and gm.loc[c, "PTPRC"] <= 0.3:
                continue
            if t == "NEU" and gm.loc[c, ["FCGR3B", "CSF3R"]].mean() <= 0.5:
                continue
            return t
    best = pd.Series({c: pick(c) for c in sc_tab.index})
    ad.obs["major"] = ad.obs["leiden"].map(best.map(FIRST_PASS)).astype(str)
    ann = sc_tab.round(2).assign(best=best, major=best.map(FIRST_PASS),
                                  n_cells=ad.obs["leiden"].value_counts().reindex(sc_tab.index).values)
    log(ann.join(gm.round(2)).to_string())

    # ---- keratinocytes: basal vs suprabasal
    ad.obs["cell_type_model"] = ad.obs["major"]
    kc = (ad.obs["major"] == "KC").values
    kcl = subcluster(ad, kc, "kc_sub", 1.0)
    s = score_clusters(ad[kc], kcl.values, {"basal": KC_BASAL, "supra": KC_SUPRA})
    g = group_mean(ad[kc][:, GATE_GENES].X, kcl.values)
    g.columns = GATE_GENES
    s = s.join(g[["KRT1", "KRT10", "MKI67", "COL1A1"]])
    kc_type = pd.Series(np.where((s[["KRT1", "KRT10"]].mean(1) > 2.5) & (s.MKI67 < 0.5), "KCs", "KCb"), index=s.index)
    kc_type[s.COL1A1 > 1.5] = "other"
    ad.obs.loc[kc, "cell_type_model"] = kcl.map(kc_type).values
    log(s.round(2).assign(type=kc_type, n=kcl.value_counts().reindex(s.index).values).to_string())

    # ---- lymphocytes: T vs NK; TH17 = T cells with IL17A or IL17F UMI
    ly = (ad.obs["major"] == "LYM").values
    lyl = subcluster(ad, ly, "ly_sub", 1.0)
    s = score_clusters(ad[ly], lyl.values, {"T": LYM_T, "NK": LYM_NK})
    g = group_mean(ad[ly][:, GATE_GENES].X, lyl.values)
    g.columns = GATE_GENES
    s = s.join(g[["CD3D", "KRT14", "COL1A1"]])
    ly_type = pd.Series(np.where((s["NK"] > s["T"]) & (s["NK"] > 0) & (s.CD3D < 1), "NK", "T"), index=s.index)
    ly_type[(s.KRT14 > 3) | (s.COL1A1 > 1.5)] = "other"
    ad.obs.loc[ly, "cell_type_model"] = lyl.map(ly_type).values
    log(s.round(2).assign(type=ly_type, n=lyl.value_counts().reindex(s.index).values).to_string())
    il17 = np.asarray((ad[:, ["IL17A", "IL17F"]].layers["counts"] > 0).sum(1)).ravel() > 0
    ad.obs.loc[(ad.obs["cell_type_model"] == "T").values & il17, "cell_type_model"] = "TH17"
    ad.obs["cell_type_model"] = ad.obs["cell_type_model"].astype(str)

    ann.to_csv(os.path.join(CACHE, "cluster_annotation.csv"))
    ad.obs.drop(columns=["major"]).assign(kc_sub=kcl.reindex(ad.obs_names).values,
                                          ly_sub=lyl.reindex(ad.obs_names).values).to_csv(
        os.path.join(CACHE, "cell_metadata.csv.gz"))
    log(pd.crosstab(ad.obs["cell_type_model"], ad.obs["timepoint"]).to_string())

    # ---- abundance
    ab = (ad.obs.groupby(["cell_type_model", "timepoint", "patient"], observed=True).size().rename("n_cells")
          .reset_index())
    ab["fraction"] = (ab["n_cells"] / ab.groupby(["timepoint", "patient"])["n_cells"].transform("sum")).round(5)
    ab.insert(0, "gse", GSE)
    ab.sort_values(["cell_type_model", "timepoint", "patient"]).to_csv(
        os.path.join("data", "celltype_abundance.csv"), index=False)

    # ---- ligand / receptor expression per cell type x time point (cells pooled over patients)
    lr_all = list(pd.unique(pd.concat([lr.ligand, lr.receptor])))
    lr_genes = [g for g in lr_all if g in ad.var_names]
    if len(lr_genes) < len(lr_all):
        log("LR genes not in the matrix:", sorted(set(lr_all) - set(lr_genes)))
    x = ad[:, lr_genes].X
    key = (ad.obs["cell_type_model"] + "|" + ad.obs["timepoint"]).values
    mean = group_mean(x, key)
    pct = group_mean((x > 0).astype(np.float32), key) * 100
    mean.columns = pct.columns = lr_genes
    meta = ad.obs.assign(key=key).groupby("key").agg(n_cells=("patient", "size"), n_patients=("patient", "nunique"))
    rows = (mean.stack().rename("mean_expr").to_frame().join(pct.stack().rename("pct_expr"))
            .rename_axis(["key", "gene"]).reset_index().join(meta, on="key"))
    rows[["cell_type_model", "timepoint"]] = rows["key"].str.split("|", expand=True)
    rows = rows.assign(gse=GSE, intervention_id=INTERVENTION, mean_expr=rows.mean_expr.round(4),
                       pct_expr=rows.pct_expr.round(2))
    rows[["gse", "intervention_id", "cell_type_model", "timepoint", "gene", "mean_expr", "pct_expr", "n_cells",
          "n_patients"]].sort_values(["cell_type_model", "timepoint", "gene"]).to_csv(
        os.path.join("data", "scrna_lr_expression.csv"), index=False)

    # ---- pseudobulk: sum of raw counts (all genes) per patient x cell type x time point, sample by sample
    ct = ad.obs["cell_type_model"]
    del ad
    cols, pmeta = [], []
    for s in smp.itertuples():
        a = sc.read_h5ad(os.path.join(PROC, s.sample + ".h5ad"))[:, list(genes)]
        lab = pd.Categorical(ct.reindex(a.obs_names).values)
        ind = sp.csr_matrix((np.ones(a.n_obs, dtype=np.float32), (lab.codes, np.arange(a.n_obs))),
                            shape=(len(lab.categories), a.n_obs))
        pb = np.asarray((ind @ a.X).todense()).astype(np.int64)
        n = np.asarray(ind.sum(1)).ravel().astype(int)
        for i, c in enumerate(lab.categories):
            g = f"{s.patient}|{c}|{s.timepoint}"
            pmeta.append(dict(patient=s.patient, cell_type_model=c, timepoint=s.timepoint, n_cells=n[i], group=g))
            if n[i] >= MIN_CELLS_PB:
                cols.append(pd.Series(pb[i], index=genes, name=g))
    pmeta = pd.DataFrame(pmeta)
    pmeta[pmeta.n_cells >= MIN_CELLS_PB].to_csv(os.path.join(CACHE, "pseudobulk_meta.csv"), index=False)
    pd.concat(cols, axis=1).to_csv(os.path.join(CACHE, "pseudobulk_counts.csv.gz"))
    log(f"pseudobulk: {len(cols)} groups with >= {MIN_CELLS_PB} cells (of {len(pmeta)})")


if __name__ == "__main__":
    main()
