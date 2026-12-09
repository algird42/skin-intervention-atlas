"""Builds the SkinSignal intervention-effects reference base (CSV + JSON) from curated records below.

Every effect row is a claim reported by the cited study (abstract or full text, see studies.source_read).
Nothing here is model output. Cell types: 'measured' = the study resolved the cell (scRNA, IHC, sorted cells);
'inferred' = bulk biopsy, cell assigned from the gene's known main source in skin (flagged so it can be filtered out).
"""
import csv
import json
import sys
from pathlib import Path

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else "out")
OUT.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------- interventions
# model_perturbation uses the Studio's PERTS syntax (kind:target); 'proposed' = not yet in the Studio menu.
INTERVENTIONS = [
    # id, drug, class, direct target (HGNC), what is blocked, diseases, status, model_perturbation, model_fields
    ("ixekizumab", "Ixekizumab", "anti-IL-17A mAb", "IL17A", "IL-17A ligand (IL-17A/A and A/F)", "psoriasis", "approved",
     "block:IL17A-IL17RA", "IL17"),
    ("secukinumab", "Secukinumab", "anti-IL-17A mAb", "IL17A", "IL-17A ligand", "psoriasis", "approved",
     "block:IL17A-IL17RA", "IL17"),
    ("brodalumab", "Brodalumab", "anti-IL-17RA mAb", "IL17RA", "IL-17RA receptor (IL-17A, F, C, E signalling)", "psoriasis", "approved",
     "block:IL17A-IL17RA (+ IL17C/F, proposed)", "IL17"),
    ("bimekizumab", "Bimekizumab", "anti-IL-17A/F mAb", "IL17A;IL17F", "IL-17A and IL-17F ligands", "psoriasis", "approved",
     "block:IL17A-IL17RA (+ IL17F, proposed)", "IL17"),
    ("guselkumab", "Guselkumab", "anti-IL-23 p19 mAb", "IL23A", "IL-23 (p19) ligand", "psoriasis", "approved",
     "block:IL23A-IL23R", "IL23"),
    ("risankizumab", "Risankizumab (BI 655066)", "anti-IL-23 p19 mAb", "IL23A", "IL-23 (p19) ligand", "psoriasis", "approved",
     "block:IL23A-IL23R", "IL23"),
    ("etanercept", "Etanercept", "TNF decoy receptor (TNFR2-Fc)", "TNF;LTA", "soluble TNF and LT-alpha", "psoriasis", "approved",
     "block:TNF-TNFRSF1A", "TNF"),
    ("cyclosporine", "Cyclosporine A", "calcineurin inhibitor", "PPP3CA;PPIA", "NFAT-dependent T-cell cytokine transcription", "psoriasis", "approved",
     "proposed: scale T-cell (TH17,T) cytokine output", "IL17;IL22;IFNG;TNF"),
    ("tofacitinib", "Tofacitinib", "JAK1/3 (>JAK2) inhibitor", "JAK1;JAK3;JAK2", "STAT signalling downstream of IL-23, IL-22, IFN-g, IL-2/7/15 etc.", "psoriasis", "investigational in psoriasis",
     "proposed: partial block of receptor signalling IL23,IL22,IFNG,IL13", "IL23;IL22;IFNG;IL13"),
    ("deucravacitinib", "Deucravacitinib", "allosteric TYK2 inhibitor", "TYK2", "IL-23, IL-12 and type I IFN receptor signalling", "psoriasis", "approved",
     "proposed: block:IL23A-IL23R (+ IL-12, type I IFN)", "IL23"),
    ("spesolimab", "Spesolimab", "anti-IL-36R mAb", "IL1RL2", "IL-36 alpha/beta/gamma receptor", "generalized pustular psoriasis", "approved",
     "proposed: block:IL36G-IL1RL2", ""),
    ("dupilumab", "Dupilumab", "anti-IL-4Ralpha mAb", "IL4R", "IL-4 and IL-13 signalling (type I and II receptors)", "atopic dermatitis", "approved",
     "proposed: block:IL13-IL4R / IL4-IL4R", "IL13"),
    ("tralokinumab", "Tralokinumab", "anti-IL-13 mAb", "IL13", "IL-13 ligand", "atopic dermatitis", "approved",
     "proposed: block:IL13-IL13RA1", "IL13"),
    ("abrocitinib", "Abrocitinib", "JAK1 inhibitor", "JAK1", "STAT signalling downstream of IL-4/13, IL-22, IL-31, IFN-g", "atopic dermatitis", "approved",
     "proposed: partial block of IL13,IL22,IFNG receptor signalling", "IL13;IL22;IFNG"),
    ("fezakinumab", "Fezakinumab", "anti-IL-22 mAb", "IL22", "IL-22 ligand", "atopic dermatitis", "investigational",
     "proposed: block:IL22-IL22RA1", "IL22"),
    ("nemolizumab", "Nemolizumab", "anti-IL-31RA mAb", "IL31RA", "IL-31 receptor", "prurigo nodularis; atopic dermatitis", "approved",
     "proposed: block:IL31-IL31RA", ""),
    ("uvb_or_etanercept_resolved", "NB-UVB or etanercept (clinically resolved lesions)", "phototherapy / anti-TNF", "", "resolution state, not a single target", "psoriasis", "approved",
     "reference for residual TRM after any therapy", "IL17;IL22"),
    ("il17_tnf_in_vitro", "Recombinant IL-17A + TNF (in vitro, keratinocytes)", "cytokine stimulation (gain of function)", "IL17A;TNF", "adds ligand, opposite sign of blockade", "mechanistic", "experimental",
     "inverse of block:IL17A-IL17RA / TNF-TNFRSF1A", "IL17;TNF"),
]

# ---------------------------------------------------------------- studies
# id, short, citation, year, pmid, doi, design, n, disease, timepoints, assay, accession, url, source_read
STUDIES = [
    ("S01", "Krueger 2012", "Krueger JG, et al. IL-17A is essential for cell activation and inflammatory gene circuits in subjects with psoriasis. J Allergy Clin Immunol 2012;130(1).", 2012,
     "22677045", "", "phase 1 RCT, ixekizumab 5-150 mg SC wk 0/2/4 vs placebo", "46", "psoriasis", "baseline, wk 2, wk 6 (array: wk 2, 150 mg)",
     "Affymetrix microarray, RT-PCR, IHC", "GSE31652", "https://pmc.ncbi.nlm.nih.gov/articles/PMC3470466", "full text"),
    ("S02", "Reich 2015", "Reich K, Papp KA, Matheson RT, et al. Evidence that a neutrophil-keratinocyte crosstalk is an early target of IL-17A inhibition in psoriasis. Exp Dermatol 2015;24(7):529-535.", 2015,
     "25828362", "10.1111/exd.12710", "phase 2 RCT, secukinumab IV 3-10 mg/kg vs placebo", "100", "psoriasis", "baseline, wk 2, wk 12",
     "IHC, RT-PCR", "", "https://pmc.ncbi.nlm.nih.gov/articles/PMC4676308", "full text"),
    ("S03", "Liu 2021", "Liu J, Chang HW, Grewal R, et al. Transcriptomic profiling of plaque psoriasis and cutaneous T-cell subsets during treatment with secukinumab. JID Innov 2021;2(3):100094.", 2021,
     "35757784", "10.1016/j.xjidi.2021.100094", "open-label, secukinumab 300 mg; 13 healthy controls", "", "psoriasis", "wk 0, 2, 4, 12",
     "RNA-seq of whole biopsy and sorted skin T-cell subsets (CD8, Teff, Treg); flow cytometry", "GSE171012", "https://pmc.ncbi.nlm.nih.gov/articles/PMC9214344", "full text"),
    ("S04", "Russell 2014", "Russell CB, Rand H, Bigler J, et al. Gene expression profiles normalized in psoriatic skin by [...] brodalumab, a human anti-IL-17 receptor monoclonal antibody. J Immunol 2014;192(8).", 2014,
     "24646743", "10.4049/jimmunol.1301737", "phase 1 RCT, brodalumab single dose vs placebo", "", "psoriasis", "baseline, wk 1, wk 2, wk 6",
     "microarray, histology", "GSE53552", "https://www.ebi.ac.uk/gxa/experiments/E-GEOD-53552", "abstract"),
    ("S05", "Oliver 2022", "Oliver R, Krueger JG, Glatt S, et al. [bimekizumab phase IIa: efficacy, PK, pharmacodynamics and transcriptomics]. Br J Dermatol 2022;186(4):652-663.", 2022,
     "34687214", "10.1111/bjd.20827", "phase 2a RCT, bimekizumab 320 mg wk 0/4 (+/- wk 16)", "49", "psoriasis", "baseline, wk 8, wk 16, wk 28",
     "microarray", "NCT03025542 (no GEO given)", "https://pmc.ncbi.nlm.nih.gov/articles/PMC9303624", "full text"),
    ("S06", "Sofen 2014", "Sofen H, Smith S, Matheson RT, et al. Guselkumab (an IL-23-specific mAb) demonstrates clinical and molecular response in patients with moderate-to-severe psoriasis. J Allergy Clin Immunol 2014;133(4).", 2014,
     "24679469", "", "phase 1 RCT, single dose vs placebo", "", "psoriasis", "baseline, wk 1, wk 12",
     "microarray, IHC, serum", "GSE51440", "https://read.qxmd.com/read/24679469", "abstract"),
    ("S07", "Krueger 2015", "Krueger JG, et al. Anti-IL-23A mAb BI 655066 for treatment of moderate-to-severe psoriasis: safety, efficacy, pharmacokinetics, and biomarker results of a single-rising-dose, randomized, double-blind, placebo-controlled trial. J Allergy Clin Immunol 2015;136(1):116-124.e7.", 2015,
     "25769911", "10.1016/j.jaci.2015.01.018", "phase 1 RCT, single rising dose", "", "psoriasis", "baseline to wk 12 (clinical to wk 66)",
     "microarray", "", "https://www.pubmed.gov/25769911/", "abstract"),
    ("S08", "Francis 2024", "Francis L, et al. Single-cell analysis of psoriasis resolution demonstrates an inflammatory fibroblast state targeted by IL-23 blockade. Nat Commun 2024;15.", 2024,
     "38291032", "10.1038/s41467-024-44994-w", "open-label, risankizumab; scRNA-seq + RNA ISH; re-analysis of guselkumab/ixekizumab bulk data and spatial data", "", "psoriasis", "day 0, day 3, day 14 (scRNA)",
     "scRNA-seq, RNA in situ hybridisation, spatial re-analysis", "GSE228421", "https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10828502/", "full text"),
    ("S09", "Zaba 2007", "Zaba LC, Cardinale I, Gilleaudeau P, et al. Amelioration of epidermal hyperplasia by TNF inhibition is associated with reduced Th17 responses. J Exp Med 2007;204(13):3183-3194.", 2007,
     "18039949", "10.1084/jem.20071094", "open-label, etanercept 50 mg twice weekly", "", "psoriasis", "baseline, wk 1, 2, 4, 12",
     "microarray, RT-PCR, IHC", "GSE11903", "https://rupress.org/jem/article-abstract/204/13/3183/46570", "abstract"),
    ("S10", "Haider 2008", "Haider AS, et al. Identification of cellular pathways of type 1, Th17 T cells, and TNF- and inducible nitric oxide synthase-producing dendritic cells in autoimmune inflammation through pharmacogenomic study of cyclosporine A in psoriasis. J Immunol 2008;180(3).", 2008,
     "18209089", "10.4049/jimmunol.180.3.1913", "open-label, cyclosporine A", "", "psoriasis", "baseline, day 14 (early genes), later",
     "microarray", "", "https://www.pubmed.gov/18209089/", "abstract"),
    ("S11", "Krueger 2016", "Krueger J, et al. Tofacitinib attenuates pathologic immune pathways in patients with psoriasis: a randomized phase 2 study. J Allergy Clin Immunol 2016;137(4):1079-1090.", 2016,
     "27059729", "10.1016/j.jaci.2015.12.1318", "phase 2 RCT, tofacitinib 10 mg BID vs placebo 3:1", "12", "psoriasis", "baseline, day 1, day 3, wk 1, 2, 4, 12",
     "microarray, RT-PCR, IHC (pSTAT1/3)", "NCT01710046", "https://api-pubmed-ncbi.laibokeji.com/27059729", "abstract"),
    ("S12", "Catlett 2022", "Catlett IM, Hu Y, Gao L, Banerjee S, Gordon K, Krueger JG. [deucravacitinib skin biomarker sub-study; see PMID for exact title] J Allergy Clin Immunol 2022;149(6):2010-2020.e8.", 2022,
     "34767869", "", "phase 2 RCT sub-study, dose ranging", "", "psoriasis", "day 1, day 15, day 85",
     "RNA (skin), blood labs", "", "https://www.curehunter.com/public/pubmed34767869.do", "abstract"),
    ("S13", "Spesolimab GPP 2022", "Pustular psoriasis: molecular pathways and effects of spesolimab in generalized pustular psoriasis. J Allergy Clin Immunol 2022;149(4). ", 2022,
     "34678325", "10.1016/j.jaci.2021.09.035", "single-arm phase 1, GPP flare; PPP and healthy controls", "7", "generalized pustular psoriasis", "baseline, wk 1 (+ later)",
     "RNA-seq, IHC, serum", "", "https://vivo.weill.cornell.edu/display/pubid34678325", "abstract"),
    ("S14", "Matos 2017", "Matos TR, O'Malley JT, Lowry EL, et al. Clinically resolved psoriatic lesions contain psoriasis-specific IL-17-producing alpha-beta T cell clones. J Clin Invest 2017;127(11):4031-4041.", 2017,
     "", "10.1172/JCI93396", "biopsies before and after clearance with etanercept or NB-UVB", "", "psoriasis", "active vs clinically resolved",
     "TCR sequencing, flow cytometry, intracellular cytokine staining", "", "https://jci.org/articles/view/93396", "full text"),
    ("S15", "Hamilton 2014", "Hamilton JD, et al. Dupilumab improves the molecular signature in skin of patients with moderate-to-severe atopic dermatitis. J Allergy Clin Immunol 2014;134(6).", 2014,
     "25482871", "10.1016/j.jaci.2014.10.013", "phase 1b RCT, dupilumab 150/300 mg weekly vs placebo", "", "atopic dermatitis", "baseline, wk 4",
     "microarray, RT-PCR, IHC", "", "https://vivo.weill.cornell.edu/display/pubid25482871", "abstract"),
    ("S16", "Guttman-Yassky 2019", "Guttman-Yassky E, et al. Dupilumab progressively improves systemic and cutaneous abnormalities in patients with atopic dermatitis. J Allergy Clin Immunol 2019;143(1).", 2019,
     "30194992", "10.1016/j.jaci.2018.08.022", "RCT, dupilumab 200 mg weekly vs placebo, 16 wk", "54", "atopic dermatitis", "baseline, wk 4, wk 16",
     "microarray, RT-PCR, IHC, serum", "NCT01979016", "https://vivo.weill.cornell.edu/display/pubid30194992", "abstract"),
    ("S17", "Guttman-Yassky 2024a", "Guttman-Yassky E, Kabashima K, Staumont-Salle D, et al. Targeting IL-13 with tralokinumab normalizes type 2 inflammation in atopic dermatitis both early and at 2 years. Allergy 2024;79(6):1560-1572.", 2024,
     "", "", "ECZTRA 1 biopsy sub-study + 2-year extension", "", "atopic dermatitis", "baseline, wk 4, wk 16, 2 years",
     "RNA-seq/arrays, IHC, serum", "", "https://scholars.mssm.edu/en/publications/targeting-il-13-with-tralokinumab-normalizes-type-2-inflammation-/", "abstract"),
    ("S18", "Guttman-Yassky 2024b", "Guttman-Yassky E, Facheris P, Gomez-Arias PJ, et al. Effect of abrocitinib on skin biomarkers in patients with moderate-to-severe atopic dermatitis. Allergy 2024;79(5):1258-1270.", 2024,
     "", "10.1111/all.15969", "phase 2a RCT (JADE MOA), 100/200 mg vs placebo, 12 wk", "46", "atopic dermatitis", "baseline, wk 2, 4, 12",
     "RT-PCR/RNA, IHC", "", "https://scholars.mssm.edu/en/publications/effect-of-abrocitinib-on-skin-biomarkers-in-patients-with-moderat/", "abstract"),
    ("S19", "Brunner 2019", "Brunner PM, Pavel AB, Khattri S, et al. Baseline IL-22 expression in patients with atopic dermatitis stratifies tissue responses to fezakinumab. J Allergy Clin Immunol 2019;143(1).", 2019,
     "30121291", "10.1016/j.jaci.2018.07.028", "phase 2a RCT, fezakinumab vs placebo 2:1", "59", "atopic dermatitis", "baseline, wk 4, wk 12",
     "microarray, IHC", "", "https://vivo.weill.cornell.edu/display/pubid30121291", "abstract"),
    ("S20", "Tsoi 2022", "Tsoi LC, Hacini-Rachinel F, Fogel P, et al. Transcriptomic characterization of prurigo nodularis and the therapeutic response to nemolizumab. J Allergy Clin Immunol 2022;149(4):1329-1339.", 2022,
     "34857395", "10.1016/j.jaci.2021.10.004", "phase 2 RCT biopsy sub-study, nemolizumab 0.5 mg/kg vs placebo", "", "prurigo nodularis", "baseline, wk 12",
     "RNA-seq", "", "https://pmc.ncbi.nlm.nih.gov/articles/PMC8995330", "full text"),
    ("S21", "Chiricozzi 2011", "Chiricozzi A, Guttman-Yassky E, Suárez-Fariñas M, et al. Integrative responses to IL-17 and TNF-alpha in human keratinocytes account for key inflammatory pathogenic circuits in psoriasis. J Invest Dermatol 2011;131(3):677-687.", 2011,
     "21085185", "10.1038/jid.2010.340", "in vitro primary human keratinocytes, IL-17 +/- TNF", "", "mechanistic", "24 h stimulation",
     "microarray, RT-PCR", "", "https://vivo.weill.cornell.edu/display/pubid21085185", "secondary (cited in PMC3830693)"),
]

# ---------------------------------------------------------------- effects
# Field (model_field) and LR (model_lr) links to the SkinSignal Studio vocab.
FIELD = {"IL17A": "IL17", "IL17F": "IL17", "IL22": "IL22", "TNF": "TNF", "IL13": "IL13", "IL4": "IL13", "IFNG": "IFNG",
         "IL23A": "IL23", "IL12B": "IL23"}
LR = {"IL17A": "IL17A-IL17RA", "IL22": "IL22-IL22RA1", "TNF": "TNF-TNFRSF1A", "IL23A": "IL23A-IL23R", "IL12B": "IL23A-IL23R",
      "CXCL8": "CXCL8-CXCR2", "CXCL1": "CXCL8-CXCR2 (same receptor CXCR2)", "CCL20": "CCL20-CCR6", "VEGFA": "VEGFA-KDR",
      "CXCL12": "CXCL12-CXCR4"}
# main skin source used when a bulk study cannot resolve the cell (assignment = inferred)
SRC = {"CD3E": "T", "ITGAX": "DC", "KIT": "MAST", "TPSAB1": "MAST", "CSF3R": "NEU", "MPO": "NEU", "IL17A": "TH17", "IL17F": "TH17", "IL22": "TH17", "IFNG": "T", "IL23A": "DC", "IL12B": "DC", "TNF": "DC;MAC",
       "NOS2": "DC", "CD83": "DC", "LAMP3": "DC", "ITGAX": "DC", "CD1B": "DC", "CD1C": "DC", "ICOS": "T", "CTLA4": "T",
       "GZMB": "T", "IL13": "T;MAST", "IL31": "T", "IL4R": "KCb;KCs;T", "CCL17": "DC", "CCL18": "DC;MAC", "CCL22": "DC",
       "CCL26": "KCb;KCs;FIB", "MMP12": "MAC", "IL36G": "KCs", "IL36A": "KCs", "IL1B": "DC;MAC", "IL1A": "KCb;KCs",
       "SELE": "END", "CD3G": "T", "CD3D": "T", "MMP1": "FIB", "MMP10": "KCb;KCs", "NGF": "KCb;KCs", "LTA": "T", "MX1": "KCb;KCs",
       "CXCL9": "KCb;KCs;MAC", "CXCL10": "KCb;KCs;MAC", "IL2": "T", "IL15": "KCb;MAC"}
KC = "KCb;KCs"

E = []


def add(iv, st, dis, tp, genes, ftype, direction, mag="", cell_rep="", cell=None, assign=None, assay="bulk mRNA", note=""):
    for g in genes.split(","):
        g = g.strip()
        c = cell if cell is not None else SRC.get(g, KC)
        a = assign if assign is not None else "inferred"
        E.append(dict(intervention_id=iv, study_id=st, disease=dis, timepoint=tp, feature=g, feature_type=ftype,
                      direction=direction, magnitude=mag, cell_type_reported=cell_rep, cell_type_model=c,
                      cell_assignment=a, assay=assay, model_field=FIELD.get(g, ""), model_lr=LR.get(g, ""), note=note))


PSO, AD = "psoriasis", "atopic dermatitis"
# --- IL-17A: ixekizumab (S01)
add("ixekizumab", "S01", PSO, "wk 2", "IL19,CXCL8,CXCL1,CCL20,LCN2", "KC response gene / chemokine", "down", ">6-fold (150 mg)",
    note="among the most suppressed of 765 genes changed >2-fold at wk 2")
add("ixekizumab", "S01", PSO, "wk 2", "GZMB", "cytotoxic effector", "down", ">6-fold (150 mg)")
add("ixekizumab", "S01", PSO, "wk 2-6", "CAMP,DEFB4A,S100A7,S100A8", "antimicrobial peptide (protein)", "down",
    "near-normal by wk 6", "keratinocytes (IHC)", KC, "measured", "IHC")
add("ixekizumab", "S01", PSO, "wk 2", "KRT16,DEFB4A", "KC hyperplasia / AMP", "down", "larger than etanercept at same time")
add("ixekizumab", "S01", PSO, "wk 2-6", "IFNG,IL17A,IL17F,IL22,IL23A,IL12B,CXCL10,MX1", "cytokine / IFN response", "down", "dose-dependent",
    note="upstream T-cell and DC cytokines fall after blocking the KC-acting ligand (feedback loop)")
add("ixekizumab", "S01", PSO, "wk 2", "MKI67,KRT16", "cell abundance (Ki67+, K16+ KC)", "down", "", "keratinocytes", KC, "measured", "IHC")
add("ixekizumab", "S01", PSO, "wk 2-6", "CD3E", "cell abundance (CD3+ T)", "down", "p<0.05", "T cells", "T;TH17", "measured", "IHC")
add("ixekizumab", "S01", PSO, "wk 2-6", "ITGAX,LAMP3", "cell abundance (CD11c+, DC-LAMP+ DC)", "down", "p<0.05; marked for DC-LAMP+", "dendritic cells", "DC", "measured", "IHC")
add("ixekizumab", "S01", PSO, "wk 2", "psoriasis transcriptome", "signature", "toward non-lesional", "643/~1200 DEG normalised; mean ~70% improvement", "", "tissue", "measured", "microarray")
# --- secukinumab (S02, S03)
add("secukinumab", "S02", PSO, "wk 2", "CSF3R,MPO", "cell abundance (neutrophils, epidermal microabscesses)", "down",
    "microabscesses 65% -> almost none", "neutrophils", "NEU", "measured", "IHC",
    note="earliest cellular change; neutrophil return at wk 12 preceded relapse")
add("secukinumab", "S02", PSO, "wk 2", "KRT16,DSC2,MKI67", "KC hyperplasia", "down", "", "keratinocytes", KC, "measured", "RT-PCR/IHC")
add("secukinumab", "S02", PSO, "wk 2", "IL17A,IL17F,IFNG", "cytokine", "down")
add("secukinumab", "S02", PSO, "wk 2", "CXCL1,CXCL8", "neutrophil chemokine", "down", "", "", KC)
add("secukinumab", "S02", PSO, "wk 2", "TNF", "cytokine", "unchanged", "limited change",
    note="TNF axis largely untouched by IL-17A blockade early")
add("secukinumab", "S02", PSO, "wk 12", "CD3E,ITGAX", "cell abundance (T cells, CD11c+ DC)", "down (slow)", "still elevated at wk 12",
    "T cells; dendritic cells", None, "measured", "IHC")
add("secukinumab", "S02", PSO, "wk 2-12", "KIT,TPSAB1", "cell abundance (mast cells)", "unchanged", "", "mast cells", "MAST", "measured", "IHC")
add("secukinumab", "S03", PSO, "wk 12", "IL17A,IL17F,IL23A,IL23R,IFNG", "cytokine / receptor", "down to healthy", "no longer different from healthy")
add("secukinumab", "S03", PSO, "wk 12", "MT1A,MT2A,MT1E,MT1M,MT1X", "metallothionein", "persists low", "unresolved at wk 12", "", "tissue", "measured",
    note="residual disease signature despite clinical response")
add("secukinumab", "S03", PSO, "wk 12", "OAS1,OAS2,OAS3", "IFN response", "persists high", "unresolved at wk 12", "", "tissue", "measured")
add("secukinumab", "S03", PSO, "wk 12", "IL17A", "cytokine", "down to healthy", "only significantly raised T-cell gene at baseline",
    "skin CD8+ T cells (sorted)", "TH17", "measured", "RNA-seq sorted cells")
add("secukinumab", "S03", PSO, "wk 12", "GNLY", "cytotoxic effector", "persists high", "", "skin effector T cells (sorted)", "T", "measured", "RNA-seq sorted cells")
add("secukinumab", "S03", PSO, "wk 2", "IL15", "cytokine", "down", "treatment-associated", "skin Tregs (sorted)", "T", "measured", "RNA-seq sorted cells")
add("secukinumab", "S03", PSO, "wk 4-12", "activated memory Teff", "cell abundance (deconvolution)", "down", "significant wk 4 and 12", "", "T", "measured", "deconvolution")
add("secukinumab", "S03", PSO, "wk 4", "M2 macrophage", "cell abundance (deconvolution)", "up (transient)", "", "", "MAC", "measured", "deconvolution")
add("secukinumab", "S03", PSO, "wk 12", "FOXP3 (Treg share of CD4+)", "cell abundance", "down", "significant wk 12", "Tregs (flow)", "T", "measured", "flow cytometry")
add("secukinumab", "S03", PSO, "wk 12", "psoriasis transcriptome", "signature", "toward healthy", "94% of 3,096 disease DEG resolved", "", "tissue", "measured", "RNA-seq")
# --- brodalumab (S04)
add("brodalumab", "S04", PSO, "wk 2-6", "IL17A,IL17F,IL17C", "IL-17 family ligand", "down", "dose-dependent")
add("brodalumab", "S04", PSO, "wk 1-2", "keratinocyte-expressed genes", "signature", "toward non-lesional", "rapid (by wk 2)", "keratinocytes", KC, "inferred", "microarray")
add("brodalumab", "S04", PSO, "wk 6", "T-cell genes", "signature", "toward non-lesional", "slow (~6 wk)", "T cells", "T;TH17", "inferred", "microarray",
    note="ordering: KC response before leukocyte clearance")
add("brodalumab", "S04", PSO, "wk 1", "epidermal hyperplasia", "histology", "down", "within 1 wk", "keratinocytes", KC, "measured", "histology")
# --- bimekizumab (S05)
add("bimekizumab", "S05", PSO, "wk 8", "IL17A,IL17F,IL23A,IL12B,S100A7,CXCL1,CXCL8,CCL20,KRT16,IL17C,IL36G,IL36A,DEFB4A", "cytokine / KC response gene",
    "down to non-lesional", "normalised by wk 8")
add("bimekizumab", "S05", PSO, "wk 8", "psoriasis transcriptome (up genes)", "signature", "toward non-lesional", "81% of 1082 up-probesets reversed; median 97%", "", "tissue", "measured", "microarray")
add("bimekizumab", "S05", PSO, "wk 8", "psoriasis transcriptome (down genes)", "signature", "up toward non-lesional", "60% of 1201 down-probesets restored; median 84%", "", "tissue", "measured", "microarray")
# --- IL-23: guselkumab (S06), risankizumab (S07, S08)
add("guselkumab", "S06", PSO, "wk 12", "psoriasis-associated genes", "signature", "down", "significant vs baseline", "", "tissue", "measured", "microarray")
add("guselkumab", "S06", PSO, "wk 12", "IL17A", "serum protein", "down", "significant", "", "TH17", "inferred", "serum")
add("guselkumab", "S06", PSO, "wk 12", "CD3E,ITGAX", "cell abundance (T cells, DC)", "down", "vs placebo", "T cells; dendritic cells", None, "measured", "IHC")
add("risankizumab", "S07", PSO, "wk 2-12", "IL-23/IL-17 pathway genes", "signature", "down", "correlates with PASI (r=0.73)", "", "tissue", "measured", "microarray")
add("risankizumab", "S08", PSO, "day 14", "WNT5A,IL24,CXCL8", "inflammatory fibroblast state (abundance)", "down", "lesional-only WNT5A+/IL24+ fibroblasts fall",
    "WNT5A+/IL24+ fibroblasts", "FIB", "measured", "scRNA-seq + RNA ISH",
    note="this fibroblast state expresses TNFRSF1A, TNFRSF1B, IL17RA, IL17RC (not IL23R): an indirect target")
add("risankizumab", "S08", PSO, "day 14", "COMP", "fibroblast state (abundance)", "up", "", "COMP+ fibroblasts", "FIB", "measured", "scRNA-seq")
add("risankizumab", "S08", PSO, "day 3", "PI16,CCN5", "fibroblast transcriptional response", "changed (earliest)", "strongest early response", "CCN5+/PI16+ fibroblasts", "FIB", "measured", "scRNA-seq")
add("risankizumab", "S08", PSO, "day 14", "CCL19", "chemokine", "unchanged", "not significant", "fibroblasts", "FIB", "measured", "scRNA-seq")
add("risankizumab", "S08", PSO, "day 14", "IL36G,S100A7,S100A8,S100A9,GJB2,KRT16,KRT17", "IL-17 response / structural gene", "down",
    "", "spinous and supra-spinous keratinocytes", "KCs", "measured", "scRNA-seq")
add("risankizumab", "S08", PSO, "day 14", "CCL27,KRT15", "homeostatic KC gene", "up", "", "basal keratinocytes", "KCb", "measured", "scRNA-seq")
add("risankizumab", "S08", PSO, "day 14", "ID1,CEBPB,STAT1,SERPINB3", "IL-24 target gene", "down", "", "keratinocytes", KC, "measured", "scRNA-seq")
add("risankizumab", "S08", PSO, "day 14", "proliferating keratinocytes", "cell abundance", "down", "", "keratinocytes", KC, "measured", "scRNA-seq")
add("risankizumab", "S08", PSO, "day 14", "IFNG response", "pathway", "unchanged", "minimal effect", "keratinocytes", KC, "measured", "scRNA-seq")
add("risankizumab", "S08", PSO, "day 3", "GZMA,GZMB", "cytotoxic effector", "down", "", "CD8+ TEMRA / CCL5+ T cells", "T", "measured", "scRNA-seq")
add("risankizumab", "S08", PSO, "day 14", "NKG7,KLRB1,IL7R", "T-cell effector / memory gene", "down", "", "CD8+ TEMRA / CCL5+ T cells", "T", "measured", "scRNA-seq")
add("risankizumab", "S08", PSO, "day 14", "IL23A,CXCL3,IL1B,TNFAIP3", "DC cytokine", "up", "DC3 (IL1B+/IL23A+) most responsive", "DC3", "DC", "measured", "scRNA-seq",
    note="paradoxical rise of IL23A in DC3 under p19 blockade (ligand neutralised, producer cell not removed); DC abundance unchanged early")
add("risankizumab", "S08", PSO, "day 14", "CXCL8,S100A7,S100A8,S100A9,VIM,ACTA2,SPARC", "pericyte gene", "down", "", "pericyte 1", "PER", "measured", "scRNA-seq")
add("risankizumab", "S08", PSO, "day 14", "S100A7,S100A8,S100A9,COL4A1,COL4A2", "endothelial gene", "down", "", "PLVAP+/RGCC+ capillaries", "END", "measured", "scRNA-seq")
add("risankizumab", "S08", PSO, "day 14", "IL-17 signalling", "pathway", "down", "", "lymphatic EC; ACKR1+/FABP4+ capillaries", "END", "measured", "scRNA-seq")
# --- TNF: etanercept (S09)
add("etanercept", "S09", PSO, "early (wk 1-2)", "IL23A,IL12B,NOS2", "inflammatory DC product", "down", "early", "TNF/iNOS-producing (Tip) DC", "DC", "inferred",
    note="IL-23 from inflammatory DC falls first; drives fall of Th17 axis")
add("etanercept", "S09", PSO, "early (wk 1-2)", "IL17A,IL22,CCL20,DEFB4A", "Th17 product / KC effector", "down", "early")
add("etanercept", "S09", PSO, "late (wk 12)", "IFNG,LTA,MX1", "Th1 product / IFN response", "down", "late in resolution")
add("etanercept", "S09", PSO, "wk 12", "epidermal hyperplasia", "histology", "down", "", "keratinocytes", KC, "measured", "histology")
# --- cyclosporine (S10)
add("cyclosporine", "S10", PSO, "day 14", "IL12B,IFNG,STAT1", "type 1 pathway", "down", "among 220 early-response genes")
add("cyclosporine", "S10", PSO, "day 14", "IL17A,IL22", "Th17 cytokine", "down", "")
add("cyclosporine", "S10", PSO, "day 14", "S100A12,DEFB4A,IL1B,SERPINB3,LCN2,CCL20", "Th17 downstream gene", "down", "")
add("cyclosporine", "S10", PSO, "day 14", "TNF,NOS2,CD83,IL23A", "inflammatory DC product", "down", "", "TNF/iNOS DC", "DC", "inferred")
# --- tofacitinib (S11)
add("tofacitinib", "S11", PSO, "day 1", "pSTAT1,pSTAT3", "signalling (phospho-protein)", "down", "within 1 day", "keratinocytes", KC, "measured", "IHC",
    note="direct proximal readout of JAK blockade in KC")
add("tofacitinib", "S11", PSO, "day 3", "KRT16", "KC hyperplasia", "down", "-2.74-fold vs baseline", "", KC)
add("tofacitinib", "S11", PSO, "wk 1", "dendritic cells", "cell abundance", "down", "to non-lesional levels", "dendritic cells", "DC", "measured", "IHC")
add("tofacitinib", "S11", PSO, "wk 2", "T cells", "cell abundance", "down", "to non-lesional levels", "T cells", "T", "measured", "IHC")
add("tofacitinib", "S11", PSO, "wk 4-12", "IL17A,IL23A", "IL-23/Th17 pathway", "down", "significant from wk 4")
# --- deucravacitinib (S12)
add("deucravacitinib", "S12", PSO, "day 15-85", "IL-23/Th17 pathway genes", "signature", "toward non-lesional", "dose-dependent", "", "tissue", "measured", "RNA")
add("deucravacitinib", "S12", PSO, "day 15-85", "IFN and IL-12 pathway genes", "signature", "toward non-lesional", "", "", "tissue", "measured", "RNA")
add("deucravacitinib", "S12", PSO, "day 85", "KRT16,DEFB4A", "KC hyperplasia / AMP", "toward non-lesional", "at effective doses")
# --- spesolimab (S13)
add("spesolimab", "S13", "generalized pustular psoriasis", "wk 1", "IL-36 pathway; Th1/Th17; neutrophil mediators; KC-driven inflammation", "signature",
    "down", "", "", "tissue", "measured", "RNA-seq")
add("spesolimab", "S13", "generalized pustular psoriasis", "wk 1+", "IL36G,LCN2", "protein-expressing cells", "down", "", "keratinocytes", KC, "measured", "IHC")
add("spesolimab", "S13", "generalized pustular psoriasis", "wk 1+", "CD3E,ITGAX", "cell abundance (CD3+, CD11c+)", "down", "", "T cells; dendritic cells", None, "measured", "IHC")
# --- resolved lesions (S14)
add("uvb_or_etanercept_resolved", "S14", PSO, "clinically resolved", "IL17A,IL22", "cytokine-producing T cells", "persists",
    "residual oligoclonal alpha-beta clones; ~78% of Vb5.1/Vb9 cells make IL-17A", "resident CD4+ and CD8+ alpha-beta T cells", "TH17", "measured",
    "flow cytometry / TCR-seq", note=">93% of unique T-cell clones removed, pathogenic clones remain: source term for relapse")
# --- dupilumab (S15, S16)
add("dupilumab", "S15", AD, "wk 4", "KRT16,MKI67", "KC hyperplasia", "down", "300 mg weekly")
add("dupilumab", "S15", AD, "wk 4", "CD1B,CD1C", "DC marker", "down", "")
add("dupilumab", "S15", AD, "wk 4", "CCL17,CCL18,CCL22,CCL26", "Th2 chemokine", "down", "")
add("dupilumab", "S15", AD, "wk 4", "IFNG", "Th1 cytokine", "unchanged", "not significant")
add("dupilumab", "S15", AD, "wk 4", "AD transcriptome", "signature", "toward non-lesional", "up-genes -65%, down-genes +32% (300 mg)", "", "tissue", "measured", "microarray")
add("dupilumab", "S16", AD, "wk 16", "IL13,IL31,CCL17,CCL18,CCL26", "Th2 cytokine / chemokine", "down", "")
add("dupilumab", "S16", AD, "wk 16", "KRT16,MKI67", "KC hyperplasia", "down", "")
add("dupilumab", "S16", AD, "wk 16", "ICOS,ITGAX,CTLA4", "T-cell / DC activation", "down", "")
add("dupilumab", "S16", AD, "wk 16", "IL17A,IL22,S100A7,S100A8,S100A9", "Th17/Th22 axis", "down", "")
add("dupilumab", "S16", AD, "wk 16", "FLG,LOR,CLDN1,ELOVL3", "barrier / differentiation / lipid", "up", "")
add("dupilumab", "S16", AD, "wk 4 / 16", "AD transcriptome", "signature", "toward non-lesional", "68.8% (wk 4), 110.8% (wk 16) vs placebo -10.5% / 55.0%", "", "tissue", "measured", "microarray")
# --- tralokinumab (S17)
add("tralokinumab", "S17", AD, "2 years", "IL4R,IL31,CCL17,CCL26", "Th2 axis", "down", "")
add("tralokinumab", "S17", AD, "2 years", "IFNG", "Th1 cytokine", "down", "")
add("tralokinumab", "S17", AD, "2 years", "IL22,S100A7,S100A8,S100A9", "Th17/Th22 axis", "down", "")
add("tralokinumab", "S17", AD, "2 years", "CLDN1,LOR", "barrier", "up", "")
add("tralokinumab", "S17", AD, "wk 16", "LOR", "barrier protein coverage", "up", "", "keratinocytes", KC, "measured", "IHC")
add("tralokinumab", "S17", AD, "wk 16 / 2 years", "AD transcriptome", "signature", "toward non-lesional", "39% (wk 16), 85% (2 y); placebo -15%", "", "tissue", "measured", "RNA")
# --- abrocitinib (S18)
add("abrocitinib", "S18", AD, "wk 2-12", "MMP12,KRT16,S100A8,S100A9,S100A12", "inflammation / hyperplasia / Th22", "down", "200 mg: wk 2,4,12; 100 mg: wk 4,12")
add("abrocitinib", "S18", AD, "wk 2-12", "CCL18", "Th2 chemokine", "down", "200 mg: wk 2,4,12")
add("abrocitinib", "S18", AD, "wk 12", "CCL17", "Th2 chemokine", "down", "200 mg only")
add("abrocitinib", "S18", AD, "wk 12", "CCL26", "Th2 chemokine", "unchanged", "not significant")
# --- fezakinumab (S19)
add("fezakinumab", "S19", AD, "wk 12", "CXCL9,CCL18,CCL22,CCL20,DEFB4A,IL22,S100A7", "Th1 / Th2 / Th17 / Th22 axes", "down",
    "significant only in IL-22-high patients", note="response depends on baseline IL22 level (stratify before comparing)")
add("fezakinumab", "S19", AD, "wk 12", "AD transcriptome", "signature", "toward non-lesional", "65.5% vs 13.9% placebo; IL-22-high: 139.4%", "", "tissue", "measured", "microarray")
# --- nemolizumab (S20)
add("nemolizumab", "S20", "prurigo nodularis", "wk 12", "IL22,STAT1,STAT3,IL1B,IL1A,IL36G,IL36A,DEFB4A,CD3G,CD3D,MMP1,MMP10,NGF", "inflammatory / KC response", "down to non-lesional",
    "IL22 and IL36A/G strongest drug-specific effect")
add("nemolizumab", "S20", "prurigo nodularis", "wk 12", "IL-4/IL-13 signalling; cell cycle; KC differentiation", "pathway", "down", "absent in placebo", "", "tissue", "measured", "RNA-seq")
# --- in vitro gain of function (S21): the sign is opposite to blockade
add("il17_tnf_in_vitro", "S21", "mechanistic", "24 h", "DEFB4A,S100A7,LCN2", "KC antimicrobial / inflammatory gene", "up (synergy IL-17+TNF)",
    "synergistic > additive", "primary human keratinocytes", KC, "measured", "in vitro microarray/RT-PCR")

# ---------------------------------------------------------------- write
def write(name, rows, cols):
    with open(OUT / name, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(cols)
        for r in rows:
            w.writerow([r[c] for c in cols] if isinstance(r, dict) else r)


IC = ["intervention_id", "drug", "drug_class", "direct_target_genes", "blocks", "diseases", "status", "model_perturbation", "model_fields"]
SC = ["study_id", "short", "citation", "year", "pmid", "doi", "design", "n", "disease", "timepoints", "assay", "accession", "url", "source_read"]
EC = ["effect_id", "intervention_id", "study_id", "disease", "timepoint", "feature", "feature_type", "direction", "sign", "magnitude",
      "cell_type_reported", "cell_type_model", "cell_assignment", "assay", "model_field", "model_lr", "note"]
def sign(d):
    if d.startswith(("down", "toward")):
        return -1
    if d.startswith("up"):
        return 1
    if d.startswith(("unchanged", "persists")):
        return 0
    return ""


for i, e in enumerate(E, 1):
    e["effect_id"] = f"E{i:03d}"
    e["sign"] = sign(e["direction"])

iv_ids = {r[0] for r in INTERVENTIONS}
st_ids = {r[0] for r in STUDIES}
bad = [e for e in E if e["intervention_id"] not in iv_ids or e["study_id"] not in st_ids]
assert not bad, bad

write("interventions.csv", INTERVENTIONS, IC)
write("studies.csv", STUDIES, SC)
write("effects.csv", E, EC)

# nested JSON for the model: intervention -> effects grouped by study, with study metadata inline
studies = {s[0]: dict(zip(SC, s)) for s in STUDIES}
doc = {"schema": "skinsignal.intervention_effects/v1",
       "note": "Observed effects reported in human skin studies (not model output). direction is lesional-after vs lesional-before unless stated.",
       "cell_type_codes": ["KCb", "KCs", "TH17", "T", "NK", "DC", "MAC", "NEU", "MAST", "FIB", "END", "PER", "tissue"],
       "interventions": []}
for r in INTERVENTIONS:
    d = dict(zip(IC, r))
    eff = [e for e in E if e["intervention_id"] == d["intervention_id"]]
    d["studies"] = [studies[s] for s in sorted({e["study_id"] for e in eff})]
    d["effects"] = [{k: v for k, v in e.items() if k != "intervention_id"} for e in eff]
    doc["interventions"].append(d)
(OUT / "intervention_effects.json").write_text(json.dumps(doc, ensure_ascii=False, indent=1), encoding="utf-8")
print(len(INTERVENTIONS), "interventions,", len(STUDIES), "studies,", len(E), "effect rows ->", OUT)
