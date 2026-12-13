#!/usr/bin/env python3
"""12_supplementary_tables.py - build Supplementary_Tables_S1-S6.xlsx

Six sheets (Table S1-S6) from the analysis result TSVs:
  S1 full random-effects meta-analysis (23,870 genes)
  S2 WGCNA module-trait correlations + tan-module hub genes
  S3 complete consensus candidate ranking (21,788 genes)
  S4 STS promoter motif counts/presence + genome-wide motif enrichment
  S5 GO enrichment, KEGG enrichment, grape-to-Arabidopsis best-hit mapping
  S6 robustness analyses (steps 13a-13d)
"""
import os
import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Border, Side, Alignment
from openpyxl.utils import get_column_letter

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(BASE, "results")
OUT = os.path.join(BASE, "results", "12_supplementary_tables", "Supplementary_Tables_S1-S6.xlsx")
os.makedirs(os.path.dirname(OUT), exist_ok=True)

TITLE_FONT = Font(bold=True, size=11)
SECTION_FONT = Font(bold=True, italic=True, size=10)
HEADER_FONT = Font(bold=True, size=10)
HEADER_FILL = PatternFill("solid", fgColor="DCE6F1")
THIN = Side(style="thin", color="9BB7D4")
HEADER_BORDER = Border(bottom=Side(style="medium", color="4472C4"))
WRAP = Alignment(wrap_text=True, vertical="top")

SCI = {"p", "p (one-sided)", "p (two-sided)", "FDR", "FDR (BH)", "E-value"}
THREE = {"Pooled β (log2 FC)", "SE", "z", "95% CI lower", "95% CI upper", "I²",
         "r with stress trait", "kME", "Meta score", "WGCNA score", "ML score",
         "Consensus score", "Odds ratio", "Query coverage"}
ONE_DP = {"% set", "% background", "% target", "Identity (%)"}
INT_COLS = {"k (studies)", "RNA-seq studies", "Microarray studies", "Rank",
            "Evidence streams (k)", "n set", "n background", "Hits in set",
            "Hits in background", "n target"}


def clean(df):
    """NaN -> None; +/-inf -> 'Inf'."""
    return df.astype(object).where(pd.notna(df), None)


def write_table(ws, df, title, start_row=1, section=None, number_headers=True):
    """Write a titled table; returns next free row."""
    r = start_row
    if section:
        ws.cell(row=r, column=1, value=section).font = SECTION_FONT
        r += 1
    header_row = r
    for j, col in enumerate(df.columns, start=1):
        c = ws.cell(row=r, column=j, value=str(col))
        c.font = HEADER_FONT
        c.fill = HEADER_FILL
        c.border = HEADER_BORDER
    r += 1
    first_data = r
    df = clean(df)
    for _, row in df.iterrows():
        for j, col in enumerate(df.columns, start=1):
            v = row[col]
            if v is None:
                continue
            if isinstance(v, float) and not np.isfinite(v):
                v = "Inf"
            c = ws.cell(row=r, column=j, value=v)
            h = str(col)
            if h in SCI and isinstance(v, (int, float)):
                c.number_format = "0.00E+00"
            elif h in THREE and isinstance(v, (int, float)):
                c.number_format = "0.000"
            elif h in ONE_DP and isinstance(v, (int, float)):
                c.number_format = "0.0"
            elif h in INT_COLS and isinstance(v, (int, float)):
                c.number_format = "0"
        r += 1
    return header_row, first_data, r  # next free row = r


def finish_sheet(ws, title, ncols, title_height=42, freeze="A3", filter_row=None,
                 filter_span=None):
    ws.cell(row=1, column=1, value=title).font = TITLE_FONT
    ws.cell(row=1, column=1).alignment = WRAP
    ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=ncols)
    ws.row_dimensions[1].height = title_height
    ws.freeze_panes = freeze
    if filter_row and filter_span:
        ws.auto_filter.ref = f"A{filter_row}:{get_column_letter(filter_span)}{filter_row}"
    # column widths from content
    for col_cells in ws.columns:
        letter = get_column_letter(col_cells[0].column)
        if letter in ws.column_dimensions and ws.column_dimensions[letter].width:
            continue
        width = 9
        for c in list(col_cells)[:4000]:
            if c.value is None:
                continue
            width = max(width, min(len(str(c.value)) + 2, 46))
        ws.column_dimensions[letter].width = min(width, 46)


wb = Workbook()

# ---------------------------------------------------------------- Table S1
s1 = pd.read_csv(os.path.join(R, "04_meta", "meta_effects.tsv"), sep="\t")
s1 = s1.rename(columns={
    "gene_id": "Gene ID", "n_studies": "k (studies)",
    "n_rnaseq": "RNA-seq studies", "n_array": "Microarray studies",
    "beta": "Pooled β (log2 FC)", "se": "SE", "zval": "z", "pval": "p",
    "ci_lb": "95% CI lower", "ci_ub": "95% CI upper", "I2": "I²",
    "fdr": "FDR (BH)"})
ws = wb.active
ws.title = "Table S1"
hr, dr, _ = write_table(ws, s1, None, start_row=2)
finish_sheet(ws,
    "Table S1. Full random-effects meta-analysis results for all 23,870 genes "
    "estimated in at least three studies. Per-gene pooled log2 fold change (β), "
    "standard error (SE), z value, p value, 95% confidence interval, between-study "
    "heterogeneity (I²) and Benjamini–Hochberg FDR; k is the number of contributing "
    "studies (REML, metafor).",
    s1.shape[1], title_height=44, freeze="A3", filter_row=hr, filter_span=s1.shape[1])

# ---------------------------------------------------------------- Table S2
mt = pd.read_csv(os.path.join(R, "05_wgcna", "module_trait_corr.tsv"), sep="\t")
mt = mt.rename(columns={mt.columns[0]: "Module", "r_induced": "r with stress trait"})
mt["Module"] = mt["Module"].str.replace("^ME", "", regex=True)
mt = mt.sort_values("r with stress trait", ascending=False).reset_index(drop=True)

hub = pd.read_csv(os.path.join(R, "05_wgcna", "sts_module_hub_genes.tsv"), sep="\t")
rank = pd.read_csv(os.path.join(R, "07_grn", "final_candidate_ranking.tsv"), sep="\t",
                   index_col=0)
sym = rank["symbol"].dropna()
hub.insert(1, "Symbol", hub["gene_id"].map(sym))
hub = hub.rename(columns={"gene_id": "Gene ID", "module": "Module",
                          "kME_target": "kME"})
hub["Symbol"] = hub["Symbol"].where(hub["Symbol"].notna(), None)
hub = hub[["Gene ID", "Symbol", "Module", "kME"]]

ws = wb.create_sheet("Table S2")
hrA, drA, nxt = write_table(ws, mt, None, start_row=3,
    section="A. Module eigengene–stress (treated vs control) trait correlations, Pearson r")
hrB, drB, _ = write_table(ws, hub, None, start_row=nxt + 2,
    section="B. Hub genes of the STS-enriched tan module, ranked by module membership (kME)")
finish_sheet(ws,
    "Table S2. Weighted gene co-expression network analysis (WGCNA) outputs. "
    "(A) Correlations between module eigengenes and the binary stress trait; "
    "(B) hub genes of the STS-enriched tan module ranked by module membership (kME).",
    max(mt.shape[1], hub.shape[1]), title_height=42, freeze=f"A{drA}")

# ---------------------------------------------------------------- Table S3
s3 = pd.read_csv(os.path.join(R, "07_grn", "final_candidate_ranking.tsv"),
                 sep="\t", index_col=0)
s3 = s3.reset_index().rename(columns={"index": "Gene ID"})
s3.insert(0, "Rank", range(1, len(s3) + 1))
s3["is_TF"] = np.where(s3["is_TF"].astype(str).str.lower().eq("true"), "TF", None)
s3 = s3.rename(columns={
    "symbol": "Symbol", "is_TF": "TF annotation", "meta": "Meta score",
    "wgcna": "WGCNA score", "ml": "ML score", "n_pools": "Evidence streams (k)",
    "consensus": "Consensus score"})
s3 = s3[["Rank", "Gene ID", "Symbol", "TF annotation", "Meta score",
         "WGCNA score", "ML score", "Evidence streams (k)", "Consensus score"]]
ws = wb.create_sheet("Table S3")
hr, dr, _ = write_table(ws, s3, None, start_row=2)
finish_sheet(ws,
    "Table S3. Complete consensus candidate ranking for the 21,788-gene "
    "machine-learning universe. Scores are separately scaled to 0–1 for the "
    "meta-analysis, WGCNA and machine-learning evidence streams; “Evidence "
    "streams (k)” is the number of streams supporting each gene, and the "
    "consensus score is the multiplicity-weighted mean (0.5 + 0.25k) of the "
    "available streams. “TF” marks genes in the descriptor-based transcription-"
    "factor annotation (Methods); VviTCP14 carries no TCP descriptor and is not marked.",
    s3.shape[1], title_height=58, freeze="A3", filter_row=hr, filter_span=s3.shape[1])

# ---------------------------------------------------------------- Table S4
cnt = pd.read_csv(os.path.join(R, "09_motif_enrichment",
                               "sts_promoter_motif_counts.tsv"), sep="\t")
pres = pd.read_csv(os.path.join(R, "09_motif_enrichment",
                                "sts_promoter_motif_matrix.tsv"), sep="\t")
enr = pd.read_csv(os.path.join(R, "09_motif_enrichment",
                               "motif_enrichment.tsv"), sep="\t")
cnt = cnt.rename(columns={"gene_id": "Gene ID", "symbol": "Symbol"})
pres = pres.rename(columns={"gene_id": "Gene ID", "symbol": "Symbol",
                            "chr16": "chr16 tandem locus"})
enr = enr.rename(columns={
    "set": "Test set", "motif": "Motif", "n_set": "n set",
    "hit_set": "Hits in set", "pct_set": "% set", "n_bg": "n background",
    "hit_bg": "Hits in background", "pct_bg": "% background", "OR": "Odds ratio",
    "p": "p (one-sided)", "p_twoSided": "p (two-sided)", "FDR": "FDR"})
enr["Test set"] = enr["Test set"].replace(
    {"STS_family": "47 STS promoters", "Robust_up": "726 robust up-genes (v4.3)"})

ws = wb.create_sheet("Table S4")
hrA, drA, n1 = write_table(ws, cnt, None, start_row=3,
    section="A. Per-promoter motif counts in the 47 strand-oriented 3,000-bp STS promoters")
hrB, drB, n2 = write_table(ws, pres, None, start_row=n1 + 2,
    section="B. Per-promoter motif presence (1 = present on either strand; 0 = absent)")
hrC, drC, _ = write_table(ws, enr, None, start_row=n2 + 2,
    section="C. Genome-wide Fisher-exact motif enrichment (one-sided p; two-sided p "
            "tests depletion; Benjamini–Hochberg FDR; “Inf” = all promoters hit)")
finish_sheet(ws,
    "Table S4. Cis-element content of the 47 STS promoters and genome-wide motif "
    "enrichment. (A) Per-promoter motif counts; (B) binary motif presence; "
    "(C) enrichment of each motif in the STS family and in the 726 v4.3-annotated "
    "robust up-genes against all other quantified genomic promoters.",
    max(cnt.shape[1], pres.shape[1], enr.shape[1]),
    title_height=44, freeze=f"A{drA}")

# ---------------------------------------------------------------- Table S5
go = pd.read_csv(os.path.join(R, "09_motif_enrichment", "go_enrichment.tsv"),
                 sep="\t")
kegg = pd.read_csv(os.path.join(R, "09_motif_enrichment", "kegg_enrichment.tsv"),
                   sep="\t")
bh = pd.read_csv(os.path.join(R, "09_motif_enrichment",
                              "grape_to_arabidopsis_besthit.tsv"), sep="\t")
go = go.rename(columns={
    "aspect": "Ontology", "term": "GO term", "name": "Name",
    "n_target": "n target", "pct_target": "% target", "n_bg": "n background",
    "OR": "Odds ratio", "p": "p", "FDR": "FDR"})
go["Ontology"] = go["Ontity"] if "Ontity" in go else go["Ontology"]
go["Ontology"] = go["Ontology"].replace({
    "biological_process": "biological process",
    "molecular_function": "molecular function",
    "cellular_component": "cellular component"})
kegg = kegg.rename(columns={
    "pathway": "KEGG pathway", "name": "Name", "n_target": "n target",
    "pct_target": "% target", "n_bg": "n background", "OR": "Odds ratio",
    "p": "p", "FDR": "FDR"})
bh = bh.rename(columns={"gene_id": "Grape gene ID",
                        "arabidopsis_locus": "Arabidopsis locus",
                        "pident": "Identity (%)", "evalue": "E-value",
                        "qcov": "Query coverage"})

ws = wb.create_sheet("Table S5")
hrA, drA, n1 = write_table(ws, go, None, start_row=3,
    section="A. Enriched Gene Ontology terms (Fisher exact, BH FDR within each ontology; "
            "is_a ancestor propagation; ≥10 background genes)")
hrB, drB, n2 = write_table(ws, kegg, None, start_row=n1 + 2,
    section="B. Enriched KEGG pathways (Arabidopsis thaliana; ≥5 background genes)")
hrC, drC, _ = write_table(ws, bh, None, start_row=n2 + 2,
    section="C. Grape-to-Arabidopsis TAIR10.1 BLASTp best-hit mapping "
            "(E < 10⁻⁵, identity ≥30%, query coverage ≥40%)")
finish_sheet(ws,
    "Table S5. Orthology-based functional enrichment of the induced "
    "genes and the complete grape-to-Arabidopsis best-hit mapping underlying it. "
    "(A) GO enrichment; (B) KEGG enrichment; (C) best-hit BLASTp table.",
    max(go.shape[1], kegg.shape[1], bh.shape[1]),
    title_height=42, freeze=f"A{drA}")

# ---------------------------------------------------------------- Table S6
RB = os.path.join(R, "13_robustness")
if os.path.isdir(RB):
    ws = wb.create_sheet("Table S6"); row = 3
    for f, t in [("sts_family_per_study", "A. STS family total (47 loci): effect per RNA-seq study"),
                 ("sts_family_meta", "B. STS family total: pooled effects"),
                 ("subgroup", "C. Pooled effects by stress class (Hartung-Knapp); QM_p and R2 refer to stress class as moderator"),
                 ("refit_summary", "D. Genome-wide refits: number of induced genes (pooled effect > 0, FDR < 0.05)"),
                 ("refit_markers", "E. Genome-wide refits: marker genes"),
                 ("sts_baseline", "F. STS family expression in control and treated samples"),
                 ("baseline_regression", "G. Meta-regression of the STS effect on control level"),
                 ("baseline_validation", "H. Checks of the relation between control level and effect"),
                 ("baseline_within_study", "I. Genotype x time combinations within S04 and S05"),
                 ("motif_clustered", "J. Promoter elements with one member per similarity group"),
                 ("motif_gc_matched", "K. Promoter elements against GC-matched promoter sets"),
                 ("motif_tandem_arrays", "L. Promoter elements in the tandem arrays of at least ten genes"),
                 ("ranking_sensitivity", "M. Transcription-factor ranks under alternative scoring rules"),
                 ("regulator_recovery", "N. Correlation of published regulators with STS genes"),
                 ("sts_score_auc", "O. Classifier and STS-only baseline: AUC per study")]:
        d = pd.read_csv(os.path.join(RB, f + ".tsv"), sep="\t")
        for c in d.select_dtypes("float"): d[c] = d[c].map(lambda v: float(f"{v:.4g}") if pd.notna(v) else v)
        row = write_table(ws, d, None, start_row=row, section=t)[2] + 1
    finish_sheet(ws, "Table S6. Robustness analyses.", 15)

os.makedirs(os.path.dirname(OUT), exist_ok=True)
wb.save(OUT)
print("WROTE", OUT)
for name in wb.sheetnames:
    print(" ", name, wb[name].max_row, "rows x", wb[name].max_column, "cols")
