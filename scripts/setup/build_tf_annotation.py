#!/usr/bin/env python3
"""Transcription-factor annotation used in this study (descriptor based).

A VCost v4 gene is called a TF when one of its descriptors - the Grapedia
T2T.v5.1 descriptor in the equivalence table, the v4.3 GFF symbol or the Ensembl
release-60 gene_name - matches a TF-family keyword (family names follow the
PlantTFDB classification); the first matching family is reported.
Output: resources/ref/vv_tf_annotation.tsv (gene_id, tf_family, evidence_desc).
VviTCP14 (Vitvi17g00581) carries no TCP descriptor and is therefore absent from
this list; it is handled explicitly as a literature-curated regulator downstream."""
import csv
import re
import collections
ROOT = "."

# TF-family keywords (whole words / prefixes, to avoid hits such as "kinase")
FAM = [
 ("MYB", r"\bMYB"), ("WRKY", r"\bWRKY"), ("bHLH", r"\bbHLH"),
 ("bZIP", r"\bbZIP"), ("AP2/ERF", r"\b(AP2|ERF|DREB|CBF|RAV)[0-9A-Za-z\- ]"),
 ("NAC", r"\bNAC"), ("MADS", r"\bMADS"), ("GATA", r"\bGATA"),
 ("HD-ZIP", r"HD[- ]?ZIP|homeobox[- ]?leucine zipper|homeodomain[- ]?leucine"),
 ("C2H2", r"C2H2[ -]type zinc|zinc finger protein C2H2"),
 ("GRAS", r"\bGRAS|DELLA|SCARECROW|GIBBERELLIC"),
 ("ARF", r"\bARF\b|auxin response factor"),
 ("Dof", r"\bDof\b|DNA-binding one zinc finger"),
 ("G2-like", r"G2-like|GOLDEN2-like"), ("Trihelix", r"trihelix"),
 ("HSF", r"heat shock (factor|protein factor)|heat-stress transcription|Hsf"),
 ("TCP", r"\bTCP\b"), ("CO-like", r"\bCO-like|CONSTANS-like"),
 ("SBP", r"\bSBP[- ]box|SQUAMOSA promoter binding"),
 ("ZF-HD", r"zinc finger homeodomain"), ("CPP", r"\bCPP[- ]like|cysteine-rich polycomb"),
 ("EIL", r"ethylene.insensitive 3|EIL transcription|\bEIN3"),
 ("BES1", r"BES1/BZR1|\bBZR1\b"), ("RAV", r"\bRAV\b"),
 ("Whirly", r"whirly"), ("VOZ", r"\bVOZ\b"), ("NF-Y", r"nuclear factor Y|NF-Y"),
 ("LBD", r"\bLBD\b|lateral organ boundaries domain"),
 ("TALE", r"TALE homeobox|knotted-like|KNOX|BELL"),
 ("OFP", r"OVATE family|OFP[0-9]"), ("GeBP", r"\bGeBP\b"),
 ("PLATZ", r"\bPLATZ\b"), ("S1Fa", r"S1Fa-like"), ("BBR-BPC", r"BBR/BPC|barley B recombinant"),
 ("CAMTA", r"\bCAMTA\b|calmodulin-binding transcription"),
 ("FAR1", r"\bFAR1-?related|FRS[0-9]"), ("E2F/DP", r"\bE2F\b|\bDP\b transcription"),
 ("HB-other", r"homeobox protein|homeodomain-containing transcription"),
 ("LSD", r"\bLSD1\b|lesions simulating disease"),
 ("RWP-RK", r"RWP-RK"), ("DBB", r"double B-box"),
 ("YABBY", r"\bYABBY\b"), ("WOX", r"\bWOX\b|WUSCHEL-related homeobox"),
]
pat = [(f, re.compile(p, re.I)) for f, p in FAM]
TF_ONLY = re.compile(r"transcription factor|transcriptional (factor|activator|regulator)|MYB|WRKY", re.I)

def classify(text):
    if not text:
        return None
    hits = [f for f, p in pat if p.search(text)]
    if hits:
        return hits[0]
    return None

gene_desc = collections.defaultdict(set)   # v4_gene -> descriptor texts

# 1) equivalence table: v4.3 gene -> descriptor
EQ = f"{ROOT}/resources/catalogue/equiv_nocopies.csv"
n = 0
with open(EQ) as fh:
    r = csv.DictReader(fh, delimiter="\t")
    for row in r:
        if row.get("query_origin") == "v4.3":
            d = (row.get("T2T.v5.1_descriptor") or "")
            g = row["query_id"]
            if d:
                gene_desc[g].add(d)
        n += 1
print("equivalence rows:", n, " v4.3 genes with a descriptor:", len(gene_desc))

# 2) v4.3 GFF symbol
GFF = f"{ROOT}/resources/catalogue/v4_3_just_ref.gff3"
try:
    with open(GFF) as fh:
        for line in fh:
            if line.startswith("#"): continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "gene": continue
            gid = re.search(r"ID=([^;]+)", p[8])
            sym = re.search(r"symbol=([^;]+)", p[8])
            if gid and sym:
                gene_desc[gid.group(1)].add(sym.group(1))
except FileNotFoundError:
    pass

# 3) v4.60 GTF gene_name (v4.60 genes themselves)
GTF = f"{ROOT}/resources/ref/Vitvi_PN40024.v4.60.gtf"
with open(GTF) as fh:
    for line in fh:
        if line.startswith("#"): continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9 or p[2] != "gene": continue
        gid = re.search(r'gene_id "([^"]+)"', p[8])
        gname = re.search(r'gene_name "([^"]+)"', p[8])
        if gid and gname:
            gene_desc[gid.group(1)].add(gname.group(1))

# classify
rows = []
for g, texts in gene_desc.items():
    fam = classify(" ; ".join(texts))
    if fam:
        rows.append((g, fam, " | ".join(sorted(texts))[:200]))
out = f"{ROOT}/resources/ref/vv_tf_annotation.tsv"
with open(out, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["gene_id", "tf_family", "evidence_desc"])
    w.writerows(sorted(rows))
cc = collections.Counter(f for _, f, _ in rows)
print("TF genes:", len(rows), "->", out)
print(cc.most_common(12))
