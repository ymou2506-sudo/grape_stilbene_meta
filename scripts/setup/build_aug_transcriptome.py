#!/usr/bin/env python3
"""build_aug_transcriptome.py
The Ensembl release-60 (v4.60) annotation lacks ~270 VCost v4.3 genes, including
much of the chr16 STS tandem cluster. Transcripts of v4.3 genes without a
coordinate match in v4.60 are appended to the reference:
  Vitvi_PN40024_transcripts_aug.fa
  tx2gene_supplement.tsv
  v43_supplement_symbols.tsv
Transcript names get a V43SUP_ prefix; gene names keep their v4.3 ids (verified not
to collide with v4.60 ids).
"""
import csv
import re
ROOT = "."
CAT = f"{ROOT}/resources/catalogue"
REF = f"{ROOT}/resources/ref"

# 1. genes present in v4.60
v460 = set()
for line in open(f"{REF}/Vitvi_PN40024.v4.60.gtf"):
    if line.startswith("#") or "\tgene\t" not in line: continue
    m = re.search(r'gene_id "([^"]+)"', line)
    if m: v460.add(m.group(1))

# 2. v4.3 genes covered by the coordinate map
mapped43 = set()
for i, row in enumerate(csv.DictReader(open(f"{CAT}/map_v43_to_v460_coords.tsv"), delimiter="\t")):
    mapped43.add(row["v43_gene"])

# 3. v4.3 GFF gene symbols
sym = {}
for line in open(f"{CAT}/v4_3_just_ref.gff3"):
    if line.startswith("#") or "\tgene\t" not in line: continue
    p = line.rstrip("\n").split("\t")
    gid = re.search(r"ID=([^;]+)", p[8]).group(1)
    ms = re.search(r"symbol=([^;]+)", p[8])
    if ms: sym[gid] = ms.group(1)

# 4. parse the v4.3 transcript FASTA and select the supplementary genes
keep_genes = set()
seqs = {}          # tx -> list(lines)
cur = None
tx_gene = {}
for line in open(f"{CAT}/v4.3_on_40X_ref_all_transcripts.fasta"):
    if line.startswith(">"):
        hdr = line[1:].strip()
        tx = hdr.split("|")[0]
        gene = tx.rsplit("_t", 1)[0]
        cur = tx if (gene not in v460 and gene not in mapped43) else None
        if cur:
            keep_genes.add(gene); seqs[cur] = []; tx_gene[cur] = gene
    elif cur:
        seqs[cur].append(line)

print("supplementary genes:", len(keep_genes), " supplementary transcripts:", len(seqs))
print("with symbol:", sum(1 for g in keep_genes if g in sym),
      " STS:", sum(1 for g in keep_genes if sym.get(g, "").startswith("STS")))
# spot check
for g in ["Vitvi16g04537", "Vitvi16g01457", "Vitvi10g04742"]:
    print(" ", g, sym.get(g), "added" if g in keep_genes else "not added")

# 5. write outputs
aug = f"{REF}/Vitvi_PN40024_transcripts_aug.fa"
nbase = 0
with open(aug, "w") as out:
    for line in open(f"{REF}/Vitvi_PN40024_transcripts.fa"):
        out.write(line)
    for tx, lines in sorted(seqs.items()):
        gene = tx_gene[tx]
        out.write(f">V43SUP_{tx} gene:{gene} source:v4.3_on_40X symbol:{sym.get(gene,'')}\n")
        for ln in lines:
            out.write(ln)
        nbase += sum(len(x.strip()) for x in lines)
print(f"augmented transcriptome written: {aug}; {nbase/1e6:.1f} Mb added")

with open(f"{REF}/tx2gene_supplement.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["transcript_id", "gene_id"])
    for tx in sorted(seqs):
        w.writerow([f"V43SUP_{tx}", tx_gene[tx]])

with open(f"{CAT}/v43_supplement_symbols.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["v4_gene", "symbol"])
    for g in sorted(keep_genes):
        if g in sym:
            w.writerow([g, sym[g]])
print("done")
