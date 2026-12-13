import gzip, re, csv
gff="./resources/enrichment/TAIR10_genomic.gff.gz"
out="./resources/enrichment/np_to_locus.tsv"
LOC=re.compile(r"AT[1-5MC]G\d{5}")
NP=re.compile(r"protein_id=(NP_\d+)\.\d+")
m={}
n=0
with gzip.open(gff,"rt") as f:
    for line in f:
        if line.startswith("#"): continue
        c=line.rstrip("\n").split("\t")
        if len(c)<9 or c[2] not in ("CDS","mRNA"): continue
        np=NP.search(c[8]); loc=LOC.search(c[8])
        if np and loc:
            m.setdefault(np.group(1), loc.group().upper())
print("features mapped:",len(m))
with open(out,"w",newline="") as o:
    w=csv.writer(o,delimiter="\t")
    for k,v in sorted(m.items()): w.writerow([k,v])
