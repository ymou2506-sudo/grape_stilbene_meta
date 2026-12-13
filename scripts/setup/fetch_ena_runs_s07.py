#!/usr/bin/env python3
"""Run tables for GEO series whose SRA runs are registered under a separate
PRJNA/SRP accession (S07 GSE182149 -> PRJNA754784/SRP332613). GSE206244 (S08)
is a microarray series and returns no runs."""
import requests

FIELDS = ("run_accession,sample_accession,sample_alias,sample_title,experiment_accession,"
          "study_accession,scientific_name,library_layout,library_strategy,fastq_ftp,read_count")
ENA = "https://www.ebi.ac.uk/ena/portal/api/filereport"
TARGETS = [
    ("GSE182149", ["PRJNA754784", "SRP332613"]),
    ("GSE206244", ["PRJNA849799"]),
]

for gse, accs in TARGETS:
    print(f"\n### {gse}")
    for acc in accs:
        r = requests.get(ENA, params={"accession": acc, "result": "read_run",
                                     "fields": FIELDS, "format": "tsv"}, timeout=120)
        lines = r.text.strip().splitlines() if r.status_code == 200 else []
        print(f"  {acc}: HTTP {r.status_code}, {len(lines)-1} runs")
        if len(lines) > 1 and "run_accession" in lines[0]:
            open(f"results/00_metadata/{gse}_meta.tsv", "w").write(r.text)
            print(f"  -> saved results/00_metadata/{gse}_meta.tsv")
            # print the first sample names for checking
            for ln in lines[1:5]:
                cols = ln.split("\t")
                print("     ", cols[0], "|", (cols[2] or cols[3])[:60], "|", cols[7] if len(cols) > 7 else "")
            break
