#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
build_samplesheet.py
Combine results/00_metadata/*_meta.tsv (ENA filereport format) with
datasets/studies.tsv into config/samplesheet.tsv. The group / timepoint columns
are left empty and filled by annotate_samplesheet.py.
"""
import glob
import os

import pandas as pd

studies = pd.read_csv("datasets/studies.tsv", sep="\t")
# accession -> study metadata
meta_by_acc = {str(r["accession"]): r for _, r in studies.iterrows()}
# GEO series whose run table was saved under the GSE number (fetch_ena_runs_s07.py)
alias = {"GSE182149": "GSE182149"}

rows = []
for f in sorted(glob.glob("results/00_metadata/*_meta.tsv")):
    acc = os.path.basename(f).replace("_meta.tsv", "")
    if acc not in meta_by_acc:
        acc = alias.get(acc, acc)
    if acc not in meta_by_acc:
        print("[WARN] no study entry for:", f)
        continue
    s = meta_by_acc[acc]
    df = pd.read_csv(f, sep="\t", dtype=str).fillna("")
    run_col = "run_accession" if "run_accession" in df.columns else df.columns[0]
    for _, m in df.iterrows():
        name = str(m.get("sample_alias") or m.get("sample_title") or "")
        rows.append({
            "study_id": s["study_id"],
            "accession": s["accession"],
            "run": str(m.get(run_col, "")),
            "sample_name": name[:90],
            "group": "",        # TODO: treatment / control
            "timepoint": "",    # TODO: 0h / 24h / 1dpi ...
            "layout": m.get("library_layout", ""),
            "fastq_ftp": m.get("fastq_ftp", ""),
            "tissue": s["tissue"],
            "treatment": s["treatment"],
        })

sheet = pd.DataFrame(rows).drop_duplicates("run")
sheet.to_csv("config/samplesheet.tsv", sep="\t", index=False)
print(f"[DONE] samplesheet: {len(sheet)} runs, {sheet['study_id'].nunique()} studies")
print(sheet.groupby("study_id").size().to_string())
