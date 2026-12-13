#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
00_fetch_sra_metadata.py
------------------------
Retrieve sample/run metadata for every study listed in datasets/studies.tsv
through the public HTTP APIs:
  - PRJNA (mirrored at ENA): ENA portal API filereport (includes fastq_ftp links)
  - GSE (GEO)              : NCBI E-utilities search of the SRA database; series
                             without SRA runs (microarrays) get the GEO
                             series-matrix URL printed instead
  - NGDC / FIG / NONE      : manual retrieval instructions are printed
                             (S06 figshare archives: scripts/01d_download_s06_figshare.py)
Outputs:
  results/00_metadata/<accession>_meta.tsv
  config/samplesheet.tsv   (template; group/timepoint are then annotated with
                            scripts/setup/annotate_samplesheet.py)
Usage:
  python scripts/00_fetch_sra_metadata.py
"""
import argparse
import io
import os
import sys
import time

import pandas as pd
import requests

ENA_FIELDS = ("run_accession,sample_accession,sample_alias,sample_title,"
              "experiment_accession,study_accession,scientific_name,"
              "library_layout,library_strategy,library_source,fastq_ftp,read_count")
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


def fetch_ena(acc: str, out_dir: str) -> pd.DataFrame | None:
    """Fetch the run-level table of a PRJNA project from the ENA portal API."""
    url = "https://www.ebi.ac.uk/ena/portal/api/filereport"
    try:
        r = requests.get(url, params={"accession": acc, "result": "read_run",
                                      "fields": ENA_FIELDS, "format": "tsv",
                                      "download": "true"}, timeout=120)
        if r.status_code != 200 or not r.text.strip() or r.text.startswith("<"):
            print(f"[WARN] no ENA record for {acc}: HTTP {r.status_code}")
            return None
        df = pd.read_csv(io.StringIO(r.text), sep="\t")
        if "run_accession" not in df.columns:
            return None
        df.to_csv(os.path.join(out_dir, f"{acc}_meta.tsv"), sep="\t", index=False)
        return df
    except Exception as e:
        print(f"[WARN] ENA request failed ({acc}): {e}")
        return None


def fetch_geo(acc: str, out_dir: str) -> tuple[pd.DataFrame | None, str | None]:
    """GEO series: look up RNA-seq runs in SRA; if there are none, treat the
    series as a microarray and return its series-matrix URL."""
    try:
        r = requests.get(f"{EUTILS}/esearch.fcgi",
                         params={"db": "sra", "term": f"{acc}[All Fields]",
                                 "retmax": 500, "retmode": "json"}, timeout=60)
        ids = r.json()["esearchresult"]["idlist"]
        if ids:
            d = requests.get(f"{EUTILS}/esummary.fcgi",
                             params={"db": "sra", "id": ",".join(ids), "retmode": "json"},
                             timeout=60).json()
            rows = []
            for uid in ids:
                doc = d["result"].get(uid, {})
                runs = doc.get("runs", "")
                run_acc = re_find(runs, r'acc="(SRR\d+)"')
                if not run_acc:
                    continue
                rows.append({
                    "run_accession": run_acc[0],
                    "sample_accession": doc.get("sample_acc", ""),
                    "sample_alias": doc.get("sample_alias", ""),
                    "sample_title": doc.get("sample_name", ""),
                    "experiment_accession": doc.get("expxml", "") and "",
                    "study_accession": acc,
                    "scientific_name": doc.get("taxon", ""),
                    "library_layout": "PAIRED" if "paired" in doc.get("LIBRARY_LAYOUT", "").lower()
                                      else "SINGLE",
                    "library_strategy": "",
                    "library_source": "",
                    "fastq_ftp": "",
                    "read_count": "",
                })
            if rows:
                df = pd.DataFrame(rows)
                df.to_csv(os.path.join(out_dir, f"{acc}_meta.tsv"), sep="\t", index=False)
                return df, None
    except Exception as e:
        print(f"[WARN] GEO lookup failed ({acc}): {e}")
    # microarray: GEO series-matrix URL
    prefix = acc[:5]  # GSE42
    geo_url = (f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}nnn/{acc}/"
               f"matrix/{acc}_series_matrix.txt.gz")
    return None, geo_url


def re_find(text, pattern):
    import re
    return re.findall(pattern, text)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--studies", default="datasets/studies.tsv")
    ap.add_argument("--out", default="results/00_metadata")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    studies = pd.read_csv(args.studies, sep="\t")
    sheet_rows = []
    manual_notes = []

    for _, row in studies.iterrows():
        sid, acc, db = row["study_id"], row["accession"], row["db"]
        print(f"\n=== {sid} | {acc} | {db} ===")
        meta = None
        if db == "SRA":
            meta = fetch_ena(acc, args.out)
        elif db == "GEO":
            meta, geo_matrix = fetch_geo(acc, args.out)
            if geo_matrix:
                print(f"[ARRAY] {acc} has no SRA runs (microarray); series matrix:\n  {geo_matrix}")
                manual_notes.append((sid, acc, "GEO_MATRIX", geo_matrix))
        elif db == "NGDC":
            manual_notes.append((sid, acc, "NGDC",
                f"https://ngdc.cncb.ac.cn/bioproject/browse/{acc}"))
        elif db == "FIG":
            manual_notes.append((sid, acc, "FIGSHARE", str(row["notes"])))
        elif db == "NONE":
            manual_notes.append((sid, acc, "NO_PUBLIC_DATA", str(row["notes"])))

        if meta is not None and not meta.empty:
            n = len(meta)
            print(f"[OK] {acc}: {n} runs")
            for _, m in meta.iterrows():
                sheet_rows.append({
                    "study_id": sid,
                    "accession": acc,
                    "run": str(m.get("run_accession", "")),
                    "sample_name": str(m.get("sample_alias") or m.get("sample_title", ""))[:90],
                    "group": "",          # annotated later: treatment / control
                    "timepoint": "",      # annotated later: 0h/24h/72h/1dpi...
                    "layout": m.get("library_layout", ""),
                    "fastq_ftp": m.get("fastq_ftp", ""),
                    "tissue": row["tissue"],
                    "treatment": row["treatment"],
                })
        time.sleep(0.5)

    os.makedirs("config", exist_ok=True)
    sheet = pd.DataFrame(sheet_rows)
    sheet.to_csv("config/samplesheet.tsv", sep="\t", index=False)
    print(f"\n{'='*70}\n[DONE] config/samplesheet.tsv: {len(sheet)} runs; "
          f"group/timepoint still to be annotated")

    if manual_notes:
        print("\nStudies that require manual data retrieval:")
        for sid, acc, kind, note in manual_notes:
            print(f"  [{kind}] {sid} {acc}: {note[:150]}")


if __name__ == "__main__":
    sys.exit(main())
