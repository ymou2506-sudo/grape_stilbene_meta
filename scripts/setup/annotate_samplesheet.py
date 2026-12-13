#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
annotate_samplesheet.py
-----------------------
Fill the group (control/treatment) and timepoint columns of config/samplesheet.tsv
from ENA sample titles / GEO SOFT sample characteristics, and add a genotype
column (used by step 04 to adjust for genotype).

Rules (checked against the original publications / repository records):
  S02 PRJNA1295527  snRNA-seq pseudo-bulk; alias control/infected; 1/5/10 dpi
  S04 PRJNA897013   Massonnet 2022; mock=control, E. necator=treatment; 1/5 dpi; several genotypes
  S05 PRJNA279229   Amrine 2015, GSE67191; Mock=control, inoculated=treatment; 1/5 dpi; 8 accessions
  S07 GSE182149     Gong 2022; 0 h=control, 24/72 h=treatment; S=Zitian (susceptible), R=Kober 5BB (resistant)
  S09 PRJNA879269   Vigneron 2023; only "Control Xh" (not inoculated)=control, all inoculated groups=treatment
  S10 PRJNA1398830  Xun2026; 0h=control, 1d/5d=treatment; Moldova/RedGlob
  S12 PRJNA787359   Ma 2022; 0 d=control, 60 d=treatment (dormancy); SY=Shuangyou, RG=Red Globe
  S13 PRJNA402079   Londo2018; control=control; acclimation/freeze/acclimation_freeze=treatment
  S14 PRJNA187271   Xin 2013; NCT=control, CT=treatment (cold); Va=V. amurensis, Vv=V. vinifera
  S16 PRJNA607103   Jiao 2021; C=control, T=treatment; 6/24/96 h; S=Shang-24 (V. quinquangularis, resistant)
  S17 PRJNA607105   Jiao 2021; C=control, T=treatment; 6/24/96 h; H=Hunan-1 (V. pseudoreticulata, susceptible)
"""
import glob, os, re
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
META = os.path.join(ROOT, "results/00_metadata")

# ---------- 1. ENA titles (run -> alias/title/exp_title) ----------
ena = {}
for f in glob.glob(os.path.join(META, "ena_titles", "*.tsv")):
    d = pd.read_csv(f, sep="\t", dtype=str).fillna("")
    for _, r in d.iterrows():
        ena[r["run_accession"]] = {
            "alias": r.get("sample_alias", ""),
            "title": r.get("sample_title", ""),
            "exp":   r.get("experiment_title", ""),
        }

# ---------- 2. run -> GSM (GEO studies) ----------
run2gsm = {}
for f in glob.glob(os.path.join(META, "*_meta.tsv")):
    d = pd.read_csv(f, sep="\t", dtype=str).fillna("")
    for _, r in d.iterrows():
        run = r.get("run_accession", "")
        alias = r.get("sample_alias", "")
        if run and alias.startswith("GSM"):
            run2gsm[run] = alias

# ---------- 3. GEO SOFT: GSM -> {title, chars} ----------
def parse_geo_soft(path):
    out, gsm = {}, None
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            m = re.match(r"\^SAMPLE\s*=\s*(\S+)", line)
            if m:
                gsm = m.group(1); out[gsm] = {"title": "", "chars": {}}; continue
            if gsm:
                m = re.match(r"!Sample_title\s*=\s*(.*)", line)
                if m: out[gsm]["title"] = m.group(1).strip()
                m = re.match(r"!Sample_characteristics_ch1\s*=\s*(.*)", line)
                if m and ":" in m.group(1):
                    k, v = m.group(1).split(":", 1)
                    out[gsm]["chars"][k.strip()] = v.strip()
                m = re.match(r"!Sample_source_name_ch1\s*=\s*(.*)", line)
                if m: out[gsm]["chars"]["source_name"] = m.group(1).strip()
    return out

geo = {}
for f in glob.glob(os.path.join(META, "GSE*_soft*.txt")) + glob.glob(os.path.join(META, "GSE*_family.soft*")):
    try:
        geo.update(parse_geo_soft(f))
    except Exception as e:
        print(f"[WARN] could not parse {f}: {e}")

# ---------- 4. annotation rules ----------
def annotate(row):
    sid, run = row["study_id"], str(row["run"])
    e = ena.get(run, {"alias": "", "title": "", "exp": ""})
    alias = str(row.get("sample_name", "") or "") or e["alias"]
    gsm = run2gsm.get(run)
    g = geo.get(gsm, {"title": "", "chars": {}}) if gsm else {"title": "", "chars": {}}
    text = " ".join([alias, e["title"], e["exp"], g.get("title", "")]).lower()

    group = timepoint = genotype = ""

    if sid == "S02":  # snRNA pseudobulk
        group = "control" if "control" in text else ("treatment" if "infected" in text else "")
        m = re.search(r"(\d+)\s?dpi", text)
        timepoint = f"{m.group(1)}dpi" if m else ""
        genotype = "ThompsonSeedless_snRNA"
    elif sid == "S04":  # Massonnet2022
        group = "control" if "mock solution" in text else ("treatment" if "erysiphe necator" in text else "")
        m = re.search(r"at (\d+) days? post inoculation", text)
        timepoint = f"{m.group(1)}dpi" if m else ""
        m = re.search(r"rna-seq of (.+?) leaves at", text)
        genotype = m.group(1).strip() if m else ""
    elif sid == "S05":  # Amrine2015
        inf = g["chars"].get("infection", "")
        group = "control" if "mock" in inf.lower() else ("treatment" if "noculated" in inf.lower() else "")
        tp = g["chars"].get("timepoint", "")
        timepoint = "1dpi" if tp.startswith("1") else ("5dpi" if tp.startswith("5") else "")
        genotype = g["chars"].get("cultivar", "")
    elif sid == "S07":  # Gong2022
        t = g.get("title", "")
        m = re.match(r"([SR])(\d+)h\d*$", t)
        if m:
            genotype = "ZitianSeedless_S" if m.group(1) == "S" else "Kober5BB_R"
            timepoint = f"{m.group(2)}h"
            group = "control" if m.group(2) == "0" else "treatment"
    elif sid == "S09":  # Vigneron2023
        group = "control" if ("control" in text and "inoculated" not in text) else "treatment"
        m = re.search(r"(\d+)h", text)
        timepoint = f"{m.group(1)}h" if m else ""
        genotype = "V.vinifera_leafdisc"
    elif sid == "S10":  # Xun2026
        m = re.search(r"(moldova|redglob)-(\d+[hd])-\d+", text)
        if m:
            genotype = "Moldova" if m.group(1) == "moldova" else "RedGlobe"
            t = m.group(2)
            if t == "0h":
                group, timepoint = "control", "0h"
            else:
                group = "treatment"
                timepoint = t.replace("d", "dpi")
    elif sid == "S12":  # Ma2022
        m = re.match(r"\s*(SY|RG)\s?(\d+)[_\s]+\d+", alias, re.I)
        if not m:
            m = re.search(r"(SY|RG)\s?(\d+)", text, re.I)
        if m:
            genotype = "Shuangyou" if m.group(1).upper() == "SY" else "RedGlobe"
            group = "control" if m.group(2) == "0" else "treatment"
            timepoint = f"{m.group(2)}d"
    elif sid == "S13":  # Londo2018
        parts = alias.split("_")
        if len(parts) >= 3:
            genotype = parts[1]
            cond = parts[2]
            group = "control" if cond == "control" else "treatment"
            timepoint = cond
    elif sid == "S14":  # Xin2013
        is_ct = ("ct" in alias.lower() and "nct" not in alias.lower()) or " ct" in text or alias.strip() == "Va"
        group = "treatment" if is_ct else "control"
        genotype = "V.amurensis" if alias.lower().startswith("va") else "V.vinifera"
        timepoint = "cold" if is_ct else "control"
    elif sid in ("S16", "S17"):  # Jiao2021
        m = re.match(r"([SH])_([CT])_(\d+)h", alias)
        if m:
            group = "control" if m.group(2) == "C" else "treatment"
            timepoint = f"{m.group(3)}h"
            genotype = "Shang-24_resistant" if sid == "S16" else "Hunan-1_susceptible"
    else:
        return pd.Series({"group": "", "timepoint": "", "genotype": ""})

    return pd.Series({"group": group, "timepoint": timepoint, "genotype": genotype})


def main():
    ss_path = os.path.join(ROOT, "config/samplesheet.tsv")
    ss = pd.read_csv(ss_path, sep="\t", dtype=str).fillna("")
    ann = ss.apply(annotate, axis=1)
    ss["group"], ss["timepoint"], ss["genotype"] = ann["group"], ann["timepoint"], ann["genotype"]

    # column order: genotype after timepoint
    cols = list(ss.columns)
    cols.remove("genotype")
    pos = cols.index("timepoint") + 1
    ss = ss[cols[:pos] + ["genotype"] + cols[pos:]]

    miss = ss[(ss["group"] == "") | (ss["timepoint"] == "")]
    print("=== annotated samples per study (control/treatment) ===")
    print(ss.groupby(["study_id", "group"]).size().unstack(fill_value=0).to_string())
    if len(miss):
        print(f"\n[WARN] {len(miss)} runs not annotated:")
        print(miss[["study_id", "run", "sample_name"]].to_string(index=False))
    else:
        print("\n[OK] all runs annotated (group/timepoint/genotype)")

    ss.to_csv(ss_path, sep="\t", index=False)
    print(f"[DONE] written back to {ss_path} (genotype column added)")

if __name__ == "__main__":
    main()
