#!/usr/bin/env python3
"""01d_download_s06_figshare.py

Acquire study S06 (Mu et al. 2026, Plant Biotechnol. J.; V. piasezkii 'Baishui-40'
powdery-mildew time course), which is distributed as figshare ZIP archives rather
than through SRA. The archive list (figshare file ids, sizes, URLs) is fixed in
results/00_metadata/s06_figshare_index.json; only the BS-{0,12,24,48,72}.zip
archives are used (the VviTCP14-RNAi archive is not part of the analysis).

For every archive:
  1. download with parallel HTTP Range requests through curl (figshare redirects
     to short-lived pre-signed S3 URLs, so every chunk re-resolves the redirect);
     chunks are kept on disk, so an interrupted download resumes
  2. extract the paired FASTQ members  PM-BS-<t>-<batch>-hun_<rep>_<mate>.fq.gz
     as results/01_fastq_s06/raw/S06BS<tt>R<rep>_<mate>.fq.gz and test them with gzip -t
  3. run fastp (default settings) into results/01_fastq/<run>_{1,2}.clean.fq.gz
  4. delete the archive and the raw members
The S06 rows are already present in config/samplesheet.tsv (run ids S06BS00R1 ...).
Quantify afterwards with scripts/02b_parallel_quant.sh.

Usage:  python scripts/01d_download_s06_figshare.py [--threads 12] [--chunk-mb 16]
Optional: set CURL_PROXY (e.g. socks5h://127.0.0.1:1080) if figshare is only
reachable through a proxy.
"""
import argparse, json, os, re, subprocess, sys, time, zipfile
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
INDEX = "results/00_metadata/s06_figshare_index.json"
ZDIR = "results/01_fastq_s06"
RAW = os.path.join(ZDIR, "raw")
FQ, QC = "results/01_fastq", "results/01b_qc"
CURL = ["curl", "-sL"] + (["--proxy", os.environ["CURL_PROXY"]] if os.environ.get("CURL_PROXY") else [])
MEMBER = re.compile(r"^PM-([A-Za-z]+)-(\d+)-(\d+)-hun_(\d+)_([12])\.fq\.gz$")


def get_chunk(task):
    url, lo, hi, part = task
    if os.path.exists(part) and os.path.getsize(part) == hi - lo + 1:
        return True
    for _ in range(4):
        rc = subprocess.run(CURL + ["--max-time", "600", "-r", f"{lo}-{hi}", "-o", part, url],
                            timeout=650).returncode
        if rc == 0 and os.path.exists(part) and os.path.getsize(part) == hi - lo + 1:
            return True
        time.sleep(5)
    return False


def download(url, out, size, threads, chunk_mb):
    if os.path.exists(out) and os.path.getsize(out) == size:
        return
    pdir = out + ".parts"
    os.makedirs(pdir, exist_ok=True)
    cs = chunk_mb * 1024 * 1024
    tasks = [(url, lo, min(lo + cs - 1, size - 1), os.path.join(pdir, f"p{i:06d}"))
             for i, lo in enumerate(range(0, size, cs))]
    for attempt in range(1, 11):
        print(f"[S06] {os.path.basename(out)}: {len(tasks)} chunks, attempt {attempt}", flush=True)
        with ThreadPoolExecutor(max_workers=threads) as ex:
            ok = list(ex.map(get_chunk, tasks))
        if all(ok):
            break
        time.sleep(60)
    else:
        sys.exit(f"[S06][FAIL] could not download {url}")
    with open(out, "wb") as w:
        for t in tasks:
            with open(t[3], "rb") as r:
                while b := r.read(8 << 20):
                    w.write(b)
    assert os.path.getsize(out) == size, f"size mismatch for {out}"
    for t in tasks:
        os.remove(t[3])
    os.rmdir(pdir)


def extract(zpath):
    pairs = {}
    with zipfile.ZipFile(zpath) as z:
        for info in z.infolist():
            m = MEMBER.match(os.path.basename(info.filename))
            if not m:
                continue
            geno, t, _batch, rep, mate = m.groups()
            run = f"S06{geno}{int(t):02d}R{rep}"
            out = os.path.join(RAW, f"{run}_{mate}.fq.gz")
            if not (os.path.exists(out) and os.path.getsize(out) == info.file_size):
                with z.open(info) as src, open(out + ".part", "wb") as w:
                    while b := src.read(16 << 20):
                        w.write(b)
                os.replace(out + ".part", out)
            subprocess.run(["gzip", "-t", out], check=True)
            pairs.setdefault(run, {})[mate] = out
    assert pairs, f"no FASTQ members found in {zpath}"
    return pairs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=12)
    ap.add_argument("--chunk-mb", type=int, default=16)
    a = ap.parse_args()
    for d in (ZDIR, RAW, FQ, QC):
        os.makedirs(d, exist_ok=True)
    index = [x for x in json.load(open(INDEX)) if x["title"].startswith("BS-")]
    for entry in index:
        zpath = os.path.join(ZDIR, entry["title"])
        download(entry["urls"][0], zpath, entry["size"], a.threads, a.chunk_mb)
        for run, mates in sorted(extract(zpath).items()):
            o1, o2 = f"{FQ}/{run}_1.clean.fq.gz", f"{FQ}/{run}_2.clean.fq.gz"
            if not (os.path.exists(o1) and os.path.exists(o2)):
                subprocess.run(["fastp", "-i", mates["1"], "-I", mates["2"], "-o", o1, "-O", o2,
                                "-w", "4", "-h", f"{QC}/{run}.html", "-j", f"{QC}/{run}.json"],
                               check=True)
            for p in mates.values():
                os.remove(p)
            print(f"[S06] {run} ready", flush=True)
        os.remove(zpath)
    print("[S06] all archives processed; next: bash scripts/02b_parallel_quant.sh")


if __name__ == "__main__":
    main()
