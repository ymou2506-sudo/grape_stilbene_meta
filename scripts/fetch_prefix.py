#!/usr/bin/env python3
"""fetch_prefix.py <URL> <OUT> <BYTES> [THREADS]

Download only the first BYTES bytes of a remote file with many parallel HTTP
Range requests (single ENA connections are frequently reset for very large
files). Used by 01c_download_worker.sh for the S02 snRNA-seq R2 files.
- 2 MB chunks, 48 threads by default
- only 206 responses whose Content-Range matches the request are accepted
  (guards against a 200 full-file response)
- up to 40 retries per chunk with linear back-off
"""
import sys
import threading
import time
import urllib.request

url, out, want = sys.argv[1], sys.argv[2], int(sys.argv[3])
threads = int(sys.argv[4]) if len(sys.argv) > 4 else 48
CHUNK = 2 * 1024 * 1024

# total size
with urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=60) as r:
    total = int(r.headers["Content-Length"])
want = min(want, total)

ranges = [(s, min(s + CHUNK - 1, want - 1)) for s in range(0, want, CHUNK)]
done_bytes = 0
lock = threading.Lock()
stop = threading.Event()

def fetch(a, b, fh):
    global done_bytes
    expect = b - a + 1
    for attempt in range(40):
        if stop.is_set(): return
        try:
            req = urllib.request.Request(url, headers={"Range": f"bytes={a}-{b}"})
            with urllib.request.urlopen(req, timeout=120) as resp:
                cr = resp.headers.get("Content-Range", "")
                if resp.status != 206 or not cr.startswith(f"bytes {a}-{b}/"):
                    raise IOError(f"bad response {resp.status} {cr}")
                data = resp.read()
            if len(data) == expect:
                fh.seek(a); fh.write(data)
                with lock:
                    done_bytes += expect
                return
        except Exception:
            pass
        time.sleep(min(2 * (attempt + 1), 30))
    stop.set()
    raise RuntimeError(f"chunk {a}-{b} failed after 40 retries")

fh = open(out, "w+b")
fh.truncate(want)
sem = threading.Semaphore(threads)

def work(rng):
    with sem:
        try:
            fetch(*rng, fh=fh)
        except Exception as e:
            print(f"[ERR] {e}", flush=True)

ts = [threading.Thread(target=work, args=(r,)) for r in ranges]
for t in ts: t.start()
last = 0
while any(t.is_alive() for t in ts):
    time.sleep(15)
    with lock: cur = done_bytes
    if cur != last:
        print(f"  {cur/1e9:.2f}/{want/1e9:.2f} GB ({100*cur/want:.0f}%)", flush=True)
        last = cur
for t in ts: t.join()
fh.flush(); fh.close()
if stop.is_set():
    sys.exit(1)
print(f"[OK] first {want/1e9:.2f} GB written: {out}")
