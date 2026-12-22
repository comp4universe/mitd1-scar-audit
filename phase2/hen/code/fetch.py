#!/usr/bin/env python3
"""Fetch first N pairs for listed runs from ENA via HTTP range prefix
(Phase 1 method, smaller chunks). Usage: fetch.py N_PAIRS run1,run2,...
Writes data/<run>_{1,2}.fq.gz (first N pairs, headers untouched),
appends results/download_log.tsv (url, bytes transferred, sha256, lines).
Skips files already valid at >=N pairs (records 0 transferred)."""
import csv, hashlib, json, math, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed
BASE = os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase2/hen")
N = int(sys.argv[1]); RUNS = sys.argv[2].split(",")
CHUNK = 4 * 1024 * 1024
rows = {r["run_accession"]: r for r in csv.DictReader(open(f"{BASE}/data/ena_runs.tsv"), delimiter="\t")}

def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""): h.update(c)
    return h.hexdigest()

def count_lines(p):
    out = subprocess.run(f"gzip -dc {p} 2>/dev/null | wc -l", shell=True, capture_output=True, text=True)
    return int(out.stdout.strip() or 0)

def fetch_chunk(url, start, end, dest):
    want = end - start + 1; transferred = 0
    for attempt in range(1, 13):
        r = subprocess.run(["curl", "-sL", "--connect-timeout", "30", "--max-time", "600",
                            "--speed-limit", "2048", "--speed-time", "90",
                            "-r", f"{start}-{end}", "-o", dest,
                            "-w", "%{size_download}", url],
                           capture_output=True, text=True)
        try: transferred += int(r.stdout.strip() or 0)
        except ValueError: pass
        if os.path.exists(dest) and os.path.getsize(dest) == want:
            return True, transferred
        time.sleep(min(10 * attempt, 60))
    return False, transferred

def fetch(run, mate):
    r = rows[run]
    url = "https://" + r["fastq_ftp"].split(";")[mate - 1]
    full_bytes = int(r["fastq_bytes"].split(";")[mate - 1])
    pairs_total = int(r["read_count"]) // 2
    out = f"{BASE}/data/{run}_{mate}.fq.gz"
    t0 = time.time()
    if os.path.exists(out) and os.path.getsize(out) > 0:
        lines = count_lines(out)
        if lines >= 4 * N:
            open(f"{BASE}/data/.{run}.pairs", "w").write(str(lines // 4))
            return dict(run=run, mate=mate, url=url, n_pairs=N, status="skip-valid",
                        bytes_transferred=0, seconds=0.0, size=os.path.getsize(out),
                        lines=lines, sha256=sha256(out))
    prefix = f"{BASE}/data/.{run}_{mate}.prefix.gz"
    est = int(full_bytes * N / pairs_total * 0.55) + 2 * 1024 * 1024
    target = min(full_bytes, math.ceil(est / CHUNK) * CHUNK)
    have = 0
    if os.path.exists(prefix):
        have = os.path.getsize(prefix) // CHUNK * CHUNK
        with open(prefix, "r+b") as f: f.truncate(have)
    transferred = 0
    while True:
        while have < target:
            end = min(have + CHUNK, target) - 1
            part = f"{BASE}/data/.{run}_{mate}.chunk"
            ok, tx = fetch_chunk(url, have, end, part)
            transferred += tx
            if not ok:
                return dict(run=run, mate=mate, url=url, n_pairs=N, status="FAILED-chunk",
                            bytes_transferred=transferred, seconds=time.time() - t0,
                            size=0, lines=0, sha256="")
            with open(prefix, "ab") as pf, open(part, "rb") as cf: pf.write(cf.read())
            os.unlink(part); have = end + 1
        tmp = f"{BASE}/data/.{run}_{mate}.tmp.gz"
        subprocess.run(["bash", "-c",
                        f"gzip -dc {prefix} 2>/dev/null | head -n {4*N} | gzip -1 -n > {tmp}"],
                       capture_output=True)
        lines = count_lines(tmp) if os.path.exists(tmp) and os.path.getsize(tmp) else 0
        if lines == 4 * N:
            os.replace(tmp, out); os.unlink(prefix)
            open(f"{BASE}/data/.{run}.pairs", "w").write(str(N))
            return dict(run=run, mate=mate, url=url, n_pairs=N, status="ok",
                        bytes_transferred=transferred, seconds=round(time.time() - t0, 1),
                        size=os.path.getsize(out), lines=lines, sha256=sha256(out))
        if target >= full_bytes:
            return dict(run=run, mate=mate, url=url, n_pairs=N, status="FAILED-lines",
                        bytes_transferred=transferred, seconds=time.time() - t0,
                        size=0, lines=lines, sha256="")
        target = min(full_bytes, target + 4 * CHUNK)
        if os.path.exists(tmp): os.unlink(tmp)

jobs = [(run, m) for run in RUNS for m in (1, 2)]
results = []
with ThreadPoolExecutor(max_workers=6) as ex:
    futs = {ex.submit(fetch, run, m): (run, m) for run, m in jobs}
    for fut in as_completed(futs):
        res = fut.result(); results.append(res)
        print(res["run"], res["mate"], res["status"], f"{res['bytes_transferred']/1e6:.1f}MB",
              f"{res['seconds']}s", flush=True)
log = f"{BASE}/results/download_log.tsv"
new = not os.path.exists(log)
with open(log, "a", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["run", "mate", "url", "n_pairs", "status",
                                       "bytes_transferred", "seconds", "size", "lines", "sha256"],
                       delimiter="\t")
    if new: w.writeheader()
    for res in sorted(results, key=lambda x: (x["run"], x["mate"])): w.writerow(res)
print("total transferred MB", sum(r["bytes_transferred"] for r in results) / 1e6)
print("failures", [r for r in results if r["status"].startswith("FAILED")])
