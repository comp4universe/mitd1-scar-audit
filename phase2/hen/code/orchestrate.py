#!/usr/bin/env python3
"""As each final bird's 2M-pair FASTQs land: locus pileup (full fetched depth) + scar count
(first 300k pairs, blinded code; 2 birds pre-counted at other depths), then delete FASTQs. 2 workers."""
import csv, os, subprocess, time
from concurrent.futures import ThreadPoolExecutor
BASE = os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase2/hen")
MM = os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase0/tools/minimap2-2.28_x64-linux/minimap2")
birds = list(csv.DictReader(open(f"{BASE}/results/analysis_birds.tsv"), delimiter="\t"))

def ready(run):
    try:
        return int(open(f"{BASE}/data/.{run}.pairs").read()) >= 1_250_000 and \
            all(os.path.exists(f"{BASE}/data/{run}_{m}.fq.gz") and
                os.path.getsize(f"{BASE}/data/{run}_{m}.fq.gz") >= 80_000_000
                for m in (1, 2))
    except Exception:
        return False

def process(b):
    code, run = b["code"], b["run_accession"]
    log = open(f"{BASE}/results/orchestrate.log", "a")
    if not os.path.exists(f"{BASE}/results/{code}_locus.json"):
        cmd = (f"{MM} -x sr -a --secondary=no -t 1 {BASE}/data/locus_tx.mmi "
               f"{BASE}/data/{run}_1.fq.gz {BASE}/data/{run}_2.fq.gz "
               f"2>{BASE}/results/{code}_locus_minimap2.log | "
               f"python3 {BASE}/code/locus_pileup.py {code} {BASE}/results/{code}_locus.json")
        r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
        log.write(f"{code} locus rc={r.returncode} {r.stdout.strip()} {r.stderr.strip()[:200]}\n"); log.flush()
    if not os.path.exists(f"{BASE}/results/{code}_filtered_summary.json") and \
       not os.path.exists(f"{BASE}/results/{code}_scar.lock"):
        r = subprocess.run(["bash", f"{BASE}/code/run_one.sh", code, run, "300000", "1"],
                           capture_output=True, text=True)
        log.write(f"{code} scar rc={r.returncode} {r.stdout.strip()[-200:]} {r.stderr.strip()[:200]}\n"); log.flush()
    if os.path.exists(f"{BASE}/results/{code}_locus.json") and \
       os.path.exists(f"{BASE}/results/{code}_filtered_summary.json"):
        for m in (1, 2):
            p = f"{BASE}/data/{run}_{m}.fq.gz"
            if os.path.exists(p): os.unlink(p)
        log.write(f"{code} DONE fq_deleted\n"); log.flush()
    log.close()

pending = {b["code"]: b for b in birds}
with ThreadPoolExecutor(max_workers=2) as ex:
    futs = {}
    while pending or futs:
        for code, b in list(pending.items()):
            if ready(b["run_accession"]):
                futs[ex.submit(process, b)] = code
                del pending[code]
                print("queued", code, flush=True)
        done = [f for f in futs if f.done()]
        for f in done:
            print("finished", futs.pop(f), f.exception(), flush=True)
        if pending or futs:
            time.sleep(15)
print("orchestrate complete")
