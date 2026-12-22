#!/usr/bin/env python3
"""Blind Phase 1 primary runs (GSE214635 siMITD1 vs sicontrol).

Reads results/runs.tsv (primary_phase1=true), shuffles with a fresh random
seed, assigns sample codes P1..P6 and group codes GA/GB (condition hashed
with the seed; which condition is GA is itself seed-dependent).
Writes:
  phase1/blinding_key.json          (chmod 600; seed + full mapping; ONLY here)
  phase1/results/blinded_manifest.tsv (code, group_code, blinded filenames only)
Prints nothing that reveals the mapping. Refuses to overwrite an existing key.
"""
import csv, hashlib, json, os, random, secrets, sys
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent  # phase1/
RUNS = BASE / "results" / "runs.tsv"
KEY = BASE / "blinding_key.json"
MANIFEST = BASE / "results" / "blinded_manifest.tsv"

def main():
    if KEY.exists():
        sys.exit(f"refusing to overwrite existing key: {KEY}")
    with open(RUNS) as f:
        rows = [r for r in csv.DictReader(f, delimiter="\t")
                if r["primary_phase1"] == "true"]
    assert len(rows) == 6, f"expected 6 primary runs, got {len(rows)}"
    conditions = sorted({r["condition"] for r in rows})
    assert len(conditions) == 2
    assert all(sum(r["condition"] == c for r in rows) == 3 for c in conditions)

    seed = secrets.randbits(63)
    rng = random.Random(seed)
    order = rows[:]
    rng.shuffle(order)
    # Group code assignment: order conditions by sha256(seed:condition)
    ranked = sorted(conditions,
                    key=lambda c: hashlib.sha256(f"{seed}:{c}".encode()).hexdigest())
    group_of = {ranked[0]: "GA", ranked[1]: "GB"}

    samples, manifest = [], []
    for i, r in enumerate(order, 1):
        code = f"P{i}"
        samples.append({
            "code": code, "group_code": group_of[r["condition"]],
            "condition": r["condition"], "replicate": r["replicate"],
            "run_accession": r["run_accession"], "gsm": r["gsm"],
            "sample_title": r["sample_title"], "pairs_total": int(r["pairs"]),
            "fastq_ftp": r["fastq_ftp"].split(";"),
            "fastq_bytes": [int(x) for x in r["fastq_bytes"].split(";")],
            "fastq_md5": r["fastq_md5"].split(";"),
        })
        manifest.append({"code": code, "group_code": group_of[r["condition"]],
                         "file_1": f"{code}_1.fq.gz", "file_2": f"{code}_2.fq.gz"})

    key = {"study": "GSE214635/SRP400698 Phase 1 primary",
           "seed": seed, "group_codes": {v: k for k, v in group_of.items()},
           "samples": samples}
    fd = os.open(KEY, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(fd, "w") as f:
        json.dump(key, f, indent=2)
    os.chmod(KEY, 0o600)

    with open(MANIFEST, "w", newline="") as f:
        w = csv.DictWriter(f, delimiter="\t",
                           fieldnames=["code", "group_code", "file_1", "file_2"])
        w.writeheader(); w.writerows(manifest)
    # Safe summary only: codes and group sizes, no mapping.
    print("blinded 6 samples:", ", ".join(
        f"{m['code']}({m['group_code']})" for m in manifest))
    print(f"key written chmod 600: {KEY.name}; manifest: {MANIFEST.name}")

if __name__ == "__main__":
    main()
