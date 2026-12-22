#!/usr/bin/env python3
"""Exon intervals in transcript coordinates for principal transcripts,
from Ensembl release 110 GTF (ENST ids match GENCODE v44 principal list)."""
import gzip, json, os, collections, re
BASE = os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase0")
principal = {}
with open(f"{BASE}/results/principal_tx.tsv") as fh:
    next(fh)
    for line in fh:
        tx, gid, gname, ln = line.rstrip("\n").split("\t")
        principal[tx.split(".")[0]] = (tx, int(ln))
exons = collections.defaultdict(list)
strand = {}
with gzip.open(f"{BASE}/data/Homo_sapiens.GRCh38.110.gtf.gz", "rt") as fh:
    for line in fh:
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "exon": continue
        m = re.search(r'transcript_id "([^"]+)"', f[8])
        if not m or m.group(1) not in principal: continue
        exons[m.group(1)].append((int(f[3]), int(f[4])))  # 1-based inclusive genomic
        strand[m.group(1)] = f[6]
out, mismatch, missing = {}, 0, 0
for tx_nv, (tx, ln) in principal.items():
    if tx_nv not in exons:
        missing += 1; continue
    ivs = sorted(exons[tx_nv])
    if strand[tx_nv] == "-": ivs = ivs[::-1]
    coords, pos = [], 0
    for s, e in ivs:
        length = e - s + 1
        coords.append([pos, pos + length]); pos += length
    if pos != ln: mismatch += 1
    out[tx] = coords
print(f"principal {len(principal)}, with exons {len(out)}, missing {missing}, length-mismatch {mismatch}")
json.dump(out, open(f"{BASE}/data/exons.json", "w"))
# MITD1
for tx, coords in out.items():
    if tx.startswith("ENST00000422537"): print("MITD1 exons tx-coords:", coords)
