#!/usr/bin/env python3
"""Cheap expression probe: stream first N pairs from ENA, count reads
containing exact 25-mers from MITD1 / MRPL30 principal transcripts
(either strand). Calibrated against full minimap2 count on pilot sample.
Usage: kmer_probe.py FTP1 FTP2 NPAIRS"""
import subprocess, sys, json
BASE = "/home/hatch/workspace/anthropic-conjectures-astra/phase2/cattle"
def read_fa(path):
    seqs, name, parts = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if name: seqs[name] = "".join(parts)
            name, parts = line[1:].split()[0], []
        else: parts.append(line.strip())
    if name: seqs[name] = "".join(parts)
    return seqs
seqs = read_fa(f"{BASE}/data/ref/principal_tx.fa")
targets = {}
for gene, tx in [("MITD1", "ENSBTAT00000005179.5"), ("MRPL30", "ENSBTAT00000005183.7")]:
    s = seqs[tx]
    kmers = set()
    comp = str.maketrans("ACGT", "TGCA")
    for i in range(0, len(s) - 25, 50):
        k = s[i:i+25]; kmers.add(k); kmers.add(k.translate(comp)[::-1])
    targets[gene] = kmers
ftp1, ftp2, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
counts = {g: 0 for g in targets}; total = 0
for ftp in (ftp1, ftp2):
    p1 = subprocess.Popen(["curl", "-sL", "--max-time", "900", f"https://{ftp}"],
                          stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    p2 = subprocess.Popen(["zcat"], stdin=p1.stdout, stdout=subprocess.PIPE,
                          stderr=subprocess.DEVNULL)
    p1.stdout.close()
    seen = 0
    for i, line in enumerate(p2.stdout):
        if seen >= n: break
        if i % 4 == 1:
            seen += 1; total += 1
            read = line.decode().strip()
            for g, kmers in targets.items():
                if any(k in read for k in kmers): counts[g] += 1
    p2.kill(); p1.kill()
print(json.dumps({"pairs": n, "reads": total, **counts}))
