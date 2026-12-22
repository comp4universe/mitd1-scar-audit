#!/usr/bin/env python3
"""Pileup MITD1/MRPL30 principal transcripts from locus-only minimap2 SAM
(stdin). Same rules as detect_hen pileup: primary, MAPQ>=20, base qual>=20.
Usage: minimap2 ... | locus_pileup.py CODE OUT.json"""
import collections, json, os, re, sys
BASE = os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase2/hen")
code, out = sys.argv[1], sys.argv[2]
seqs, name = {}, None
for line in open(f"{BASE}/data/locus_tx.fa"):
    if line.startswith(">"): name = line[1:].strip(); seqs[name] = []
    else: seqs[name].append(line.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
pileup = {}
stats = collections.Counter()
for line in sys.stdin:
    if line.startswith("@"): continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 11: continue
    flag = int(f[1])
    if flag & 0x800 or flag & 0x100 or flag & 0x4: continue
    stats["primary_mapped_locus"] += 1
    rname, pos, mapq, cigar, seq, qual = f[2], int(f[3]) - 1, int(f[4]), f[5], f[9], f[10]
    if mapq < 20 or seq == "*": continue
    stats[f"{rname}_mapq20"] += 1
    ref = seqs[rname]
    pu = pileup.setdefault(rname, {"cov": collections.Counter(), "alt": collections.Counter()})
    rpos, qpos = pos, 0
    for n_op, op in [(int(a), b) for a, b in CIG.findall(cigar)]:
        if op in "M=X":
            for k in range(n_op):
                rp, qp = rpos + k, qpos + k
                if 0 <= rp < len(ref) and qp < len(seq):
                    bq = ord(qual[qp]) - 33 if qual not in ("*", "") and qp < len(qual) else 0
                    if bq >= 20:
                        pu["cov"][rp] += 1
                        if seq[qp] != ref[rp]:
                            pu["alt"][(rp, seq[qp])] += 1
            rpos += n_op; qpos += n_op
        elif op in "DN": rpos += n_op
        elif op in "IS": qpos += n_op
res = {"code": code, "stats": dict(stats),
       "pileup": {tx: {"cov": {str(k): v for k, v in sorted(d["cov"].items())},
                       "alt": {f"{k[0]}:{k[1]}": v for k, v in sorted(d["alt"].items())}}
                  for tx, d in pileup.items()}}
json.dump(res, open(out, "w"))
print(code, dict(stats))
