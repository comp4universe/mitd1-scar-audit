#!/usr/bin/env python3
"""Synthetic spike-in reads from principal transcripts.
Classes: plain (no deletion), scar (motif deletion), control (control-motif
deletion), other (random-motif deletion), chimera (two transcripts joined).
150bp single reads, 0.5% substitution errors. Truth table written alongside.
Deletion lengths: log-uniform 10..1000. Junction position uniform in read
with >=30nt each side. Transcripts sampled length-weighted, length>=1500.
Intra-exon restriction NOT applied in simulation (exons unknown here);
detector run for validation uses whole-transcript exons fallback, and a
second run with real exons measures the intra-exon filter cost separately.
"""
import random, os, json, collections
BASE = os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase2/cattle")
random.seed(20261220)
seqs, name, parts = {}, None, []
for line in open(f"{BASE}/data/ref/principal_tx.fa"):
    if line.startswith(">"):
        if name: seqs[name] = "".join(parts)
        name, parts = line[1:].split()[0], []
    else: parts.append(line.strip())
if name: seqs[name] = "".join(parts)
txs = [(t, s) for t, s in seqs.items() if len(s) >= 1500]
weights = [len(s) for t, s in txs]
print(f"eligible transcripts: {len(txs)}")

def mutate(read, err=0.005):
    out = []
    for b in read:
        if random.random() < err:
            out.append(random.choice([c for c in "ACGT" if c != b]))
        else: out.append(b)
    return "".join(out)

def motif_class(seq, L, R):
    prev, fd, ld, after = seq[L-1], seq[L], seq[R-1], seq[R]
    if prev in "GT" and fd in "AC" and ld in "GT" and after in "AC": return "scar"
    if prev in "AC" and fd in "GT" and ld in "AC" and after in "GT": return "control"
    return "other"

def make_deletion(want):
    for _ in range(200):
        tx, seq = random.choices(txs, weights=weights)[0]
        dele = int(10 * (100 ** random.random()))  # 10..1000 log-uniform
        L = random.randint(200, len(seq) - dele - 200)
        R = L + dele
        if motif_class(seq, L, R) != want: continue
        # junction in read: left flank a in 30..120, read = seq[L-a:L]+seq[R:R+(150-a)]
        a = random.randint(30, 120)
        read = seq[L-a:L] + seq[R:R+(150-a)]
        if len(read) < 150: continue
        return tx, L, R, dele, read
    return None

N = {"plain": 20000, "scar": 2000, "control": 2000, "other": 2000, "chimera": 1000}
reads, truth = [], []
for cls, n in N.items():
    made = 0
    while made < n:
        if cls == "plain":
            tx, seq = random.choices(txs, weights=weights)[0]
            start = random.randint(0, len(seq) - 150)
            read = seq[start:start+150]
            truth.append((f"sim_{cls}_{made}", cls, tx, start, start, 0))
        elif cls == "chimera":
            (tx1, s1), (tx2, s2) = random.choices(txs, weights=weights, k=2)
            a = random.randint(30, 120)
            p1 = random.randint(a, len(s1) - 1); p2 = random.randint(0, len(s2) - (150 - a))
            read = s1[p1-a:p1] + s2[p2:p2+(150-a)]
            truth.append((f"sim_{cls}_{made}", cls, tx1, p1, p2, -1))
        else:
            r = make_deletion(cls)
            if r is None: continue
            tx, L, R, dele, read = r
            truth.append((f"sim_{cls}_{made}", cls, tx, L, R, dele))
        reads.append((truth[-1][0], mutate(read)))
        made += 1
random.shuffle(reads)
with open(f"{BASE}/data/sim_reads.fq", "w") as out:
    for name_, read in reads:
        out.write(f"@{name_}\n{read}\n+\n{'I'*len(read)}\n")
with open(f"{BASE}/results/sim_truth.tsv", "w") as out:
    out.write("read\tclass\ttx\tL\tR\tdel_len\n")
    for t in truth: out.write("\t".join(str(x) for x in t) + "\n")
print(collections.Counter(t[1] for t in truth))
