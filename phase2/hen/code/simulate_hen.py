#!/usr/bin/env python3
"""Synthetic motif-symmetry check on chicken principal transcripts.
Same design as Phase 0: 150-bp reads, plain / scar / control / other
deletions (log-uniform 10-1000 nt, flank>=30), 0.5% substitution errors,
full primary filter via detect_hen + filter_hen. Deterministic seed."""
import json, os, random, subprocess, sys
BASE = os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase2/hen")
random.seed(20261222)
seqs, name = {}, None
for line in open(f"{BASE}/data/principal_tx.fa"):
    if line.startswith(">"): name = line[1:].strip(); seqs[name] = []
    else: seqs[name].append(line.strip())
seqs = {k: "".join(v) for k, v in seqs.items() if len("".join(v)) >= 1500}
txs = sorted(seqs)
print("tx>=1500:", len(txs))

def classify(seq, L, R):
    prev, fd, ld, after = seq[L-1], seq[L], seq[R-1], seq[R]
    if prev in "GT" and fd in "AC" and ld in "GT" and after in "AC": return "scar"
    if prev in "AC" and fd in "GT" and ld in "AC" and after in "GT": return "control"
    return "other"

def mutate(r):
    r = list(r)
    for i in range(len(r)):
        if random.random() < 0.005:
            r[i] = random.choice([b for b in "ACGT" if b != r[i]])
    return "".join(r)

reads = []  # (name, seq, truth)
def add_plain(n):
    for i in range(n):
        tx = random.choice(txs); s = seqs[tx]
        a = random.randrange(0, len(s) - 150)
        reads.append((f"plain{i}", mutate(s[a:a+150]), "plain"))
def add_del(n, want):
    made, tries = 0, 0
    while made < n and tries < n * 200:
        tries += 1
        tx = random.choice(txs); s = seqs[tx]
        dlen = int(10 ** random.uniform(1, 3))
        if len(s) < dlen + 200: continue
        L = random.randrange(60, len(s) - dlen - 60); R = L + dlen
        if classify(s, L, R) != want: continue
        left = random.randrange(30, 121)
        r = s[L-left:L] + s[R:R+150-left]
        if len(r) < 150: continue
        reads.append((f"{want}{made}", mutate(r[:150]), want)); made += 1
    print(want, made)
add_plain(20000); add_del(2000, "scar"); add_del(2000, "control"); add_del(2000, "other")
with open(f"{BASE}/data/sim.fq", "w") as fh:
    for nm, r, truth in reads:
        fh.write(f"@{nm}\n{r}\n+\n{'I'*len(r)}\n")
json.dump({nm: t for nm, r, t in reads}, open(f"{BASE}/data/sim_truth.json", "w"))
MM = os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase0/tools/minimap2-2.28_x64-linux/minimap2")
subprocess.run(f"{MM} -x sr -a -t 4 --secondary=no {BASE}/data/principal_tx.mmi {BASE}/data/sim.fq "
               f"2>{BASE}/results/sim_minimap2.log | python3 {BASE}/code/detect_hen.py --sam - "
               f"--sample SIM --events-out {BASE}/results/sim_events.tsv "
               f"--summary-out {BASE}/results/sim_summary.json > {BASE}/results/sim_detect_print.json",
               shell=True, check=True)
subprocess.run(f"python3 {BASE}/code/filter_hen.py --events {BASE}/results/sim_events.tsv "
               f"--summary {BASE}/results/sim_summary.json --out-prefix {BASE}/results/sim "
               f"> {BASE}/results/sim_filtered_print.json", shell=True, check=True)
import csv, collections
truth = json.load(open(f"{BASE}/data/sim_truth.json"))
tab = collections.Counter()
for row in csv.DictReader(open(f"{BASE}/results/sim_filtered.tsv"), delimiter="\t"):
    if row["primary"] == "1":
        tab[(truth[row["read"].split("/")[0]], row["class"])] += 1
out = {f"{a}->{b}": tab[(a, b)] for a in ["plain", "scar", "control", "other"]
       for b in ["scar", "control", "both", "other"]}
print(json.dumps(out, indent=1))
json.dump(out, open(f"{BASE}/results/sim_validation.json", "w"), indent=1)
