#!/usr/bin/env python3
"""Independent MITD1 scar detector (Phase 0).
Input: SAM from minimap2 -x sr -a against principal-transcript reference.
Events: (A) CIGAR deletions >=5nt in primary alignment;
        (B) split alignments (primary+supplementary, same transcript/strand)
            implying a deletion >=5nt.
Primary filter: both inferred cuts inside a single annotated exon, >=5nt
from exon ends; segments >=25nt aligned; MAPQ>=10; exact-match >=15nt on
both sides of junction (split events).
Motif (scar):    cut1 prev base in {G,T}, first deleted in {A,C};
                 last deleted in {G,T}, first retained after in {A,C}.
Control motif:   prev in {A,C}, first deleted in {G,T};
                 last deleted in {A,C}, first retained after in {G,T}.
Both have prior ~1/16 for random deletions. All events >=5nt are written
with length + class so thresholds can be audited post hoc.
"""
import sys, re, json, os, argparse, collections

BASE = os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase0")
CIG = re.compile(r"(\d+)([MIDNSHP=X])")

def load_fasta(path):
    seqs, name, parts = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name: seqs[name] = "".join(parts)
                name, parts = line[1:].split()[0], []
            else: parts.append(line.strip())
    if name: seqs[name] = "".join(parts)
    return seqs

def parse_cigar(cigar):
    return [(int(n), op) for n, op in CIG.findall(cigar)]

def ref_span(ops):
    return sum(n for n, op in ops if op in "MDN=X")

def query_interval(ops, seq_len):
    # aligned interval in SEQ coordinates (SAM SEQ is ref-sense)
    lclip = ops[0][0] if ops and ops[0][1] in "SH" else 0
    rclip = ops[-1][0] if ops and ops[-1][1] in "SH" else 0
    return lclip, seq_len - rclip

def classify(seq, L, R):
    """L = first deleted index, R = first retained after deletion."""
    if L < 1 or R >= len(seq) or R <= L: return "edge"
    prev, first_del, last_del, after = seq[L-1], seq[L], seq[R-1], seq[R]
    scar = prev in "GT" and first_del in "AC" and last_del in "GT" and after in "AC"
    ctrl = prev in "AC" and first_del in "GT" and last_del in "AC" and after in "GT"
    if scar: return "scar"
    if ctrl: return "control"
    return "other"

def intra_exon(exons, L, R, margin=5):
    for s, e in exons:
        if s + margin <= L and R <= e - margin:
            return True
    return False

def exact_flanks(T, split, seq, L, R, need=15):
    """Exact match of T around split vs tx around junction."""
    left_ok = 0
    i = 1
    while i <= need and split - i >= 0 and L - i >= 0 and T[split-i] == seq[L-i]:
        left_ok += 1; i += 1
    right_ok = 0
    i = 0
    while i < need and split + i < len(T) and R + i < len(seq) and T[split+i] == seq[R+i]:
        right_ok += 1; i += 1
    return left_ok, right_ok

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sam", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--ref", default=f"{BASE}/data/principal_tx.fa")
    ap.add_argument("--exons", default=f"{BASE}/data/exons.json")
    ap.add_argument("--events-out", required=True)
    ap.add_argument("--summary-out", required=True)
    args = ap.parse_args()

    seqs = load_fasta(args.ref)
    exons = {}
    if os.path.exists(args.exons):
        exons = {k: [tuple(x) for x in v] for k, v in json.load(open(args.exons)).items()}
    tx_gene = {}
    tab = f"{BASE}/results/principal_tx.tsv"
    if os.path.exists(tab):
        with open(tab) as fh:
            next(fh)
            for line in fh:
                tx, gid, gname, ln = line.rstrip("\n").split("\t")
                tx_gene[tx] = gname

    stats = collections.Counter()
    events = []
    # group alignments by read name (minimap2 SAM is grouped by query)
    cur_name, cur = None, []
    def process(name, alns):
        if not alns: return
        stats["reads_seen"] += 1
        prim = [a for a in alns if not (a["flag"] & 0x800) and not (a["flag"] & 0x100) and not (a["flag"] & 0x4)]
        if not prim:
            stats["unmapped"] += 1; return
        p = prim[0]
        stats["mapped_primary"] += 1
        if p["mapq"] >= 20: stats["mapped_primary_mapq20"] += 1
        gene = tx_gene.get(p["rname"], "?")
        if gene == "MITD1": stats["mitd1_primary_reads"] += 1
        seq = seqs.get(p["rname"], "")
        ex = exons.get(p["rname"], [(0, len(seq))])
        T = p["seq"]
        # (A) CIGAR deletions in primary
        rpos, qpos = p["pos"], 0
        for n, op in p["ops"]:
            if op in "M=X":
                rpos += n; qpos += n
            elif op == "D":
                if n >= 5:
                    L, R = rpos, rpos + n
                    cls = classify(seq, L, R)
                    ie = intra_exon(ex, L, R)
                    events.append([name, args.sample, p["rname"], gene, "cigarD", L, R, n, cls, int(ie), p["mapq"], qpos])
                rpos += n
            elif op in "IS":
                qpos += n
            elif op == "N":
                rpos += n
        # (B) split alignments
        supps = [a for a in alns if (a["flag"] & 0x800) and not (a["flag"] & 0x4)]
        for s in supps:
            if s["rname"] != p["rname"]: continue
            if (s["flag"] & 0x10) != (p["flag"] & 0x10): continue
            if min(p["mapq"], s["mapq"]) < 10: continue
            segs = sorted([p, s], key=lambda a: a["pos"])
            a1, a2 = segs
            L = a1["pos"] + ref_span(a1["ops"])   # first deleted (approx)
            R = a2["pos"]                          # first retained after
            dele = R - L
            if dele < 5: continue
            q1s, q1e = query_interval(a1["ops"], len(T))
            q2s, q2e = query_interval(a2["ops"], len(T))
            if (q1e - q1s) < 25 or (q2e - q2s) < 25: continue
            # query adjacency: overlap (microhomology) or small gap
            gap = q2s - q1e
            if gap < -10 or gap > 10: continue
            split = q1e
            # refine: try shifts d of (L,R) keeping deletion length, exact flanks
            best = None
            for d in range(-5, 6):
                lo, ro = exact_flanks(T, split, seq, L + d, R + d, need=20)
                score = lo + ro
                if best is None or score > best[0]:
                    best = (score, d, lo, ro)
            score, d, lo, ro = best
            Lr, Rr = L + d, R + d
            cls = classify(seq, Lr, Rr)
            ie = intra_exon(ex, Lr, Rr)
            events.append([name, args.sample, p["rname"], gene, "split", Lr, Rr, dele, cls, int(ie), min(p["mapq"], s["mapq"]), split, lo, ro, gap])
    with open(args.sam) as fh:
        for line in fh:
            if line.startswith("@"): continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 11: continue
            name, flag = f[0], int(f[1])
            if name != cur_name:
                process(cur_name, cur); cur_name, cur = name, []
            if flag & 0x4:
                cur.append({"flag": flag, "rname": "*", "pos": 0, "mapq": 0, "ops": [], "seq": f[9]})
            else:
                cur.append({"flag": flag, "rname": f[2], "pos": int(f[3]) - 1,
                            "mapq": int(f[4]), "ops": parse_cigar(f[5]), "seq": f[9]})
        process(cur_name, cur)

    with open(args.events_out, "w") as out:
        out.write("read\tsample\ttx\tgene\tkind\tL\tR\tdel_len\tclass\tintra_exon\tmapq\tsplit\tflank_left\tflank_right\tquery_gap\n")
        for e in events:
            e = e + [""] * (15 - len(e))
            out.write("\t".join(str(x) for x in e) + "\n")
    # summary counts: primary filter intra_exon=1; split needs flanks>=15
    summ = dict(stats)
    for kind in ["cigarD", "split"]:
        for cls in ["scar", "control", "other"]:
            for minlen in [5, 20, 50]:
                c = 0
                for e in events:
                    if e[4] != kind or e[8] != cls or e[9] != 1 or e[7] < minlen: continue
                    if kind == "split" and (len(e) < 14 or e[12] < 15 or e[13] < 15): continue
                    c += 1
                summ[f"{kind}_{cls}_intraexon_del>={minlen}"] = c
    summ["sample"] = args.sample
    json.dump(summ, open(args.summary_out, "w"), indent=1)
    print(json.dumps(summ, indent=1))

if __name__ == "__main__":
    main()
