#!/usr/bin/env python3
"""Independent MITD1 scar detector v2 (Phase 0).
Stage 1: minimap2 -x sr -a vs principal transcripts -> candidate reads
(primary mapped with soft-clip>=20, supplementary alignment, CIGAR D>=5,
or NM>=8) + denominators + MITD1 counts.
Stage 2: exact junction search within primary transcript using read 16-mer
anchors (step 16) located by str.find; anchor pairs implying deletion>=5
are refined to exact split s / cuts L,R by exact-flank maximisation.
Require exact flanks >=15nt both sides. Microhomology ambiguity classes
recorded. Primary filter: intra-exon cuts >=5nt from exon ends.
Motif scar: prev{G,T} first-del{A,C} last-del{G,T} after{A,C};
control:    prev{A,C} first-del{G,T} last-del{A,C} after{G,T}. Prior ~1/16.
"""
import re, json, os, argparse, collections
BASE = os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase2/cattle")
# ADAPTATION (cattle): bovine principal reference; MITD1+MRPL30 counts;
# fragment-level pileup at MITD1 codon tx positions + read-level pileup over
# MITD1/MRPL30 principal transcripts for RNA variant discovery.
PILEUP_GENES = {"MITD1", "MRPL30"}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
K = 16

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

def classify(seq, L, R):
    if L < 1 or R >= len(seq) or R <= L: return "edge"
    prev, fd, ld, after = seq[L-1], seq[L], seq[R-1], seq[R]
    if prev in "GT" and fd in "AC" and ld in "GT" and after in "AC": return "scar"
    if prev in "AC" and fd in "GT" and ld in "AC" and after in "GT": return "control"
    return "other"

def intra_exon(exons, L, R, margin=5):
    return any(s + margin <= L and R <= e - margin for s, e in exons)

def occurrences(seq, kmer, cap=5):
    out, start = [], 0
    while len(out) < cap:
        i = seq.find(kmer, start)
        if i < 0: break
        out.append(i); start = i + 1
    return out

def find_junctions(T, seq, center=None):
    # restrict anchor search to window around primary alignment if given
    offset = 0
    if center is not None and len(seq) > 8000:
        lo = max(0, center - 12000); hi = min(len(seq), center + 12000)
        seq = seq[lo:hi]; offset = lo
    anchors = []  # (read_pos, [tx_pos...])
    for pos in range(0, len(T) - K + 1, K):
        occ = occurrences(seq, T[pos:pos+K])
        if len(occ)==1: anchors.append((pos, occ))
    offsets = set(occ[0] - pos for pos, occ in anchors)
    if len(offsets) <= 1:
        return []
    found = {}
    for i in range(len(anchors)):
        pi, occ_i = anchors[i]
        for j in range(i + 1, len(anchors)):
            pj, occ_j = anchors[j]
            for p in occ_i:
                for q in occ_j:
                    dele = (q - p) - (pj - pi)
                    if dele < 5 or dele > 5000: continue
                    # scan split s between anchors (allow inside anchor span)
                    best = None
                    for s in range(pi + 10, pj + K - 9):
                        if s < 15 or s > len(T) - 15: continue
                        L = p + (s - pi); R = q + (s - pj)
                        if L < 15 or R + 15 > len(seq): continue
                        # speed only: C-level slice equality pre-check for
                        # lo>=15 / ro>=15 (identical logic, validated)
                        if T[s-15:s] != seq[L-15:L]: continue
                        if T[s:s+15] != seq[R:R+15]: continue
                        lo = 15
                        while lo < 40 and s - lo - 1 >= 0 and L - lo - 1 >= 0 and T[s-lo-1] == seq[L-lo-1]: lo += 1
                        ro = 15
                        while ro < 40 and s + ro < len(T) and R + ro < len(seq) and T[s+ro] == seq[R+ro]: ro += 1
                        score = (min(lo, ro), lo + ro)
                        if best is None or score > best[0]:
                            best = (score, s, L, R, lo, ro)
                    if best:
                        _, s, L, R, lo, ro = best
                        L += offset; R += offset
                        key = (L, R)
                        if key not in found or (lo + ro) > found[key][3] + found[key][4]:
                            found[key] = (s, L, R, lo, ro)
    return list(found.values())

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sam", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--ref", default=f"{BASE}/data/ref/principal_tx.fa")
    ap.add_argument("--exons", default=f"{BASE}/data/ref/exons.json")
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
    stats = collections.Counter(); events = []
    pileup = {g: collections.defaultdict(collections.Counter) for g in PILEUP_GENES}
    frag_bases = collections.defaultdict(dict)  # (gene,txpos) -> fragname -> set(bases)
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
        if gene == "MRPL30": stats["mrpl30_primary_reads"] += 1
        if gene in PILEUP_GENES and p["mapq"] >= 20:
            # SAM SEQ is stored reference-sense (revcomped when flag 0x10), as detect2 assumes
            seq_r = p["seq"]
            tpos, rpos = p["pos"], 0
            for n_op, op in [(int(n), o) for n, o in CIG.findall(p["cigar"])]:
                if op in "M=X":
                    for k in range(n_op):
                        b = seq_r[rpos + k].upper()
                        if b in "ACGT":
                            pileup[gene][tpos + k][b] += 1
                            frag_bases[(gene, tpos + k)].setdefault(name.rsplit("/", 1)[0], set()).add(b)
                    tpos += n_op; rpos += n_op
                elif op in "DN": tpos += n_op
                elif op in "IS": rpos += n_op
        ops = [(int(n), op) for n, op in CIG.findall(p["cigar"])]
        clip = max([n for n, op in ops if op in "SH"] or [0])
        has_d = any(op == "D" and n >= 5 for n, op in ops)
        has_supp = any(a["flag"] & 0x800 for a in alns)
        if p["mapq"] < 20:
            return
        if not (clip >= 20 or has_d or has_supp or p["nm"] >= 8):
            return
        stats["candidate_reads"] += 1
        seq = seqs.get(p["rname"], "")
        if not seq: return
        T = p["seq"]
        ex = exons.get(p["rname"], [(0, len(seq))])
        clustered = {}
        for s, L, R, lo, ro in find_junctions(T, seq, center=p["pos"]):
            # canonicalise to leftmost equivalent junction
            while L > 0 and R > 0 and seq[L-1] == seq[R-1]:
                L -= 1; R -= 1
            key = (L, R)
            if key not in clustered or lo + ro > clustered[key][3] + clustered[key][4]:
                clustered[key] = (s, L, R, lo, ro)
        for s, L, R, lo, ro in clustered.values():
            # full equivalence range (microhomology)
            dmax = 0
            while L + dmax < len(seq) and R + dmax < len(seq) and seq[L+dmax] == seq[R+dmax]:
                dmax += 1
            classes = set(classify(seq, L + d, R + d) for d in range(dmax + 1)
                          if L + d >= 1 and R + d < len(seq))
            if "scar" in classes and "control" in classes: cls = "both"
            elif "scar" in classes: cls = "scar"
            elif "control" in classes: cls = "control"
            else: cls = "other"
            events.append([name, args.sample, p["rname"], gene, "exactJ", L, R, R - L,
                           cls, int(intra_exon(ex, L, R)), p["mapq"], s, lo, ro,
                           ";".join(sorted(classes)) + f"|mh{dmax}"])
    with open(args.sam) as fh:
        for line in fh:
            if line.startswith("@"): continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 11: continue
            flag = int(f[1])
            mate = "1" if flag & 0x40 else ("2" if flag & 0x80 else "0")
            name = f[0] + "/" + mate
            if name != cur_name:
                process(cur_name, cur); cur_name, cur = name, []
            nm = 0
            for tag in f[11:]:
                if tag.startswith("NM:i:"): nm = int(tag[5:])
            cur.append({"flag": flag, "rname": f[2], "pos": int(f[3]) - 1 if f[3].isdigit() else 0, "mapq": int(f[4]),
                        "cigar": f[5], "seq": f[9], "nm": nm})
        process(cur_name, cur)
    with open(args.events_out, "w") as out:
        out.write("read\tsample\ttx\tgene\tkind\tL\tR\tdel_len\tclass\tintra_exon\tmapq\tsplit\tflank_left\tflank_right\tambig_classes\n")
        for e in events: out.write("\t".join(str(x) for x in e) + "\n")
    summ = dict(stats); summ["sample"] = args.sample
    for cls in ["scar", "control", "other", "both"]:
        for minlen in [5, 20, 50]:
            for ie in [1, 0]:
                summ[f"exactJ_{cls}_intraexon{ie}_del>={minlen}"] = sum(
                    1 for e in events if e[8] == cls and e[9] == ie and e[7] >= minlen and e[10] >= 20 and int(e[14].split('|mh')[1]) <= 2)
    summ["pileup"] = {g: {str(pos): dict(c) for pos, c in sorted(pileup[g].items())}
                      for g in PILEUP_GENES}
    summ["frag_pileup"] = {f"{g}:{pos}": {b: sum(1 for bs in frags.values() if bs == {b})
                                          for b in "ACGT"}
                           | {"ambiguous": sum(1 for bs in frags.values() if len(bs) > 1),
                              "fragments": len(frags)}
                           for (g, pos), frags in sorted(frag_bases.items())}
    json.dump(summ, open(args.summary_out, "w"), indent=1)
    summ.pop("pileup"); summ.pop("frag_pileup")
    print(json.dumps(summ, indent=1))

if __name__ == "__main__":
    main()
