#!/usr/bin/env python3
"""Pileup-only from locus alignment SAM (stdin): MITD1/MRPL30 read counts
and fragment-level pileup, same logic as detect_bovine.py pileup addition.
Usage: pileup_locus.py CODE OUT_JSON < sam"""
import sys, json, re, collections
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
TX_GENE = {"ENSBTAT00000005179.5": "MITD1", "ENSBTAT00000005183.7": "MRPL30"}
code, out = sys.argv[1], sys.argv[2]
stats = collections.Counter()
pileup = {g: collections.defaultdict(collections.Counter) for g in TX_GENE.values()}
frag_bases = collections.defaultdict(dict)
cur_name, cur = None, []
def process(name, alns):
    if not alns: return
    stats["reads_seen"] += 1
    prim = [a for a in alns if not (a["flag"] & 0x800) and not (a["flag"] & 0x100) and not (a["flag"] & 0x4)]
    if not prim:
        stats["unmapped"] += 1; return
    p = prim[0]
    gene = TX_GENE.get(p["rname"])
    if gene is None: return
    stats[f"{gene.lower()}_primary_reads"] += 1
    if p["mapq"] < 20: return
    stats[f"{gene.lower()}_mapq20_reads"] += 1
    seq_r = p["seq"]  # SAM SEQ reference-sense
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
for line in sys.stdin:
    if line.startswith("@"): continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 11: continue
    flag = int(f[1])
    mate = "1" if flag & 0x40 else ("2" if flag & 0x80 else "0")
    name = f[0] + "/" + mate
    if name != cur_name:
        process(cur_name, cur); cur_name, cur = name, []
    cur.append({"flag": flag, "rname": f[2],
                "pos": int(f[3]) - 1 if f[3].isdigit() else 0,
                "mapq": int(f[4]), "cigar": f[5], "seq": f[9]})
process(cur_name, cur)
summ = dict(stats); summ["sample"] = code
summ["pileup"] = {g: {str(pos): dict(c) for pos, c in sorted(pileup[g].items())} for g in pileup}
summ["frag_pileup"] = {f"{g}:{pos}": {b: sum(1 for bs in frags.values() if bs == {b}) for b in "ACGT"}
                       | {"ambiguous": sum(1 for bs in frags.values() if len(bs) > 1),
                          "fragments": len(frags)}
                       for (g, pos), frags in sorted(frag_bases.items())}
json.dump(summ, open(out, "w"), indent=1)
print(code, dict(stats), "codon739", summ["frag_pileup"].get("MITD1:739"))
