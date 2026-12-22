#!/usr/bin/env python3
"""QC only (not frozen detector): primary MAPQ>=20 gene counts from SAM
(rname->gene via phase0/results/principal_tx.tsv) + principal-transcript
exon-boundary-spanning read count (phase0/data/exons.json).
Boundary-spanning: primary MAPQ>=20 alignment reference span
[pos0, pos0+ref_span) with pos0 < b < pos0+ref_span for >=1 internal
exon boundary b of that principal transcript. Also flank>=10 variant:
pos0 <= b-10 and pos0+ref_span >= b+10.
Usage: gene_counts_junction.py SAM CODE OUT_TSV OUT_JSON
"""
import sys, re, json, collections, os
BASE = os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase0")
sam, code, out_tsv, out_json = sys.argv[1:5]
tx_gene = {}
with open(f"{BASE}/results/principal_tx.tsv") as fh:
    next(fh)
    for line in fh:
        tx, gid, gname, ln = line.rstrip("\n").split("\t")
        tx_gene[tx] = gname
exons = {k: [tuple(x) for x in v] for k, v in json.load(open(f"{BASE}/data/exons.json")).items()}
bounds = {tx: [e for s, e in ex[:-1]] for tx, ex in exons.items() if len(ex) > 1}
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
gene_counts = collections.Counter()
n_mapq20 = n_span = n_span10 = 0
with open(sam) as fh:
    for line in fh:
        if line.startswith("@"):
            continue
        f = line.split("\t", 6)
        flag = int(f[1])
        if flag & 0x4 or flag & 0x100 or flag & 0x800:
            continue
        if int(f[4]) < 20:
            continue
        n_mapq20 += 1
        rname = f[2]
        gene_counts[tx_gene.get(rname, "?")] += 1
        bs = bounds.get(rname)
        if bs:
            pos0 = int(f[3]) - 1
            span = sum(int(n) for n, op in CIG.findall(f[5]) if op in "MDN=X")
            end = pos0 + span
            if any(pos0 < b < end for b in bs):
                n_span += 1
            if any(pos0 <= b - 10 and end >= b + 10 for b in bs):
                n_span10 += 1
with open(out_tsv, "w") as out:
    out.write("gene\tcount\n")
    for gene in sorted(gene_counts):
        out.write(f"{gene}\t{gene_counts[gene]}\n")
res = {"code": code, "mapped_primary_mapq20_sam": n_mapq20,
       "mitd1_mapq20": gene_counts.get("MITD1", 0),
       "genes_with_counts": len(gene_counts),
       "exon_boundary_spanning_reads": n_span,
       "exon_boundary_spanning_per_million_mapped_mapq20": round(n_span / n_mapq20 * 1e6, 2) if n_mapq20 else None,
       "exon_boundary_spanning_flank10_reads": n_span10,
       "exon_boundary_spanning_flank10_per_million": round(n_span10 / n_mapq20 * 1e6, 2) if n_mapq20 else None}
json.dump(res, open(out_json, "w"), indent=1)
print(json.dumps(res))
