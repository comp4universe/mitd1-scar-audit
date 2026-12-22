#!/usr/bin/env python3
"""Annotated splice junctions + exon boundaries (all Ensembl 110 transcripts),
and principal-transcript exon genomic mapping for detector filtering."""
import gzip, json, os, collections, re
BASE = os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase0")
principal = {}
with open(f"{BASE}/results/principal_tx.tsv") as fh:
    next(fh)
    for line in fh:
        tx, gid, gname, ln = line.rstrip("\n").split("\t")
        principal[tx.split(".")[0]] = (tx, gid.split(".")[0], int(ln))
tx_exons = collections.defaultdict(list)   # tx_nv -> [(gstart,gend,strand,gene_id)]
with gzip.open(f"{BASE}/data/Homo_sapiens.GRCh38.110.gtf.gz", "rt") as fh:
    for line in fh:
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "exon": continue
        mt = re.search(r'transcript_id "([^"]+)"', f[8])
        mg = re.search(r'gene_id "([^"]+)"', f[8])
        if not mt or not mg: continue
        tx_exons[mt.group(1)].append((f[0], int(f[3]), int(f[4]), f[6], mg.group(1)))
junctions = set()      # (gene_id, chrom, last_retained_genomic, first_retained_genomic)
boundaries = collections.defaultdict(set)  # (gene_id, chrom) -> set of exon start/end genomic bases
for tx_nv, ivs in tx_exons.items():
    ivs_sorted = sorted(set(ivs), key=lambda x: x[1])
    strand = ivs_sorted[0][3]; gene = ivs_sorted[0][4]; chrom = ivs_sorted[0][0]
    for _, s, e, _, _ in ivs_sorted:
        boundaries[(gene, chrom)].add(s); boundaries[(gene, chrom)].add(e)
    ordered = ivs_sorted if strand == "+" else ivs_sorted[::-1]
    for (c1, s1, e1, _, _), (c2, s2, e2, _, _) in zip(ordered, ordered[1:]):
        if strand == "+":
            junctions.add((gene, chrom, e1, s2))
        else:
            junctions.add((gene, chrom, s1, e2))
print(f"transcripts {len(tx_exons)}, annotated junctions {len(junctions)}, genes w boundaries {len(boundaries)}")
json.dump([list(j) for j in junctions], open(f"{BASE}/data/annotated_junctions.json", "w"))
json.dump({f"{g}|{c}": sorted(v) for (g, c), v in boundaries.items()},
          open(f"{BASE}/data/gene_boundaries.json", "w"))
# principal exon genomic mapping: tx -> {gene_id, chrom, strand, exons:[[tx_s,tx_e,g_s,g_e],...]}
out = {}
for tx_nv, (tx, gid, ln) in principal.items():
    ivs = sorted(set(tx_exons[tx_nv]), key=lambda x: x[1])
    strand = ivs[0][3]; chrom = ivs[0][0]
    ordered = ivs if strand == "+" else ivs[::-1]
    coords, pos = [], 0
    for _, s, e, _, _ in ordered:
        length = e - s + 1
        coords.append([pos, pos + length, s, e]); pos += length
    assert pos == ln, (tx, pos, ln)
    out[tx] = {"gene_id": gid, "chrom": chrom, "strand": strand, "exons": coords}
json.dump(out, open(f"{BASE}/data/principal_exons_genomic.json", "w"))
print("principal mapped", len(out))
