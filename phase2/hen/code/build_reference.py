#!/usr/bin/env python3
"""Chicken principal-transcript reference, Ensembl 116 GRCg7b (bGalGal1.mat.broiler).
Same protocol as Phase 0 human: longest protein_coding transcript per gene.
Emits principal_tx.fa, results/principal_tx.tsv, exons.json,
annotated_junctions.json, gene_boundaries.json, principal_exons_genomic.json,
and locus_info.json for MITD1/MRPL30 incl. Asp213 codon genomic coordinate
(numbering of ENSGALT00010038087, 250-aa isoform; canonical 252-aa = Asp215)."""
import gzip, json, os, collections, re
BASE = os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase2/hen")
CDNA = f"{BASE}/data/Gallus_gallus.bGalGal1.mat.broiler.GRCg7b.cdna.all.fa.gz"
GTF = f"{BASE}/data/Gallus_gallus.bGalGal1.mat.broiler.GRCg7b.116.gtf.gz"

best = {}  # gene_id_nv -> (len, tx_id, gene_name, seq)
n = 0
header, parts = None, []
def flush(header, parts):
    global n
    if header is None: return
    seq = "".join(parts).upper()
    f = header[1:].split()
    tx_id = f[0]
    attrs = dict(tok.split(":", 1) for tok in f[2:] if ":" in tok)
    if attrs.get("transcript_biotype") != "protein_coding": return
    gene_id = attrs.get("gene", "").split(".")[0]
    gene_name = attrs.get("gene_symbol", gene_id)
    n += 1
    cur = best.get(gene_id)
    if cur is None or len(seq) > cur[0]:
        best[gene_id] = (len(seq), tx_id, gene_name, seq)
with gzip.open(CDNA, "rt") as fh:
    for line in fh:
        if line.startswith(">"):
            flush(header, parts); header, parts = line.strip(), []
        else:
            parts.append(line.strip())
    flush(header, parts)
print(f"protein_coding transcripts scanned: {n}, genes: {len(best)}")
total = sum(v[0] for v in best.values())
print(f"total principal transcript length: {total/1e6:.1f} Mb")
with open(f"{BASE}/data/principal_tx.fa", "w") as out, \
     open(f"{BASE}/results/principal_tx.tsv", "w") as tab:
    tab.write("tx_id\tgene_id\tgene_name\tlength\n")
    for gene_id, (ln, tx_id, gene_name, seq) in sorted(best.items(), key=lambda kv: kv[1][1]):
        out.write(f">{tx_id}\n")
        for i in range(0, ln, 60): out.write(seq[i:i+60] + "\n")
        tab.write(f"{tx_id}\t{gene_id}\t{gene_name}\t{ln}\n")
principal = {v[1].split(".")[0]: (v[1], gid, v[0]) for gid, v in best.items()}
for gid, (ln, tx_id, gene_name, seq) in best.items():
    if gene_name in ("MITD1", "MRPL30"):
        print(gene_name, "principal:", tx_id, gid, ln)

# GTF: exons all transcripts + CDS for MITD1 transcripts
tx_exons = collections.defaultdict(list)
cds = collections.defaultdict(list)   # tx_nv -> [(chrom,start,end,strand,gene_id)]
gene_info = {}
with gzip.open(GTF, "rt") as fh:
    for line in fh:
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9: continue
        mt = re.search(r'transcript_id "([^"]+)"', f[8])
        mg = re.search(r'gene_id "([^"]+)"', f[8])
        mn = re.search(r'gene_name "([^"]+)"', f[8])
        if f[2] == "gene" and mg:
            gene_info[mg.group(1)] = {"gene_name": mn.group(1) if mn else None,
                "chrom": f[0], "start": int(f[3]), "end": int(f[4]), "strand": f[6]}
        if not mt or not mg: continue
        if f[2] == "exon":
            tx_exons[mt.group(1)].append((f[0], int(f[3]), int(f[4]), f[6], mg.group(1)))
        elif f[2] == "CDS":
            cds[mt.group(1)].append((f[0], int(f[3]), int(f[4]), f[6], mg.group(1)))

junctions = set(); boundaries = collections.defaultdict(set)
for tx_nv, ivs in tx_exons.items():
    ivs_sorted = sorted(set(ivs), key=lambda x: x[1])
    strand = ivs_sorted[0][3]; gene = ivs_sorted[0][4]; chrom = ivs_sorted[0][0]
    for _, s, e, _, _ in ivs_sorted:
        boundaries[(gene, chrom)].add(s); boundaries[(gene, chrom)].add(e)
    ordered = ivs_sorted if strand == "+" else ivs_sorted[::-1]
    for (c1, s1, e1, _, _), (c2, s2, e2, _, _) in zip(ordered, ordered[1:]):
        if strand == "+": junctions.add((gene, chrom, e1, s2))
        else: junctions.add((gene, chrom, s1, e2))
print(f"transcripts {len(tx_exons)}, annotated junctions {len(junctions)}")
json.dump([list(j) for j in junctions], open(f"{BASE}/data/annotated_junctions.json", "w"))
json.dump({f"{g}|{c}": sorted(v) for (g, c), v in boundaries.items()},
          open(f"{BASE}/data/gene_boundaries.json", "w"))

out, exons_out, mismatch = {}, {}, 0
for tx_nv, (tx, gid, ln) in principal.items():
    if tx_nv not in tx_exons: continue
    ivs = sorted(set(tx_exons[tx_nv]), key=lambda x: x[1])
    strand = ivs[0][3]; chrom = ivs[0][0]
    ordered = ivs if strand == "+" else ivs[::-1]
    coords, pos = [], 0
    for _, s, e, _, _ in ordered:
        length = e - s + 1
        coords.append([pos, pos + length, s, e]); pos += length
    if pos != ln: mismatch += 1; continue
    out[tx] = {"gene_id": gid, "chrom": chrom, "strand": strand, "exons": coords}
    exons_out[tx] = [[c[0], c[1]] for c in coords]
print(f"principal mapped {len(out)}, length-mismatch skipped {mismatch}")
json.dump(out, open(f"{BASE}/data/principal_exons_genomic.json", "w"))
json.dump(exons_out, open(f"{BASE}/data/exons.json", "w"))

# Locus info: MITD1 / MRPL30 genes, transcripts, Asp213 codon
locus = {}
for gid, info in gene_info.items():
    if info["gene_name"] in ("MITD1", "MRPL30"):
        locus[info["gene_name"]] = dict(info, gene_id=gid)
# codon 213 of ENSGALT00010038087: CDS nt 637-639 (1-based in CDS)
def cds_genomic(tx_nv, cds_pos_list):
    ivs = sorted(set(cds[tx_nv]), key=lambda x: x[1])
    strand = ivs[0][3]
    ordered = ivs if strand == "+" else ivs[::-1]
    res, pos = {}, 0
    for chrom, s, e, st, g in ordered:
        length = e - s + 1
        for p in cds_pos_list:
            if pos < p <= pos + length:
                off = p - pos - 1
                res[p] = (chrom, s + off if strand == "+" else e - off, strand)
        pos += length
    return res, pos
for tx_nv, codon in [("ENSGALT00010038087", 213), ("ENSGALT00010038082", 215)]:
    if tx_nv in cds:
        poss = [3*codon-2, 3*codon-1, 3*codon]
        res, cds_len = cds_genomic(tx_nv, poss)
        locus[f"{tx_nv}_codon{codon}"] = {"cds_len": cds_len,
            "genomic": {str(p): res[p] for p in poss}}
        print(tx_nv, "codon", codon, res, "cds_len", cds_len)
json.dump(locus, open(f"{BASE}/results/locus_info.json", "w"), indent=1)
print(json.dumps(locus, indent=1))
