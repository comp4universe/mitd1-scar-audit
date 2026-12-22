#!/usr/bin/env python3
"""Bovine principal-transcript reference, adapted from phase0
build_reference.py + build_exons.py + build_junctions.py (logic unchanged:
longest protein_coding transcript per gene; exon tx-coords; annotated
junctions + gene boundaries from all transcripts).
Source: Ensembl release 116, Bos taurus ARS-UCD2.0 cDNA + GTF.
Outputs in ../data/ref/ and ../results/principal_tx.tsv"""
import gzip, json, os, collections, re
BASE = os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase2/cattle")
REF = f"{BASE}/data/ref"
CDNA = f"{REF}/Bos_taurus.ARS-UCD2.0.cdna.all.fa.gz"
GTF = f"{REF}/Bos_taurus.ARS-UCD2.0.116.gtf.gz"

best = {}  # gene_id -> (len, tx_id, gene_name, seq)
n = 0
with gzip.open(CDNA, "rt") as fh:
    header, parts = None, []
    def flush(header, parts):
        global n
        if header is None: return
        seq = "".join(parts).upper()
        m_tx = re.match(r">(\S+)", header)
        m_gene = re.search(r"gene:(\S+)", header)
        m_tb = re.search(r"transcript_biotype:(\S+)", header)
        m_sym = re.search(r"gene_symbol:(\S+)", header)
        if not (m_tx and m_gene and m_tb): return
        if m_tb.group(1) != "protein_coding": return
        n += 1
        tx_id, gene_id = m_tx.group(1), m_gene.group(1)
        gene_name = m_sym.group(1) if m_sym else gene_id.split(".")[0]
        cur = best.get(gene_id)
        if cur is None or len(seq) > cur[0]:
            best[gene_id] = (len(seq), tx_id, gene_name, seq)
    for line in fh:
        if line.startswith(">"):
            flush(header, parts); header, parts = line.strip(), []
        else:
            parts.append(line.strip())
    flush(header, parts)
print(f"protein_coding transcripts scanned: {n}, genes: {len(best)}")
print(f"total principal length: {sum(v[0] for v in best.values())/1e6:.1f} Mb")
with open(f"{REF}/principal_tx.fa", "w") as out, \
     open(f"{BASE}/results/principal_tx.tsv", "w") as tab:
    tab.write("tx_id\tgene_id\tgene_name\tlength\n")
    for gene_id, (ln, tx_id, gene_name, seq) in sorted(best.items(), key=lambda kv: kv[1][1]):
        out.write(f">{tx_id}\n")
        for i in range(0, ln, 60): out.write(seq[i:i+60] + "\n")
        tab.write(f"{tx_id}\t{gene_id}\t{gene_name}\t{ln}\n")
for gene_id, (ln, tx_id, gene_name, seq) in best.items():
    if gene_name in ("MITD1", "MRPL30"):
        print(gene_name, "principal:", tx_id, gene_id, ln)

principal = {v[1].split(".")[0]: (v[1], gid.split(".")[0], v[0]) for gid, v in best.items()}
tx_exons = collections.defaultdict(list)
with gzip.open(GTF, "rt") as fh:
    for line in fh:
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "exon": continue
        mt = re.search(r'transcript_id "([^"]+)"', f[8])
        mg = re.search(r'gene_id "([^"]+)"', f[8])
        if not mt or not mg: continue
        tx_exons[mt.group(1)].append((f[0], int(f[3]), int(f[4]), f[6], mg.group(1)))

# exons.json (tx coords) + principal_exons_genomic.json
exons_out, genomic_out, mismatch, missing = {}, {}, 0, 0
for tx_nv, (tx, gid, ln) in principal.items():
    if tx_nv not in tx_exons:
        missing += 1; continue
    ivs = sorted(set(tx_exons[tx_nv]), key=lambda x: x[1])
    strand, chrom = ivs[0][3], ivs[0][0]
    ordered = ivs if strand == "+" else ivs[::-1]
    coords, gcoords, pos = [], [], 0
    for _, s, e, _, _ in ordered:
        length = e - s + 1
        coords.append([pos, pos + length]); gcoords.append([pos, pos + length, s, e])
        pos += length
    if pos != ln: mismatch += 1
    exons_out[tx] = coords
    genomic_out[tx] = {"gene_id": gid, "chrom": chrom, "strand": strand, "exons": gcoords}
print(f"principal {len(principal)}, with exons {len(exons_out)}, missing {missing}, length-mismatch {mismatch}")
json.dump(exons_out, open(f"{REF}/exons.json", "w"))
json.dump(genomic_out, open(f"{REF}/principal_exons_genomic.json", "w"))

junctions = set(); boundaries = collections.defaultdict(set)
for tx_nv, ivs in tx_exons.items():
    ivs_sorted = sorted(set(ivs), key=lambda x: x[1])
    strand, gene, chrom = ivs_sorted[0][3], ivs_sorted[0][4], ivs_sorted[0][0]
    for _, s, e, _, _ in ivs_sorted:
        boundaries[(gene, chrom)].add(s); boundaries[(gene, chrom)].add(e)
    ordered = ivs_sorted if strand == "+" else ivs_sorted[::-1]
    for (c1, s1, e1, _, _), (c2, s2, e2, _, _) in zip(ordered, ordered[1:]):
        junctions.add((gene, chrom, e1, s2) if strand == "+" else (gene, chrom, s1, e2))
print(f"transcripts {len(tx_exons)}, annotated junctions {len(junctions)}, genes w boundaries {len(boundaries)}")
json.dump([list(j) for j in junctions], open(f"{REF}/annotated_junctions.json", "w"))
json.dump({f"{g}|{c}": sorted(v) for (g, c), v in boundaries.items()},
          open(f"{REF}/gene_boundaries.json", "w"))
