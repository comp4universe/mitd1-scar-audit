#!/usr/bin/env python3
"""Build principal-transcript reference from GENCODE v44 transcripts fasta.
One longest protein_coding transcript per gene. Also emit transcript table.
Exon boundaries added later from GTF by add_exons.py."""
import gzip, sys, collections, json, os
BASE = os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase0")
src = f"{BASE}/data/gencode.v44.transcripts.fa.gz"
best = {}  # gene_id -> (len, tx_id, gene_name, seq)
n = 0
with gzip.open(src, "rt") as fh:
    header, seq_parts = None, []
    def flush(header, seq_parts):
        global n
        if header is None: return
        seq = "".join(seq_parts).upper()
        f = header[1:].split("|")
        # ENST|ENSG|OTTHUMG|OTTHUMT|tx_name|gene_name|len|tx_type|
        if len(f) < 8: return
        tx_id, gene_id, gene_name, tx_type = f[0], f[1], f[5], f[7]
        if tx_type != "protein_coding": return
        n += 1
        cur = best.get(gene_id)
        if cur is None or len(seq) > cur[0]:
            best[gene_id] = (len(seq), tx_id, gene_name, seq)
    for line in fh:
        if line.startswith(">"):
            flush(header, seq_parts); header, seq_parts = line.strip(), []
        else:
            seq_parts.append(line.strip())
    flush(header, seq_parts)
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
# MITD1 check
for gene_id, (ln, tx_id, gene_name, seq) in best.items():
    if gene_name == "MITD1":
        print("MITD1 principal:", tx_id, gene_id, ln)
