#!/usr/bin/env python3
"""Build phase1/results/blinded_summary.tsv from per-code frozen outputs.
Verifies against *_filtered_summary.json, gene-count sums, QC mapped count,
and recounts primary events/top scar gene from *_filtered.tsv."""
import csv, json, collections, os
ROOT = os.path.expanduser("~/workspace/anthropic-conjectures-astra")
RES = f"{ROOT}/phase1/results"
groups = {}
with open(f"{RES}/blinded_manifest.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        groups[r["code"]] = r["group_code"]
rows = []
for code in ["P1", "P2", "P3", "P4", "P5", "P6"]:
    fs = json.load(open(f"{RES}/{code}_filtered_summary.json"))
    qc = json.load(open(f"{RES}/{code}_qc.json"))
    my = json.load(open(f"{RES}/{code}_mycoplasma.json"))
    assert fs["sample"] == code
    assert qc["mapped_primary_mapq20_sam"] == fs["mapped_primary_mapq20"], code
    gc = {}
    with open(f"{RES}/{code}_gene_counts.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            gc[r["gene"]] = int(r["count"])
    assert sum(gc.values()) == fs["mapped_primary_mapq20"], (code, sum(gc.values()))
    assert gc.get("MITD1", 0) == qc["mitd1_mapq20"], code
    # recount primary events + top scar gene from filtered TSV
    recount = collections.Counter(); scar_genes = collections.Counter()
    with open(f"{RES}/{code}_filtered.tsv") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        cols = rd.fieldnames
        for r in rd:
            if r["primary"] == "1":
                for ml in (5, 20, 50):
                    if int(r["del_len"]) >= ml:
                        recount[(r["class"], ml)] += 1
                if r["class"] == "scar" and int(r["del_len"]) >= 5:
                    scar_genes[r["gene"]] += 1
    for cls in ("scar", "control", "both", "other"):
        for ml in (5, 20, 50):
            assert recount[(cls, ml)] == fs[f"primary_{cls}_del>={ml}_events"], (code, cls, ml)
    top_gene, top_n = scar_genes.most_common(1)[0]
    mapped = fs["mapped_primary_mapq20"]
    row = {"code": code, "group": groups[code],
           "reads_seen": fs["reads_seen"], "unmapped": fs["unmapped"],
           "mapped_primary": fs["mapped_primary"],
           "mapped_primary_mapq20": mapped,
           "candidate_reads": fs["candidate_reads"],
           "mitd1_reads": fs["mitd1_primary_reads"],
           "mitd1_mapq20": qc["mitd1_mapq20"]}
    for cls in ("scar", "control", "both", "other"):
        row[f"{cls}_events"] = fs[f"primary_{cls}_del>=5_events"]
        row[f"{cls}_unique_sites"] = fs[f"primary_{cls}_del>=5_unique_sites"]
        row[f"{cls}_per_million"] = fs[f"primary_{cls}_del>=5_per_million_mapped"]
        for ml in (20, 50):
            row[f"{cls}_del>={ml}_events"] = fs[f"primary_{cls}_del>={ml}_events"]
            row[f"{cls}_del>={ml}_unique_sites"] = fs[f"primary_{cls}_del>={ml}_unique_sites"]
            row[f"{cls}_del>={ml}_per_million"] = fs[f"primary_{cls}_del>={ml}_per_million_mapped"]
    row.update({
        "mycoplasma_mapped_primary": my["mycoplasma_mapped_primary"],
        "mycoplasma_per_million_mate1": my["mycoplasma_per_million_mate1"],
        "mycoplasma_mapq20_per_million_mate1": my["mycoplasma_mapq20_per_million_mate1"],
        "exon_boundary_spanning_reads": qc["exon_boundary_spanning_reads"],
        "exon_boundary_spanning_per_million_mapped_mapq20": qc["exon_boundary_spanning_per_million_mapped_mapq20"],
        "exon_boundary_spanning_flank10_per_million": qc["exon_boundary_spanning_flank10_per_million"],
        "top_scar_gene": top_gene, "top_scar_gene_events": top_n,
        "event_tsv": f"phase1/results/{code}_events.tsv",
        "filtered_tsv": f"phase1/results/{code}_filtered.tsv",
        "gene_counts_tsv": f"phase1/results/{code}_gene_counts.tsv"})
    rows.append(row)
    print(code, "filtered_cols=", ",".join(cols))
with open(f"{RES}/blinded_summary.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
    w.writeheader(); w.writerows(rows)
print("WROTE blinded_summary.tsv rows=", len(rows))
for r in rows:
    print(r["code"], r["group"], "mapped20", r["mapped_primary_mapq20"],
          "scar", r["scar_events"], r["scar_per_million"], "uniq", r["scar_unique_sites"],
          "ctrl", r["control_events"], r["control_per_million"], "uniq", r["control_unique_sites"],
          "both", r["both_events"], r["both_per_million"], "other", r["other_events"], r["other_per_million"],
          "mitd1", r["mitd1_reads"], "/", r["mitd1_mapq20"],
          "myco/M", r["mycoplasma_per_million_mate1"],
          "junc/M", r["exon_boundary_spanning_per_million_mapped_mapq20"],
          "topscar", r["top_scar_gene"], r["top_scar_gene_events"],
          "scar20/50", r["scar_del>=20_events"], r["scar_del>=50_events"],
          "ctrl20/50", r["control_del>=20_events"], r["control_del>=50_events"])
