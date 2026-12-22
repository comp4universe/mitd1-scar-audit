#!/usr/bin/env python3
"""Post-unblinding: per-sample unblinded table + exploratory cell-cycle
sensitivity. Unblinding logged 2026-12-21T13:03:31Z, after blinded primary
model ran end-to-end (results/model_blinded/, 2026-12-21T13:03:18Z).
Cell-cycle score: mean log1p CPM of canonical S markers (MCM2,MCM5,PCNA,
RRM2,TYMS) and G2/M markers (TOP2A,MKI67,CCNB1,CDK1,BIRC5), averaged;
marker set chosen post-unblinding for sensitivity only, NOT decision-changing.
"""
import csv, json, os, sys
import numpy as np
BASE = os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase1")
sys.path.insert(0, f"{BASE}/code")
from primary_model import fit_count_model

key = json.load(open(f"{BASE}/blinding_key.json"))
kmap = {s["code"]: s for s in key["samples"]}
rows = list(csv.DictReader(open(f"{BASE}/results/blinded_summary.tsv"), delimiter="\t"))
S = ["MCM2", "MCM5", "PCNA", "RRM2", "TYMS"]
G2M = ["TOP2A", "MKI67", "CCNB1", "CDK1", "BIRC5"]
out_rows = []
for r in rows:
    k = kmap[r["code"]]
    assert k["group_code"] == r["group"]
    gc = {g: int(c) for g, c in
          (line.rstrip("\n").split("\t") for line in
           open(f"{BASE}/results/{r['code']}_gene_counts.tsv")) if g != "gene"}
    mapped = int(r["mapped_primary_mapq20"])
    def score(genes):
        return float(np.mean([np.log1p(gc.get(g, 0) / mapped * 1e6) for g in genes]))
    r2 = dict(r)
    r2.update(condition=k["condition"], replicate=k["replicate"],
              run_accession=k["run_accession"], gsm=k["gsm"],
              pairs_total=k["pairs_total"],
              depth_fraction=round(6_000_000 / k["pairs_total"], 4),
              cell_cycle_score=round((score(S) + score(G2M)) / 2, 4),
              s_score=round(score(S), 4), g2m_score=round(score(G2M), 4))
    out_rows.append(r2)

fields = ["code", "group", "condition", "replicate", "run_accession", "gsm",
          "pairs_total", "depth_fraction", "mapped_primary_mapq20",
          "scar_events", "scar_per_million", "scar_unique_sites",
          "control_events", "control_per_million", "both_events",
          "both_per_million", "other_events", "other_per_million",
          "mitd1_reads", "mitd1_mapq20", "mycoplasma_per_million_mate1",
          "exon_boundary_spanning_per_million_mapped_mapq20",
          "cell_cycle_score", "s_score", "g2m_score", "top_scar_gene",
          "top_scar_gene_events"]
with open(f"{BASE}/results/per_sample_unblinded.tsv", "w", newline="") as fh:
    wr = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
    wr.writeheader(); wr.writerows(out_rows)

# Exploratory sensitivity: scar/control ~ group(GB=siMITD1) + cell_cycle (centred)
g = np.array([1.0 if r["group"] == "GB" else 0.0 for r in out_rows])
cc = np.array([r["cell_cycle_score"] for r in out_rows], dtype=float)
cc_c = cc - cc.mean()
X = np.column_stack([np.ones(6), g, cc_c])
offset = np.log([int(r["mapped_primary_mapq20"]) for r in out_rows])
res = {"cell_cycle_scores": {r["code"]: r["cell_cycle_score"] for r in out_rows},
       "note": "exploratory sensitivity, marker set post-unblinding, not decision-changing"}
for cls in ("scar", "control"):
    y = [int(r[f"{cls}_events"]) for r in out_rows]
    res[cls] = fit_count_model(y, X, offset, g,
                               label=f"{cls} + cell-cycle (exploratory)")
json.dump(res, open(f"{BASE}/results/cell_cycle_sensitivity.json", "w"), indent=1)
for r in out_rows:
    print(r["code"], r["condition"], "rep", r["replicate"], r["run_accession"],
          "scar/M", r["scar_per_million"], "ctrl/M", r["control_per_million"],
          "MITD1", r["mitd1_reads"], "cc", r["cell_cycle_score"])
for cls in ("scar", "control"):
    m = res[cls]
    print(cls, "adj RR", m.get("rr"), "CI", m.get("ci95_profile_f") or m.get("ci95"),
          "p", m.get("p_lrt_f") or m.get("p_value"))
print("keys in model result:", sorted(res["scar"].keys()))
