#!/usr/bin/env python3
"""Post-filter detector events: exclude annotated splice junctions and cuts
within 5 genomic nt of any known exon boundary of the gene (any isoform).
Primary event: intra-exon (principal), MAPQ>=20, microhomology<=2,
not annotated junction, cuts away from known boundaries.
Outputs filtered TSV + JSON with counts, unique-site counts, rates/million
mapped reads (denominator from detector summary)."""
import csv, json, os, argparse, bisect, collections
BASE = os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase2/hen")
ap = argparse.ArgumentParser()
ap.add_argument("--events", required=True)
ap.add_argument("--summary", required=True)
ap.add_argument("--out-prefix", required=True)
args = ap.parse_args()

junctions = set(tuple(j) for j in json.load(open(f"{BASE}/data/annotated_junctions.json")))
boundaries = {k: v for k, v in json.load(open(f"{BASE}/data/gene_boundaries.json")).items()}
principal = json.load(open(f"{BASE}/data/principal_exons_genomic.json"))

def tx_to_genomic(tx, pos):
    """genomic coordinate of transcript base at tx pos (0-based)."""
    info = principal[tx]
    for tx_s, tx_e, g_s, g_e in info["exons"]:
        if tx_s <= pos < tx_e:
            if info["strand"] == "+": return g_s + (pos - tx_s)
            else: return g_e - (pos - tx_s)
    return None

def boundary_dist(gene_id, chrom, gpos):
    lst = boundaries.get(f"{gene_id}|{chrom}", [])
    i = bisect.bisect_left(lst, gpos)
    cand = []
    if i < len(lst): cand.append(abs(lst[i] - gpos))
    if i > 0: cand.append(abs(lst[i-1] - gpos))
    return min(cand) if cand else 10**9

rows = list(csv.DictReader(open(args.events), delimiter="\t"))
summ = json.load(open(args.summary))
mapped = summ.get("mapped_primary_mapq20") or summ["mapped_primary"]
out_rows = []
for r in rows:
    tx, L, R = r["tx"], int(r["L"]), int(r["R"])
    info = principal.get(tx)
    if info is None:
        r["annotated_junction"] = ""; r["boundary_dist"] = ""; r["primary"] = 0
        out_rows.append(r); continue
    gL = tx_to_genomic(tx, L - 1)   # last retained base
    gR = tx_to_genomic(tx, R)       # first retained after deletion
    ann = int((info["gene_id"], info["chrom"], gL, gR) in junctions)
    bd = min(boundary_dist(info["gene_id"], info["chrom"], gL),
             boundary_dist(info["gene_id"], info["chrom"], gR))
    mh = int(r["ambig_classes"].split("|mh")[1])
    primary = int(r["intra_exon"] == "1" and int(r["mapq"]) >= 20 and mh <= 2
                  and not ann and bd > 5)
    r["annotated_junction"] = ann; r["boundary_dist"] = bd; r["primary"] = primary
    out_rows.append(r)

with open(f"{args.out_prefix}_filtered.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()) if out_rows else
                       ["read"], delimiter="\t")
    w.writeheader(); w.writerows(out_rows)

res = {"sample": summ["sample"], "mapped_primary": summ["mapped_primary"],
       "mapped_primary_mapq20": summ.get("mapped_primary_mapq20"),
       "reads_seen": summ["reads_seen"], "unmapped": summ.get("unmapped"),
       "candidate_reads": summ.get("candidate_reads"),
       "mitd1_primary_reads": summ.get("mitd1_primary_reads"),
       "mrpl30_primary_reads": summ.get("mrpl30_primary_reads"),
       "mitd1_primary_mapq20": summ.get("mitd1_primary_mapq20"),
       "mrpl30_primary_mapq20": summ.get("mrpl30_primary_mapq20")}
for cls in ["scar", "control", "other", "both"]:
    for minlen in [5, 20, 50]:
        ev = [r for r in out_rows if r["primary"] == 1 and r["class"] == cls
              and int(r["del_len"]) >= minlen]
        uniq = len(set((r["tx"], r["L"], r["R"]) for r in ev))
        res[f"primary_{cls}_del>={minlen}_events"] = len(ev)
        res[f"primary_{cls}_del>={minlen}_unique_sites"] = uniq
        res[f"primary_{cls}_del>={minlen}_per_million_mapped"] = round(len(ev) / mapped * 1e6, 2)
        res[f"primary_{cls}_del>={minlen}_unique_per_million_mapped"] = round(uniq / mapped * 1e6, 2)
    # unfiltered intra-exon for comparison
    res[f"intraexon_{cls}_events"] = sum(1 for r in out_rows if r["class"] == cls
                                         and r["intra_exon"] == "1" and int(r["mapq"]) >= 20)
    res[f"annotated_{cls}_events"] = sum(1 for r in out_rows if r["class"] == cls
                                         and r.get("annotated_junction") == 1)
json.dump(res, open(f"{args.out_prefix}_filtered_summary.json", "w"), indent=1)
print(json.dumps(res, indent=1))
