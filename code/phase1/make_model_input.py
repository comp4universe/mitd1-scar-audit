#!/usr/bin/env python3
"""Build blinded model input from blinded_summary.tsv.
- event_tsv in summary points to unfiltered events with a path relative to
  anthropic-conjectures-astra/; primary_model.py expects a primary-events-only
  table (gene/del_len/class) relative to the input file's directory.
- Writes results/{CODE}_primary_events.tsv (filtered.tsv rows primary==1)
  and results/model_input_blinded.tsv identical to blinded_summary except
  event_tsv -> {CODE}_primary_events.tsv. No counts changed; asserted.
"""
import csv, os
BASE = os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase1")
rows = list(csv.DictReader(open(f"{BASE}/results/blinded_summary.tsv"), delimiter="\t"))
for r in rows:
    code = r["code"]
    src = f"{BASE}/results/{code}_filtered.tsv"
    dst = f"{BASE}/results/{code}_primary_events.tsv"
    n = 0
    with open(src) as fh, open(dst, "w", newline="") as out:
        rd = csv.DictReader(fh, delimiter="\t")
        wr = csv.DictWriter(out, fieldnames=rd.fieldnames, delimiter="\t")
        wr.writeheader()
        for e in rd:
            if e["primary"] == "1":
                wr.writerow(e); n += 1
    expect = sum(int(r[f"{c}_events"]) for c in ("scar", "control", "both", "other"))
    assert n == expect, (code, n, expect)
    r["event_tsv"] = f"{code}_primary_events.tsv"
    print(code, "primary events", n, "== summary total", expect)
with open(f"{BASE}/results/model_input_blinded.tsv", "w", newline="") as out:
    wr = csv.DictWriter(out, fieldnames=list(rows[0].keys()), delimiter="\t")
    wr.writeheader(); wr.writerows(rows)
print("wrote results/model_input_blinded.tsv")
