#!/usr/bin/env python3
"""Power audit: Poisson rate-ratio detectable effects.
Scenarios for expected scar events in MITD1 perturbation (mu0 = events
expected at control rate in the MITD1 sample's panel reads).
Control pool assumed large (75k NT cells gwps) so control rate ~known;
also two-sample equal-size version for bulk replicates.
Power: exact Poisson test of observed count vs mu0 (two-sided alpha .05),
power at true mean mu0*RR. MDRR = largest RR with power>=0.80 (grid)."""
import json, os
from scipy.stats import poisson
BASE = os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase0")

def power_known_control(mu0, rr, alpha=0.05):
    # rejection region: count <= lo or >= hi, each tail <= alpha/2 under mu0
    lo = int(poisson.ppf(alpha/2, mu0))
    while lo >= 0 and poisson.cdf(lo, mu0) > alpha/2: lo -= 1
    hi = int(poisson.ppf(1 - alpha/2, mu0))
    while poisson.sf(hi - 1, mu0) > alpha/2: hi += 1
    mu = mu0 * rr
    return float(poisson.cdf(lo, mu) + poisson.sf(hi - 1, mu))

def mdrr(mu0):
    best = None
    rr = 0.05
    while rr <= 1.0:
        if power_known_control(mu0, rr) >= 0.80: best = rr
        rr += 0.01
    return best

rows = []
for mu0 in [3, 5, 8, 10, 15, 20, 30, 50, 80, 120, 200, 400]:
    rows.append({"mu0_expected_control_rate_events": mu0,
                 "mdrr_80pct_power": mdrr(mu0),
                 "power_rr0.1": round(power_known_control(mu0, 0.1), 3),
                 "power_rr0.3": round(power_known_control(mu0, 0.3), 3),
                 "power_rr0.5": round(power_known_control(mu0, 0.5), 3)})
    print(rows[-1])

# Perturb-seq scenario table
scen = []
for cells, umis, panel_frac, detect_frac, rate_per_m in [
    (171, 5000, 0.5, 0.1, 117), (171, 8000, 0.5, 0.2, 117),
    (171, 8000, 0.5, 0.5, 117), (171, 15000, 0.7, 0.5, 117),
    (171, 8000, 0.5, 0.2, 50), (124, 8000, 0.5, 0.2, 117)]:
    panel = cells * umis * panel_frac
    mu0 = panel * rate_per_m / 1e6 * detect_frac
    scen.append({"cells": cells, "umis_per_cell": umis, "panel_frac": panel_frac,
                 "detect_frac_vs_bulk": detect_frac, "bulk_rate_per_million": rate_per_m,
                 "panel_umis": int(panel), "mu0": round(mu0, 1),
                 "mdrr": mdrr(max(mu0, 0.5)) if mu0 >= 2 else None,
                 "power_rr0.1": round(power_known_control(mu0, 0.1), 3) if mu0 >= 1 else None})
    print(scen[-1])
json.dump({"poisson_table": rows, "perturbseq_scenarios": scen},
          open(f"{BASE}/results/power.json", "w"), indent=1)
