#!/usr/bin/env python3
"""Aggregate blinded counting + RNA genotype calling + models.
MITD1 variant: bovine Lys246Gln = human Lys247Gln equivalent,
rs208291276, ARS-UCD2.0 chr11:4320929 T>G (genomic), transcript
ENSBTAT00000005179.5 position 739 (0-based) A(ref,Lys AAA) > C(Gln CAA).
Genotype likelihoods from fragment-level pileup (mates deduplicated),
error e=0.01, allele freq by EM, posterior expected dosage primary;
hard calls (depth>=6, posterior>=0.90) sensitivity.
MRPL30: expression (reads/million mapped) primary conditioning;
coding-variant discovery from pileup over CDS tx 576..1061, variants
with alt>=2 fragments and alt frac>=0.2 in >=3 samples reported and
the most frequent used in a sensitivity model if callable.
Models: Poisson + NB2 (scipy MLE), offset log(mapped MAPQ>=20),
study fixed effects; profile-likelihood CI for dosage coefficient
(NB2 with dispersion re-profiled; Poisson if NB dispersion -> 0)."""
import json, os, itertools
import numpy as np, pandas as pd
from scipy import optimize, stats
BASE = os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase2/cattle")
man = pd.read_csv(f"{BASE}/results/final_manifest.tsv", sep="\t", dtype=str)
man["depth_pairs"] = man.depth_pairs.astype(int)
rows, pileups = [], {}
for _, r in man.iterrows():
    code = r.code
    fs = json.load(open(f"{BASE}/data/final300k/{code}_filtered_summary.json"))
    s = json.load(open(f"{BASE}/data/final/{code}_locus.json"))  # full-depth genotype pileup
    pileups[code] = s
    frag = s["frag_pileup"].get("MITD1:739", {})
    frag247 = s["frag_pileup"].get("MITD1:742", {})
    mapped = fs["mapped_primary_mapq20"]
    row = dict(study=r.study, sample=r.sample, run=r.run, code=code,
               depth_pairs=r.depth_pairs, scar_depth_pairs=300000, run_pairs=int(r.run_pairs),
               depth_fraction=round(r.depth_pairs / int(r.run_pairs), 4),
               mapped_mapq20=mapped, reads_seen=fs["reads_seen"],
               mitd1_reads=fs["mitd1_primary_reads"] or 0, mrpl30_reads=fs["mrpl30_primary_reads"] or 0,
               mitd1_rpm=round((fs["mitd1_primary_reads"] or 0) / mapped * 1e6, 2),
               mrpl30_rpm=round((fs["mrpl30_primary_reads"] or 0) / mapped * 1e6, 2),
               codon_ref_frag=frag.get("A", 0), codon_alt_frag=frag.get("C", 0),
               codon_other_frag=frag.get("G", 0) + frag.get("T", 0),
               codon_ambig_frag=frag.get("ambiguous", 0),
               codon247_ref_frag=frag247.get("A", 0), codon247_alt_frag=frag247.get("C", 0))
    for cls in ["scar", "control", "both", "other"]:
        row[f"{cls}_events"] = fs[f"primary_{cls}_del>=5_events"]
        row[f"{cls}_per_million"] = fs[f"primary_{cls}_del>=5_per_million_mapped"]
        row[f"{cls}_unique"] = fs[f"primary_{cls}_del>=5_unique_sites"]
    rows.append(row)
df = pd.DataFrame(rows)
df["codon_depth"] = df.codon_ref_frag + df.codon_alt_frag
df["codon_alt_frac"] = np.where(df.codon_depth > 0, df.codon_alt_frag / df.codon_depth, np.nan)

# --- genotype posterior (EM allele freq) ---
e = 0.01
def lik(ref, alt, p):
    out = []
    for d in range(3):
        pa = d / 2 * (1 - e) + (1 - d / 2) * e
        out.append(stats.binom.pmf(alt, ref + alt, pa))
    prior = np.array([(1 - p) ** 2, 2 * p * (1 - p), p ** 2])
    post = np.array(out) * prior
    return post / post.sum() if post.sum() > 0 else prior
p = 0.3
for _ in range(100):
    posts = np.array([lik(r.codon_ref_frag, r.codon_alt_frag, p) for r in df.itertuples()])
    p_new = float((posts[:, 1] + 2 * posts[:, 2]).sum() / (2 * len(df)))
    if abs(p_new - p) < 1e-8: p = p_new; break
    p = p_new
df["post_dosage"] = posts[:, 1] + 2 * posts[:, 2]
df["post_max"] = posts.max(axis=1)
df["hard_genotype"] = np.where((df.codon_depth >= 6) & (df.post_max >= 0.90),
                               posts.argmax(axis=1), np.nan)
print(f"EM alt allele freq {p:.3f}; codon depth median {df.codon_depth.median()}, "
      f"range {df.codon_depth.min()}-{df.codon_depth.max()}; "
      f"hard calls {df.hard_genotype.notna().sum()}/{len(df)}")
print(df.groupby("study").agg(n=("code", "count"), codon_depth_med=("codon_depth", "median"),
      scar_pm=("scar_per_million", "median"), ctrl_pm=("control_per_million", "median"),
      mitd1_rpm=("mitd1_rpm", "median"), mrpl30_rpm=("mrpl30_rpm", "median"),
      alt_frac_mean=("codon_alt_frac", "mean")))

# --- MRPL30 / MITD1 variant discovery from fragment pileup ---
def discover(gene, lo, hi):
    cand = {}
    for code, s in pileups.items():
        for key, frag in s["frag_pileup"].items():
            g, pos = key.split(":"); pos = int(pos)
            if g != gene or not (lo <= pos <= hi): continue
            counts = {b: frag.get(b, 0) for b in "ACGT"}
            depth = sum(counts.values())
            if depth < 4: continue
            ref = max(counts, key=counts.get)
            for b, c in counts.items():
                if b != ref and c >= 2 and c / depth >= 0.2:
                    cand.setdefault((pos, ref, b), []).append((code, c, depth))
    out = []
    for (pos, ref, alt), lst in sorted(cand.items()):
        if len(lst) >= 3:
            out.append(dict(gene=gene, tx_pos=pos, ref=ref, alt=alt,
                            n_samples=len(lst),
                            mean_alt_frac=round(float(np.mean([c / d for _, c, d in lst])), 3)))
    return out
# MITD1 CDS tx 4..750; MRPL30 CDS tx 576..1061 (0-based, excl stop approx)
variants = discover("MITD1", 4, 750) + discover("MRPL30", 576, 1061)
vdf = pd.DataFrame(variants, columns=["gene","tx_pos","ref","alt","n_samples","mean_alt_frac"])
vdf.to_csv(f"{BASE}/results/discovered_variants.tsv", sep="\t", index=False)
print("discovered coding variants (>=3 samples):\n", vdf.to_string() if len(vdf) else "none")

# MRPL30 top variant dosage (posterior, same method) if any
mrpl30_var = None
if len(vdf[vdf.gene == "MRPL30"]):
    top = vdf[vdf.gene == "MRPL30"].sort_values("n_samples", ascending=False).iloc[0]
    mrpl30_var = top.to_dict()
    refs, alts = [], []
    for code in df.code:
        frag = pileups[code]["frag_pileup"].get(f"MRPL30:{int(top.tx_pos)}", {})
        refs.append(frag.get(top.ref, 0)); alts.append(frag.get(top.alt, 0))
    df["mrpl30_var_ref"], df["mrpl30_var_alt"] = refs, alts
    df["mrpl30_var_depth"] = df.mrpl30_var_ref + df.mrpl30_var_alt
    pv = 0.3
    for _ in range(100):
        pv_posts = np.array([lik(a, b, pv) for a, b in zip(refs, alts)])
        pv_new = float((pv_posts[:, 1] + 2 * pv_posts[:, 2]).sum() / (2 * len(df)))
        if abs(pv_new - pv) < 1e-8: pv = pv_new; break
        pv = pv_new
    df["mrpl30_var_dosage"] = pv_posts[:, 1] + 2 * pv_posts[:, 2]
    print("MRPL30 top variant", mrpl30_var, "EM freq", round(pv, 3),
          "depth median", df.mrpl30_var_depth.median(),
          "corr with MITD1 dosage", round(df[["post_dosage", "mrpl30_var_dosage"]].corr().iloc[0, 1], 3))

df.to_csv(f"{BASE}/results/per_sample.tsv", sep="\t", index=False)

# --- GLMs ---
def design(data, extra_cols):
    studies = sorted(data.study.unique())
    X = [np.ones(len(data)), data.post_dosage.values.astype(float)]
    names = ["intercept", "mitd1_dosage"]
    for st in studies[1:]:
        X.append((data.study == st).values.astype(float)); names.append(f"study_{st}")
    for c in extra_cols:
        X.append(data[c].values.astype(float)); names.append(c)
    return np.column_stack(X), names

def fit_nb(y, X, offset, fixed_beta1=None):
    """NB2 MLE; if fixed_beta1, profile over rest (beta1 = X col 1)."""
    k = X.shape[1]
    def nll(theta):
        if fixed_beta1 is None:
            beta, log_alpha = theta[:k], theta[k]
        else:
            beta = np.insert(theta[:k - 1], 1, fixed_beta1); log_alpha = theta[k - 1]
        alpha = np.exp(log_alpha)
        eta = offset + X @ beta
        if np.max(np.abs(eta)) > 50: return 1e12
        mu = np.exp(eta)
        if alpha > 1e-8:
            r = 1.0 / alpha
            from scipy.special import gammaln
            ll = np.sum(gammaln(y + r) - gammaln(r) - gammaln(y + 1)
                        + r * np.log(r / (r + mu)) + y * np.log(mu / (r + mu)))
        else:
            ll = np.sum(stats.poisson.logpmf(y, mu))
        return -ll if np.isfinite(ll) else 1e12
    x0 = np.zeros(k + 1); x0[0] = np.log(y.sum() / np.exp(offset).sum()); x0[k] = np.log(0.05)
    if fixed_beta1 is not None: x0 = np.delete(x0, 1)
    bounds = [(-20, 20)] * len(x0); bounds[-1] = (np.log(1e-6), np.log(10))
    res = optimize.minimize(nll, x0, method="L-BFGS-B", bounds=bounds)
    return res

def model(data, outcome, extra_cols, label):
    y = data[outcome].values.astype(float)
    offset = np.log(data.mapped_mapq20.values.astype(float))
    X, names = design(data, extra_cols)
    res = fit_nb(y, X, offset)
    beta, alpha = res.x[:X.shape[1]], float(np.exp(res.x[X.shape[1]]))
    ll_max = -res.fun
    # profile CI for beta1
    def prof(b):
        return -fit_nb(y, X, offset, fixed_beta1=b).fun
    crit = ll_max - stats.chi2.ppf(0.95, 1) / 2
    lo = hi = np.nan
    for sign, attr in [(-1, "lo"), (1, "hi")]:
        a, bnd = beta[1], beta[1] + sign * 3
        if prof(bnd) > crit: continue
        root = optimize.brentq(lambda b: prof(b) - crit, min(a, bnd), max(a, bnd), xtol=1e-4)
        if attr == "lo": lo = root
        else: hi = root
    # LRT p for beta1=0
    ll0 = prof(0.0)
    p_lrt = float(stats.chi2.sf(2 * (ll_max - ll0), 1))
    out = dict(model=label, outcome=outcome, n=len(data), events=int(y.sum()),
               beta_dosage=float(beta[1]), RR=float(np.exp(beta[1])),
               CI_lo=float(np.exp(lo)) if lo == lo else None,
               CI_hi=float(np.exp(hi)) if hi == hi else None,
               p_LRT=p_lrt, nb_alpha=alpha,
               coefs={n: float(v) for n, v in zip(names, beta)})
    print(f"{label} {outcome}: RR={out['RR']:.3f} CI[{out['CI_lo']},{out['CI_hi']}] "
          f"p={p_lrt:.4g} alpha={alpha:.3f} n={len(data)} events={int(y.sum())}")
    return out

df["log_mrpl30_rpm"] = np.log1p(df.mrpl30_rpm)
df["log_mitd1_rpm"] = np.log1p(df.mitd1_rpm)
results = []
for outcome in ["scar_events", "control_events", "both_events", "other_events"]:
    results.append(model(df, outcome, [], "unconditioned"))
    results.append(model(df, outcome, ["log_mrpl30_rpm"], "+MRPL30_expr"))
    if mrpl30_var is not None:
        results.append(model(df, outcome, ["mrpl30_var_dosage"], "+MRPL30_var"))
        results.append(model(df, outcome, ["mrpl30_var_dosage", "log_mrpl30_rpm"], "+MRPL30_var+expr"))
# per-study scar (no study FE: subset)
for st, sub in df.groupby("study"):
    if len(sub) >= 6 and sub.post_dosage.std() > 0.05:
        # reuse design but single study -> no FE cols
        results.append(model(sub, "scar_events", [], f"per_study_{st}"))
        results.append(model(sub, "control_events", [], f"per_study_{st}"))
# hard-genotype sensitivity
hard = df.dropna(subset=["hard_genotype"]).copy()
if len(hard) >= 10:
    hard["post_dosage"] = hard.hard_genotype
    results.append(model(hard, "scar_events", [], "hard_genotype"))
    results.append(model(hard, "scar_events", ["log_mrpl30_rpm"], "hard_genotype+MRPL30_expr"))
json.dump({"em_alt_freq": p, "mrpl30_variant": mrpl30_var, "models": results},
          open(f"{BASE}/results/models.json", "w"), indent=1)
pd.DataFrame([{k: v for k, v in r.items() if k != "coefs"} for r in results]).to_csv(
    f"{BASE}/results/model_table.tsv", sep="\t", index=False)
print("wrote per_sample.tsv, model_table.tsv, models.json, discovered_variants.tsv")
