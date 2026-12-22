#!/usr/bin/env python3
"""Hen arm analysis: per-sample table, genotype posteriors, SNP discovery,
quasi-Poisson + NB models, permutation, cut-site model.
Run after counting complete for results/analysis_birds.tsv (25 birds).
Outputs results/per_sample.tsv, results/models.json, results/snp_sites.tsv,
results/model_tables.md
Primary: scar ~ posterior MITD1 dosage + offset(log mapped MAPQ>=20),
then + MRPL30 expression / top MRPL30 SNP dosage; control identically.
Genotype error model: alt-read prob 0.01 / 0.5 / 0.99 for dosage 0/1/2,
HWE prior, EM allele frequency; hard calls only at codon cov>=4
(noncarrier frac<=0.15, het 0.3-0.7, hom_alt >=0.85, else ambiguous)."""
import csv, json, math, os, collections
import numpy as np
from scipy import stats, optimize
BASE = os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase2/hen")
MIT_TX, MRP_TX, CODON_POS = "ENSGALT00010038087.1", "ENSGALT00010038074.1", 970
rng = np.random.default_rng(20261222)

birds = list(csv.DictReader(open(f"{BASE}/results/analysis_birds.tsv"), delimiter="\t"))
rows = []
gene_scar = collections.Counter(); gene_control = collections.Counter()
for b in birds:
    code = b["code"]
    fs = json.load(open(f"{BASE}/results/{code}_filtered_summary.json"))
    loc = json.load(open(f"{BASE}/results/{code}_locus.json"))
    pu = loc["pileup"]
    fetched = int(open(f"{BASE}/data/.{b['run_accession']}.pairs").read())
    def allele_counts(tx, pos, alt_base):
        d = pu.get(tx, {"cov": {}, "alt": {}})
        cov = d["cov"].get(str(pos), 0)
        alt = d["alt"].get(f"{pos}:{alt_base}", 0)
        other = sum(v for k, v in d["alt"].items()
                    if k.startswith(f"{pos}:") and not k.endswith(f":{alt_base}"))
        return cov - alt - other, alt, other
    ref_c, alt_c, other_c = allele_counts(MIT_TX, CODON_POS, "A")
    cuts = collections.Counter()
    scar_excl = collections.Counter(); control_excl = collections.Counter()
    for r in csv.DictReader(open(f"{BASE}/results/{code}_filtered.tsv"), delimiter="\t"):
        if r["primary"] != "1" or int(r["del_len"]) < 5:
            continue
        if r["class"] == "scar": gene_scar[r["gene"]] += 1
        if r["class"] == "control": gene_control[r["gene"]] += 1
        scar_excl[r["gene"]] += (r["class"] == "scar")
        control_excl[r["gene"]] += (r["class"] == "control")
        for key in ("cut1_prev", "cut2_prev"):
            cuts[(r["class"], r[key])] += 1
            cuts[("ALL", r[key])] += 1
    row = dict(
        code=code, run=b["run_accession"], alias=b["sample_alias"], pilot=b["pilot"],
        fetched_pairs=fetched, scar_pairs=fs["reads_seen"] // 2,
        mapped20=fs["mapped_primary_mapq20"], reads_seen=fs["reads_seen"],
        scar=fs["primary_scar_del>=5_events"], scar_uniq=fs["primary_scar_del>=5_unique_sites"],
        scar20=fs["primary_scar_del>=20_events"],
        control=fs["primary_control_del>=5_events"],
        control_uniq=fs["primary_control_del>=5_unique_sites"],
        both=fs["primary_both_del>=5_events"], other=fs["primary_other_del>=5_events"],
        mitd1_reads20_fullpass=fs.get("mitd1_primary_mapq20") or 0,
        mrpl30_reads20_fullpass=fs.get("mrpl30_primary_mapq20") or 0,
        locus_mitd1_reads20=loc["stats"].get(f"{MIT_TX}_mapq20", 0),
        locus_mrpl30_reads20=loc["stats"].get(f"{MRP_TX}_mapq20", 0),
        codon_ref=ref_c, codon_alt=alt_c, codon_other=other_c,
        _pileup=pu, _scar_by_gene=dict(scar_excl), _control_by_gene=dict(control_excl))
    for cls in ("scar", "control", "both", "other", "ALL"):
        row[f"cuts_after_A_{cls}"] = cuts[(cls, "A")]
        row[f"cuts_total_{cls}"] = sum(v for (c, _), v in cuts.items() if c == cls)
    row["cuts_after_A_otherboth"] = cuts[("other", "A")] + cuts[("both", "A")]
    row["cuts_total_otherboth"] = row["cuts_total_other"] + row["cuts_total_both"]
    rows.append(row)
print(f"birds {len(rows)} top scar genes {gene_scar.most_common(3)} "
      f"top control genes {gene_control.most_common(3)}")
top_scar_gene = gene_scar.most_common(1)[0][0]
top_control_gene = gene_control.most_common(1)[0][0]
for r in rows:
    r["scar_excl_top_gene"] = r["scar"] - r["_scar_by_gene"].get(top_scar_gene, 0)
    r["control_excl_top_gene"] = r["control"] - r["_control_by_gene"].get(top_control_gene, 0)

# --- genotype posterior (EM allele freq, error 1%) ---
def posterior(a, n, af, err=0.01):
    p_alt = np.array([err, 0.5, 1 - err])
    prior = np.array([(1 - af) ** 2, 2 * af * (1 - af), af ** 2])
    ll = np.array([stats.binom.logpmf(a, n, p) for p in p_alt]).T
    post = np.exp(ll + np.log(prior) - (ll + np.log(prior)).max(1, keepdims=True))
    return post / post.sum(1, keepdims=True)

def em_posterior(a, n):
    af = 0.5
    for _ in range(200):
        post = posterior(a, n, af)
        af_new = float((post @ np.array([0, 1, 2])).sum() / (2 * len(a)))
        if abs(af_new - af) < 1e-10:
            af = af_new; break
        af = af_new
    return af, posterior(a, n, af)

a = np.array([r["codon_alt"] for r in rows], float)
n = np.array([r["codon_alt"] + r["codon_ref"] for r in rows], float)
af, post = em_posterior(a, n)
print("EM alt allele freq", af, "mean codon cov", n.mean(), "cov>=4 frac", (n >= 4).mean())
for r, p in zip(rows, post):
    r["p_noncarrier"], r["p_het"], r["p_homalt"] = [round(float(x), 4) for x in p]
    r["dosage_post"] = round(float(p @ np.array([0, 1, 2])), 4)
    cov = r["codon_ref"] + r["codon_alt"]
    frac = r["codon_alt"] / cov if cov else None
    r["codon_cov"] = int(cov)
    r["codon_alt_frac"] = round(frac, 3) if frac is not None else ""
    if cov >= 4 and frac <= 0.15: r["hard_call"] = "noncarrier"
    elif cov >= 4 and frac >= 0.85: r["hard_call"] = "hom_alt"
    elif cov >= 4 and 0.3 <= frac <= 0.7: r["hard_call"] = "het"
    else: r["hard_call"] = "ambiguous"
    for cls in ("scar", "control", "both", "other"):
        r[f"{cls}_per_M"] = round(r[cls] / r["mapped20"] * 1e6, 2)
    r["scar_uniq_per_M"] = round(r["scar_uniq"] / r["mapped20"] * 1e6, 2)
    # expression: locus pass over fetched depth (2*fetched reads);
    # full pass over mapped20 in scar-counting depth
    r["mitd1_cpm_locus"] = round(r["locus_mitd1_reads20"] / (2 * r["fetched_pairs"]) * 1e6, 2)
    r["mrpl30_cpm_locus"] = round(r["locus_mrpl30_reads20"] / (2 * r["fetched_pairs"]) * 1e6, 2)
    r["mitd1_cpm_fullpass"] = round(r["mitd1_reads20_fullpass"] / r["mapped20"] * 1e6, 2)
    r["mrpl30_cpm_fullpass"] = round(r["mrpl30_reads20_fullpass"] / r["mapped20"] * 1e6, 2)
    r["log_mrpl30_cpm"] = round(math.log(r["mrpl30_cpm_locus"] + 1), 4)
    r["log_mitd1_cpm"] = round(math.log(r["mitd1_cpm_locus"] + 1), 4)
    r["hom_vs_non"] = 1.0 if r["hard_call"] == "hom_alt" else 0.0

# --- SNP discovery in locus pileups (pooled, artefact-guarded) ---
seqs, name = {}, None
for line in open(f"{BASE}/data/locus_tx.fa"):
    if line.startswith(">"): name = line[1:].strip(); seqs[name] = []
    else: seqs[name].append(line.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
principal = json.load(open(f"{BASE}/data/principal_exons_genomic.json"))
def tx_to_genomic(tx, pos):
    info = principal[tx]
    for tx_s, tx_e, g_s, g_e in info["exons"]:
        if tx_s <= pos < tx_e:
            return g_s + (pos - tx_s) if info["strand"] == "+" else g_e - (pos - tx_s)
    return None
site_cov, site_alt = collections.Counter(), collections.Counter()
for r in rows:
    for tx, d in r["_pileup"].items():
        for pos, c in d["cov"].items(): site_cov[(tx, int(pos))] += c
        for k, v in d["alt"].items():
            pos, base = k.split(":"); site_alt[(tx, int(pos), base)] += v
sites = []
for (tx, pos, base), alt in site_alt.items():
    cov = site_cov[(tx, pos)]
    if not (cov >= 60 and alt >= 12 and 0.08 <= alt / cov <= 0.92):
        continue
    per_cov, per_alt = [], []
    for r in rows:
        d = r["_pileup"].get(tx, {"cov": {}, "alt": {}})
        per_cov.append(d["cov"].get(str(pos), 0))
        per_alt.append(d["alt"].get(f"{pos}:{base}", 0))
    birds_alt = sum(1 for x in per_alt if x > 0)
    birds_ref = sum(1 for c, x in zip(per_cov, per_alt) if c - x > 0)
    if birds_alt < 3 or birds_ref < 3:
        continue
    sites.append(dict(tx=tx, gene="MITD1" if tx == MIT_TX else "MRPL30", pos=pos,
                      genomic_pos=tx_to_genomic(tx, pos), ref=seqs[tx][pos], alt=base,
                      pooled_cov=cov, pooled_alt=alt,
                      pooled_alt_frac=round(alt / cov, 3),
                      birds_with_alt=birds_alt, birds_with_ref=birds_ref,
                      _cov=per_cov, _alt=per_alt))
sites.sort(key=lambda s: (s["gene"], s["pos"]))
codon_frac = np.array([r["codon_alt"] / r["codon_cov"] if r["codon_cov"] else np.nan
                       for r in rows])
dosage = np.array([r["dosage_post"] for r in rows])
for s in sites:
    fr = np.array([x / c if c else np.nan for x, c in zip(s["_alt"], s["_cov"])])
    m = ~np.isnan(fr) & ~np.isnan(codon_frac)
    s["corr_codon_frac"] = round(float(np.corrcoef(fr[m], codon_frac[m])[0, 1]), 3) if m.sum() > 5 else ""
    s["mean_cov"] = round(float(np.mean(s["_cov"])), 2)
    saf, spost = em_posterior(np.array(s["_alt"], float), np.array(s["_cov"], float))
    s["em_af"] = round(saf, 3)
    s["_dosage"] = spost @ np.array([0, 1, 2])
    s["corr_mitd1_dosage"] = round(float(np.corrcoef(s["_dosage"], dosage)[0, 1]), 3)
with open(f"{BASE}/results/snp_sites.tsv", "w", newline="") as fh:
    fields = [k for k in sites[0] if not k.startswith("_")] if sites else ["tx"]
    w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t"); w.writeheader()
    for s in sites: w.writerow({k: v for k, v in s.items() if not k.startswith("_")})
print("SNP sites", [(s["gene"], s["pos"], s["ref"], s["alt"], s["pooled_alt_frac"],
                     s["corr_mitd1_dosage"]) for s in sites])

mrp_sites = [s for s in sites if s["gene"] == "MRPL30"]
top_mrp = max(mrp_sites, key=lambda s: s["pooled_alt"]) if mrp_sites else None
for i, r in enumerate(rows):
    if top_mrp:
        r["mrpl30_snp_cov"] = int(top_mrp["_cov"][i])
        r["mrpl30_snp_alt"] = int(top_mrp["_alt"][i])
        r["mrpl30_snp_dosage"] = round(float(top_mrp["_dosage"][i]), 4)
    else:
        r["mrpl30_snp_cov"] = r["mrpl30_snp_alt"] = r["mrpl30_snp_dosage"] = ""

# --- GLMs ---
def poisson_glm(y, X, offset):
    y = np.asarray(y, float); X = np.asarray(X, float); offset = np.asarray(offset, float)
    beta = np.zeros(X.shape[1]); beta[0] = math.log((y.sum() + 0.5) / np.exp(offset).sum())
    for _ in range(100):
        mu = np.exp(offset + X @ beta); W = mu
        z = (X @ beta) + (y - mu) / mu
        beta_new = np.linalg.solve(X.T @ (X * W[:, None]), X.T @ (W * z))
        if np.max(np.abs(beta_new - beta)) < 1e-10: beta = beta_new; break
        beta = beta_new
    mu = np.exp(offset + X @ beta)
    phi = float(((y - mu) ** 2 / mu).sum()) / (len(y) - X.shape[1])
    cov = np.linalg.inv(X.T @ (X * mu[:, None])) * max(phi, 1.0)
    return beta, np.sqrt(np.diag(cov)), phi

def nb_glm(y, X, offset):
    """NB2 via scipy: params beta + log alpha. Wald SE from numeric Hessian."""
    y = np.asarray(y, float); X = np.asarray(X, float); offset = np.asarray(offset, float)
    k = X.shape[1]
    def nll(theta):
        mu = np.exp(offset + X @ theta[:k]); alpha = np.exp(theta[k]); r = 1.0 / alpha
        return -np.sum(stats.nbinom.logpmf(y, r, r / (r + mu)))
    x0 = np.zeros(k + 1); x0[0] = math.log((y.sum() + 0.5) / np.exp(offset).sum())
    x0[k] = math.log(0.05)
    res = optimize.minimize(nll, x0, method="BFGS")
    th = res.x; H = np.zeros((k + 1, k + 1)); eps = 1e-5
    for i in range(k + 1):
        for j in range(k + 1):
            ei = np.zeros(k + 1); ej = np.zeros(k + 1); ei[i] = eps; ej[j] = eps
            H[i, j] = (nll(th + ei + ej) - nll(th + ei - ej)
                       - nll(th - ei + ej) + nll(th - ei - ej)) / (4 * eps * eps)
    se = np.sqrt(np.diag(np.linalg.inv(H)))[:k]
    return th[:k], se, float(np.exp(th[k]))

def model(name, ykey, cols, subset=None, perm_col=None, family="quasipoisson"):
    idx = [i for i, r in enumerate(rows) if subset is None or subset(r)]
    y = [rows[i][ykey] for i in idx]
    X = [[1.0] + [rows[i][c] for c in cols] for i in idx]
    off = [math.log(rows[i]["mapped20"]) for i in idx]
    labels = ["intercept"] + cols
    if family == "nb":
        beta, se, alpha = nb_glm(y, X, off); phi = alpha
    else:
        beta, se, phi = poisson_glm(y, X, off)
    out = dict(model=name, family=family, n=len(idx),
               dispersion=round(float(phi), 4), terms={})
    for lab, b, s in zip(labels, beta, se):
        out["terms"][lab] = dict(logRR=round(float(b), 4), se=round(float(s), 4),
                                 RR=round(float(math.exp(b)), 4),
                                 ci95=[round(float(math.exp(b - 1.96 * s)), 4),
                                       round(float(math.exp(b + 1.96 * s)), 4)],
                                 p=float(2 * stats.norm.sf(abs(b / s))))
    if perm_col is not None:
        j = labels.index(perm_col)
        obs = abs(beta[j] / se[j]); cnt = 0; P = 5000
        Xarr = np.array(X, float)
        for _ in range(P):
            Xp = Xarr.copy(); Xp[:, j] = rng.permutation(Xp[:, j])
            try:
                bp, sp, _ = poisson_glm(y, Xp, off)
                if abs(bp[j] / sp[j]) >= obs: cnt += 1
            except np.linalg.LinAlgError:
                pass
        out["perm_p_" + perm_col] = (cnt + 1) / (P + 1)
    print(name, json.dumps(out))
    return out

models = []
models.append(model("scar ~ dosage_post", "scar", ["dosage_post"], perm_col="dosage_post"))
models.append(model("scar ~ dosage_post (NB)", "scar", ["dosage_post"], family="nb"))
models.append(model("scar ~ p_het + p_homalt", "scar", ["p_het", "p_homalt"], perm_col="p_homalt"))
models.append(model("scar ~ p_het + p_homalt + log_mrpl30_cpm", "scar",
                    ["p_het", "p_homalt", "log_mrpl30_cpm"], perm_col="p_homalt"))
models.append(model("scar ~ dosage_post + log_mrpl30_cpm", "scar",
                    ["dosage_post", "log_mrpl30_cpm"], perm_col="dosage_post"))
if top_mrp:
    models.append(model("scar ~ p_het + p_homalt + mrpl30_snp_dosage", "scar",
                        ["p_het", "p_homalt", "mrpl30_snp_dosage"], perm_col="p_homalt"))
    models.append(model("scar ~ dosage_post + mrpl30_snp_dosage", "scar",
                        ["dosage_post", "mrpl30_snp_dosage"], perm_col="dosage_post"))
    models.append(model("scar ~ dosage_post + mrpl30_snp_dosage + log_mrpl30_cpm", "scar",
                        ["dosage_post", "mrpl30_snp_dosage", "log_mrpl30_cpm"],
                        perm_col="dosage_post"))
    models.append(model("scar ~ dosage_post + mrpl30_snp_dosage + log_mrpl30_cpm (NB)", "scar",
                        ["dosage_post", "mrpl30_snp_dosage", "log_mrpl30_cpm"], family="nb"))
    models.append(model("scar ~ mrpl30_snp_dosage", "scar", ["mrpl30_snp_dosage"],
                        perm_col="mrpl30_snp_dosage"))
models.append(model("scar ~ dosage_post + log_mrpl30_cpm + log_mitd1_cpm", "scar",
                    ["dosage_post", "log_mrpl30_cpm", "log_mitd1_cpm"]))
models.append(model("control ~ dosage_post", "control", ["dosage_post"], perm_col="dosage_post"))
models.append(model("control ~ p_het + p_homalt + log_mrpl30_cpm", "control",
                    ["p_het", "p_homalt", "log_mrpl30_cpm"]))
if top_mrp:
    models.append(model("control ~ dosage_post + mrpl30_snp_dosage + log_mrpl30_cpm", "control",
                        ["dosage_post", "mrpl30_snp_dosage", "log_mrpl30_cpm"]))
models.append(model("both ~ dosage_post", "both", ["dosage_post"]))
models.append(model("other ~ dosage_post", "other", ["dosage_post"]))
models.append(model("scar20 ~ dosage_post", "scar20", ["dosage_post"]))
models.append(model("scar_uniq ~ dosage_post", "scar_uniq", ["dosage_post"]))
models.append(model(f"scar_excl_{top_scar_gene} ~ dosage_post", "scar_excl_top_gene",
                    ["dosage_post"], perm_col="dosage_post"))
models.append(model(f"control_excl_{top_control_gene} ~ dosage_post",
                    "control_excl_top_gene", ["dosage_post"]))
hard = [r for r in rows if r["hard_call"] in ("hom_alt", "noncarrier")]
if len(hard) >= 4 and len(set(r["hard_call"] for r in hard)) == 2:
    models.append(model("scar hard-call hom_alt vs noncarrier", "scar", ["hom_vs_non"],
                        subset=lambda r: r["hard_call"] in ("hom_alt", "noncarrier"),
                        perm_col="hom_vs_non"))
    models.append(model("control hard-call hom_alt vs noncarrier", "control", ["hom_vs_non"],
                        subset=lambda r: r["hard_call"] in ("hom_alt", "noncarrier")))

# cut-site preference: binomial logit, cuts after A ~ dosage (quasi-binomial)
def binomial_glm(k, nn, X):
    k = np.asarray(k, float); nn = np.asarray(nn, float); X = np.asarray(X, float)
    beta = np.zeros(X.shape[1])
    for _ in range(100):
        eta = X @ beta; p = 1 / (1 + np.exp(-eta)); mu = nn * p
        W = nn * p * (1 - p)
        z = eta + (k - mu) / np.maximum(W, 1e-9)
        beta_new = np.linalg.solve(X.T @ (X * W[:, None]), X.T @ (W * z))
        if np.max(np.abs(beta_new - beta)) < 1e-10: beta = beta_new; break
        beta = beta_new
    eta = X @ beta; p = 1 / (1 + np.exp(-eta)); W = nn * p * (1 - p)
    phi = float((((k - nn * p) ** 2) / np.maximum(nn * p * (1 - p), 1e-9)).sum()) \
        / (len(k) - X.shape[1])
    cov = np.linalg.inv(X.T @ (X * W[:, None])) * max(phi, 1.0)
    return beta, np.sqrt(np.diag(cov)), phi

for label, kk, nn_ in [("cuts_after_A_ALL", "cuts_after_A_ALL", "cuts_total_ALL"),
                       ("cuts_after_A_otherboth", "cuts_after_A_otherboth",
                        "cuts_total_otherboth"),
                       ("cuts_after_A_scar", "cuts_after_A_scar", "cuts_total_scar")]:
    X = [[1.0, r["dosage_post"]] for r in rows]
    beta, se, phi = binomial_glm([r[kk] for r in rows], [r[nn_] for r in rows], X)
    models.append(dict(model=f"{label} ~ dosage_post (binomial logit)",
                       family="quasibinomial", n=len(rows), dispersion=round(phi, 4),
                       terms={"dosage_post": dict(
                           logOR=round(float(beta[1]), 4), se=round(float(se[1]), 4),
                           OR=round(float(math.exp(beta[1])), 4),
                           ci95=[round(float(math.exp(beta[1] - 1.96 * se[1])), 4),
                                 round(float(math.exp(beta[1] + 1.96 * se[1])), 4)],
                           p=float(2 * stats.norm.sf(abs(beta[1] / se[1]))))},
                       frac_after_A_overall=round(
                           sum(r[kk] for r in rows) / sum(r[nn_] for r in rows), 4)))
    print(models[-1])

# exploratory: scar/control vs each discovered SNP-site posterior dosage
# (better per-bird coverage than codon; post-hoc, multiple-testing caveat)
for s in sites:
    key = f"snp_{s['gene']}_{s['pos']}_dosage"
    for i, r in enumerate(rows):
        r[key] = round(float(s["_dosage"][i]), 4)
    models.append(model(f"scar ~ {key} (exploratory)", "scar", [key]))
    models.append(model(f"control ~ {key} (exploratory)", "control", [key]))

expr = {}
for key in ("mitd1_cpm_locus", "mrpl30_cpm_locus"):
    x = np.array([r["dosage_post"] for r in rows]); yv = np.array([r[key] for r in rows], float)
    expr[key] = dict(mean=round(float(yv.mean()), 2),
                     corr_dosage=round(float(np.corrcoef(x, yv)[0, 1]), 3))
    print(key, expr[key])

summary = dict(
    n_birds=len(rows), em_af=round(float(af), 4),
    mean_codon_cov=round(float(n.mean()), 3),
    codon_cov_dist={str(int(k)): int(v) for k, v in zip(*np.unique(n, return_counts=True))},
    birds_codon_cov_ge1=int((n >= 1).sum()), birds_codon_cov_ge4=int((n >= 4).sum()),
    hard_calls=dict(collections.Counter(r["hard_call"] for r in rows)),
    top_scar_gene=top_scar_gene, top_scar_gene_events=int(gene_scar[top_scar_gene]),
    top_control_gene=top_control_gene,
    top_control_gene_events=int(gene_control[top_control_gene]),
    total_scar_events=int(sum(r["scar"] for r in rows)),
    total_control_events=int(sum(r["control"] for r in rows)),
    mean_scar_per_M=round(float(np.mean([r["scar_per_M"] for r in rows])), 2),
    mean_control_per_M=round(float(np.mean([r["control_per_M"] for r in rows])), 2),
    expression=expr,
    top_mrpl30_snp={k: v for k, v in top_mrp.items() if not k.startswith("_")}
    if top_mrp else None,
    models=models)
json.dump(summary, open(f"{BASE}/results/models.json", "w"), indent=1)

cols = [c for c in rows[0] if not c.startswith("_")]
with open(f"{BASE}/results/per_sample.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t"); w.writeheader()
    for r in rows: w.writerow({c: r[c] for c in cols})
with open(f"{BASE}/results/model_tables.md", "w") as fh:
    fh.write("# Hen arm model tables\n\n")
    fh.write(f"Birds {len(rows)}, EM alt AF {af:.3f}, mean codon cov {n.mean():.2f}, "
             f"hard calls {summary['hard_calls']}\n\n")
    for m in models:
        fh.write(f"## {m['model']} ({m['family']}, n={m['n']}, "
                 f"dispersion={m['dispersion']})\n\n")
        fh.write("| term | RR/OR | 95% CI | p |\n|---|---|---|---|\n")
        for lab, t in m["terms"].items():
            if lab == "intercept": continue
            rr = t.get("RR", t.get("OR"))
            fh.write(f"| {lab} | {rr} | [{t['ci95'][0]}, {t['ci95'][1]}] | {t['p']:.4g} |\n")
        for k, v in m.items():
            if k.startswith("perm_p"): fh.write(f"\nPermutation p ({k}): {v}\n")
            if k == "frac_after_A_overall": fh.write(f"\nFraction cuts after A overall: {v}\n")
        fh.write("\n")
print("wrote per_sample.tsv, models.json, model_tables.md, snp_sites.tsv")
