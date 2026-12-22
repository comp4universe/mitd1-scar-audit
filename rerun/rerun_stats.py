#!/usr/bin/env python3
"""Independent statistical rerun (Track B) for the MITD1 scar study.

Fresh implementation written for the reproducibility package.  It does NOT
import phase1/code/primary_model.py (or any phase0/phase1 code); the NB2 /
Poisson log-offset model, F-calibrated and chi-square profile-likelihood
intervals, counting intervals, exact-Poisson power, Clopper-Pearson bounds,
dilution/buried-component arithmetic and the MDRR root are all implemented
here from scipy primitives (statsmodels is used only as an optional
cross-check when importable).

Inputs are public-data aggregates / event tables already on disk:
  ../../phase0/results/{t24_aggregate,sim_validation,power}.json,
  ../../phase0/results/{sim_truth,sim_filtered}.tsv,
  ../../phase1/results/per_sample_unblinded.tsv,
  ../../phase1/results/P{1..6}_primary_events.tsv,
  ../../phase1/results/P{1..6}_mycoplasma.json
Reported values transcribed from phase reports / model_blinded/results.json /
preprint/final/main.tex + STATISTICAL_VERIFICATION.md +
MANUSCRIPT_NUMBER_CHECKS.md / preprint/math-formal/PROOF_VERIFICATION.md are
embedded in REPORTED rows below with their source named per row.

Outputs (next to this script):
  rerun_results.json        every recomputed quantity
  REPORTED_VS_RERUN.tsv     quantity, reported, rerun, abs diff,
                            match-within-rounding Y/N, source

Run:  python3 rerun_stats.py          (scipy + numpy only)
      ../../phase1/.venv_model/bin/python rerun_stats.py   (+statsmodels check)
"""
import csv
import json
import math
import os
import statistics
from collections import Counter, defaultdict

import numpy as np
from scipy import optimize, special, stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
P0 = os.path.join(ROOT, "phase0", "results")
P1 = os.path.join(ROOT, "phase1", "results")
Z975 = float(stats.norm.ppf(0.975))

ROWS = []          # reported-vs-rerun comparison rows
OUT = {}           # all recomputed quantities


def load_json(path):
    with open(path) as fh:
        return json.load(fh)


def add_row(quantity, reported, rerun, source):
    """reported: string exactly as printed (its decimals define rounding)."""
    rep = float(reported)
    dec = len(reported.split(".")[1]) if "." in reported else 0
    if "e" in reported or "E" in reported:
        dec = 6
    tol = 0.5 * 10 ** (-dec) + 1e-12
    diff = abs(rep - rerun)
    ROWS.append({
        "quantity": quantity, "reported": reported, "rerun": rerun,
        "abs_diff": diff, "match": "Y" if diff <= tol else "N",
        "source": source,
    })


# --------------------------------------------------------------------------
# Counting (Poisson) rate / rate-ratio primitives
# --------------------------------------------------------------------------
def rate_per_m(events, mapped):
    return events / mapped * 1e6


def counting_rr(e1, n1, e0, n0):
    """Pooled RR (group1 vs group0), log-method 95% CI, SE(log RR)."""
    rr = (e1 / n1) / (e0 / n0)
    se = math.sqrt(1.0 / e1 + 1.0 / e0)
    lo = math.exp(math.log(rr) - Z975 * se)
    hi = math.exp(math.log(rr) + Z975 * se)
    return rr, lo, hi, se


# --------------------------------------------------------------------------
# NB2 / Poisson log-offset regression, implemented from scratch
#   y_i ~ NB2(mu_i, alpha), Var = mu + alpha*mu^2,
#   log mu_i = log(mapped_i) + b0 + b1*x_i (+ b2*z_i)
# alpha -> 0 is the Poisson limit; log(alpha) is bounded below at -12
# (alpha = 6.14e-6) so the boundary is representable, matching the
# reported boundary value.
# --------------------------------------------------------------------------
LOG_ALPHA_MIN = -12.0


def _nb_loglik(y, mu, alpha):
    if alpha <= 1e-10:
        return float(np.sum(y * np.log(mu) - mu - special.gammaln(y + 1)))
    r = 1.0 / alpha
    return float(np.sum(
        special.gammaln(y + r) - special.gammaln(r) - special.gammaln(y + 1)
        + r * np.log(r / (r + mu)) + y * np.log(mu / (r + mu))))


def _design(x, z=None):
    cols = [np.ones_like(x, dtype=float), np.asarray(x, dtype=float)]
    if z is not None:
        cols.append(np.asarray(z, dtype=float))
    return np.column_stack(cols)


def _fit_beta_given_alpha(y, X, offset, alpha, beta_start):
    """Newton maximisation of NB2 loglik over beta at fixed alpha.

    Score  X' (y-mu)/(1+alpha*mu);  Hessian -X' diag(w) X with
    w = mu*(1+alpha*y)/(1+alpha*mu)^2  (alpha=0 gives Poisson IRLS).
    Step-halving guarantees monotone loglik increase.
    """
    beta = np.array(beta_start, dtype=float)
    mu = np.exp(offset + X @ beta)
    ll = _nb_loglik(y, mu, alpha)
    for _ in range(60):
        denom = 1.0 + alpha * mu
        grad = X.T @ ((y - mu) / denom)
        if np.max(np.abs(grad)) < 1e-9:
            break
        w = mu * (1.0 + alpha * y) / denom ** 2
        hess = -(X.T * w) @ X
        try:
            step = np.linalg.solve(hess, -grad)
        except np.linalg.LinAlgError:
            step = np.linalg.lstsq(hess, -grad, rcond=None)[0]
        scale = 1.0
        for _ in range(50):
            cand = beta + scale * step
            mu_c = np.exp(offset + X @ cand)
            ll_c = _nb_loglik(y, mu_c, alpha)
            if ll_c >= ll - 1e-12:
                break
            scale *= 0.5
        beta, mu = cand, mu_c
        if abs(ll_c - ll) < 1e-11 or np.max(np.abs(scale * step)) < 1e-11:
            ll = ll_c
            break
        ll = ll_c
    return beta, ll


def _fit_nb(y, X, offset, fixed_b1=None):
    """Maximise NB2 loglik over beta (b1 optionally fixed) and log alpha.

    Nested optimisation: Brent search over log(alpha) in [-12, 2] with the
    beta-profile computed by Newton at each alpha (warm-started).  The
    lower bound alpha=exp(-12)=6.14e-6 represents the Poisson boundary.
    """
    y = np.asarray(y, dtype=float)
    k = X.shape[1]
    if fixed_b1 is not None:
        free = [j for j in range(k) if j != 1]
        Xf = X[:, free]
        off = offset + fixed_b1 * X[:, 1]
    else:
        free = list(range(k))
        Xf, off = X, offset
    b0_start = math.log(max(y.sum(), 1) / np.exp(off).sum())
    warm = {"beta": np.array([b0_start if j == 0 else 0.0 for j in free])}

    def profile_nll(log_alpha):
        alpha = math.exp(log_alpha)
        beta, ll = _fit_beta_given_alpha(y, Xf, off, alpha, warm["beta"])
        warm["beta"] = beta
        return -ll

    # coarse grid first (loglik in log-alpha can be very flat at boundary),
    # then Brent refinement around the best grid point
    grid = np.linspace(LOG_ALPHA_MIN, 0.0, 13)
    vals = [profile_nll(g) for g in grid]
    i = int(np.argmin(vals))
    lo = grid[max(i - 1, 0)]
    hi = grid[min(i + 1, len(grid) - 1)]
    if lo < hi:
        res = optimize.minimize_scalar(profile_nll, bounds=(lo, hi),
                                       method="bounded",
                                       options={"xatol": 1e-9})
        log_alpha = float(res.x) if res.fun <= vals[i] else float(grid[i])
    else:
        log_alpha = float(grid[i])
    alpha = math.exp(log_alpha)
    beta_free, ll = _fit_beta_given_alpha(y, Xf, off, alpha, warm["beta"])
    beta = np.zeros(k)
    if fixed_b1 is not None:
        beta[1] = fixed_b1
    for idx, j in enumerate(free):
        beta[j] = beta_free[idx]
    return beta, alpha, ll


def _profile_ci(y, X, offset, b1_hat, ll_max, crit):
    """Profile-likelihood CI for b1 at LR critical value `crit`."""
    def lr_minus_crit(t):
        _, _, ll = _fit_nb(y, X, offset, fixed_b1=t)
        return 2.0 * (ll_max - ll) - crit

    roots = []
    for direction in (-1, 1):
        step, t_prev, f_prev = 0.05, b1_hat, -crit
        for _ in range(200):
            t = b1_hat + direction * step
            f = lr_minus_crit(t)
            if f >= 0:
                roots.append(optimize.brentq(lr_minus_crit, min(t_prev, t),
                                             max(t_prev, t), xtol=1e-8))
                break
            t_prev, f_prev = t, f
            step *= 1.6
        else:
            roots.append(float("nan"))
    return roots[0], roots[1]


def fit_model(label, counts, mapped, group, z=None):
    """group: 0 = reference (GA / si-control), 1 = contrast (GB / siMITD1)."""
    y = np.asarray(counts, dtype=float)
    x = np.asarray(group, dtype=float)
    offset = np.log(np.asarray(mapped, dtype=float))
    X = _design(x, z)
    n, k = len(y), X.shape[1]
    df = n - k
    beta, alpha, ll_max = _fit_nb(y, X, offset)
    b1 = float(beta[1])
    # null fit (b1 = 0) for the LRT
    _, alpha_null, ll_null = _fit_nb(y, X, offset, fixed_b1=0.0)
    lr = max(0.0, 2.0 * (ll_max - ll_null))
    crit_f = float(stats.f.ppf(0.95, 1, df))
    crit_chi2 = float(stats.chi2.ppf(0.95, 1))
    lo_f, hi_f = _profile_ci(y, X, offset, b1, ll_max, crit_f)
    lo_c, hi_c = _profile_ci(y, X, offset, b1, ll_max, crit_chi2)
    # Poisson fit (alpha = 0): closed-form group means when z is None;
    # otherwise optimise beta only.
    beta_p, ll_p = _fit_beta_given_alpha(y, X, offset, 0.0, beta)

    class _Res:  # minimal shim
        pass
    res = _Res()
    res.x, res.fun = beta_p, -ll_p
    mu_p = np.exp(offset + X @ res.x)
    pearson = float(np.sum((y - mu_p) ** 2 / mu_p))
    # NB-vs-Poisson boundary-mixture LRT (0.5*chi2_0 + 0.5*chi2_1)
    lr_nb = max(0.0, 2.0 * (ll_max - (-res.fun)))
    p_boundary = 1.0 if lr_nb <= 1e-12 else 0.5 * float(stats.chi2.sf(lr_nb, 1))
    out = {
        "label": label, "counts": [int(v) for v in counts],
        "df_resid": df, "beta": [float(v) for v in beta],
        "alpha_nb": alpha, "alpha_null": alpha_null, "loglik_nb": ll_max,
        "log_rr": b1, "rr": math.exp(b1),
        "ci95_F": [math.exp(lo_f), math.exp(hi_f)],
        "ci95_chi2": [math.exp(lo_c), math.exp(hi_c)],
        "log_ci95_F": [lo_f, hi_f], "log_ci95_chi2": [lo_c, hi_c],
        "crit_F": crit_f, "crit_chi2": crit_chi2,
        "lr_stat": lr,
        "p_lrt_chi2": float(stats.chi2.sf(lr, 1)),
        "p_lrt_F": float(stats.f.sf(lr, 1, df)),
        "poisson_rr": math.exp(float(res.x[1])),
        "poisson_loglik": float(-res.fun),
        "pearson_chi2": pearson, "dispersion_phi": pearson / df,
        "nb_vs_poisson_lr": lr_nb, "nb_vs_poisson_p_boundary": p_boundary,
        "total_ref": int(y[x == 0].sum()), "total_contrast": int(y[x == 1].sum()),
    }
    # optional statsmodels cross-check (primitives only, not the model code)
    try:
        import statsmodels.api as sm
        fam = sm.families.NegativeBinomial(alpha=max(alpha, 1e-8))
        glm = sm.GLM(y, X, family=fam, offset=offset).fit()
        out["statsmodels_glm_fixed_alpha_log_rr"] = float(glm.params[1])
    except Exception as exc:  # pragma: no cover
        out["statsmodels_glm_fixed_alpha_log_rr"] = None
        out["statsmodels_note"] = f"unavailable: {type(exc).__name__}"
    return out


def bh_qvalues(pvals):
    """Benjamini-Hochberg q-values (monotone step-up)."""
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    q = [0.0] * m
    running = 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        running = min(running, pvals[i] * m / rank)
        q[i] = min(running, 1.0)
    return q


# --------------------------------------------------------------------------
# 1. T24 (Phase 0)
# --------------------------------------------------------------------------
def t24():
    agg = load_json(os.path.join(P0, "t24_aggregate.json"))
    samples = agg["samples"]
    names = ["BLANK", "NC", "MITD1si1", "MITD1si2", "MITD1si3"]
    res = {"samples": {}}
    for s in names:
        d = samples[s]
        n = d["mapped_mapq20"]
        entry = {"mapped_mapq20": n}
        for cls in ("scar", "control", "both", "other"):
            for thr in (5, 20, 50):
                ev = d[f"{cls}{thr}_events"]
                entry[f"{cls}{thr}_events"] = ev
                entry[f"{cls}{thr}_per_million"] = rate_per_m(ev, n)
                entry[f"{cls}{thr}_unique"] = d[f"{cls}{thr}_unique"]
        entry["mitd1_reads"] = d["mitd1_reads"]
        entry["mitd1_per_million"] = rate_per_m(d["mitd1_reads"], n)
        entry["scar_minus_control_per_million"] = (
            entry["scar5_per_million"] - entry["control5_per_million"])
        res["samples"][s] = entry
        # reported: aggregate json's own rounded rates (2 dp)
        add_row(f"T24 {s} scar rate/M", f"{d['scar5_per_million']:.2f}",
                entry["scar5_per_million"], "phase0 t24_aggregate.json")
        add_row(f"T24 {s} control rate/M", f"{d['control5_per_million']:.2f}",
                entry["control5_per_million"], "phase0 t24_aggregate.json")
        add_row(f"T24 {s} scar-control excess/M",
                f"{d['scar_minus_control_per_million']:.2f}",
                entry["scar_minus_control_per_million"],
                "phase0 t24_aggregate.json")

    nc = samples["NC"]
    kd_names = ["MITD1si1", "MITD1si2", "MITD1si3"]
    kd_mapped = sum(samples[s]["mapped_mapq20"] for s in kd_names)
    res["kd_mapped"] = kd_mapped

    def pooled(key_events):
        e1 = sum(samples[s][key_events] for s in kd_names)
        return e1, counting_rr(e1, kd_mapped, nc[key_events],
                               nc["mapped_mapq20"])

    res["rr_vs_nc"] = {}
    for s in names:
        if s == "NC":
            continue
        for cls, key in (("scar", "scar5_events"), ("control", "control5_events"),
                         ("other", "other5_events"), ("MITD1expr", "mitd1_reads")):
            rr, lo, hi, se = counting_rr(samples[s][key],
                                         samples[s]["mapped_mapq20"],
                                         nc[key], nc["mapped_mapq20"])
            res["rr_vs_nc"][f"{s}_{cls}"] = {"rr": rr, "ci95": [lo, hi], "se": se}
            rep = agg["ratios_vs_NC"][f"{s}_{cls}"]
            add_row(f"T24 {s} {cls} RR vs NC", f"{rep['rr']:.3f}", rr,
                    "phase0 t24_aggregate.json ratios_vs_NC")
            add_row(f"T24 {s} {cls} RR vs NC CI lo", f"{rep['ci95'][0]:.3f}", lo,
                    "phase0 t24_aggregate.json ratios_vs_NC")
            add_row(f"T24 {s} {cls} RR vs NC CI hi", f"{rep['ci95'][1]:.3f}", hi,
                    "phase0 t24_aggregate.json ratios_vs_NC")
    for cls, key in (("scar", "scar5_events"), ("control", "control5_events"),
                     ("other", "other5_events"), ("both", "both5_events"),
                     ("MITD1expr", "mitd1_reads")):
        e1, (rr, lo, hi, se) = pooled(key)
        res["rr_vs_nc"][f"POOLED_KD_{cls}"] = {
            "events_kd": e1, "events_nc": nc[key], "rr": rr,
            "ci95": [lo, hi], "se_log_rr": se,
            "kd_rate_per_million": rate_per_m(e1, kd_mapped),
            "nc_rate_per_million": rate_per_m(nc[key], nc["mapped_mapq20"])}
        rep = agg["ratios_vs_NC"][f"POOLED_KD_{cls}"]
        add_row(f"T24 pooled KD {cls} RR vs NC", f"{rep['rr']:.3f}", rr,
                "phase0 t24_aggregate.json / PHASE0_REPORT")
        add_row(f"T24 pooled KD {cls} RR CI lo", f"{rep['ci95'][0]:.3f}", lo,
                "phase0 t24_aggregate.json")
        add_row(f"T24 pooled KD {cls} RR CI hi", f"{rep['ci95'][1]:.3f}", hi,
                "phase0 t24_aggregate.json")
    # NC vs BLANK, KD vs BLANK scar
    blk = samples["BLANK"]
    for s in ["NC"] + kd_names:
        rr, lo, hi, _ = counting_rr(samples[s]["scar5_events"],
                                    samples[s]["mapped_mapq20"],
                                    blk["scar5_events"], blk["mapped_mapq20"])
        res["rr_vs_nc"][f"{s}_scar_vs_BLANK"] = {"rr": rr, "ci95": [lo, hi]}
        rep = agg["ratios_vs_BLANK"][f"{s}_scar"]
        add_row(f"T24 {s} scar RR vs BLANK", f"{rep['rr']:.3f}", rr,
                "phase0 t24_aggregate.json ratios_vs_BLANK")
    # length-threshold + unique-site pooled sensitivities (counting)
    res["sensitivities"] = {}
    for thr in (20, 50):
        e1, (rr, lo, hi, se) = pooled(f"scar{thr}_events")
        res["sensitivities"][f"scar_del>={thr}"] = {
            "events_kd": e1, "events_nc": nc[f"scar{thr}_events"],
            "rr": rr, "ci95": [lo, hi]}
    e1 = sum(samples[s]["scar5_unique"] for s in kd_names)
    rr, lo, hi, se = counting_rr(e1, kd_mapped, nc["scar5_unique"],
                                 nc["mapped_mapq20"])
    res["sensitivities"]["scar_unique_sites_summed"] = {
        "unique_kd_summed": e1, "unique_nc": nc["scar5_unique"],
        "rr": rr, "ci95": [lo, hi],
        "note": "unique sites summed over the 3 KD samples (not deduplicated "
                "across samples); counting CI illustrative only"}
    # excess / difference-in-differences
    kd_scar_rate = res["rr_vs_nc"]["POOLED_KD_scar"]["kd_rate_per_million"]
    kd_ctrl_rate = res["rr_vs_nc"]["POOLED_KD_control"]["kd_rate_per_million"]
    nc_excess = res["samples"]["NC"]["scar_minus_control_per_million"]
    kd_excess = kd_scar_rate - kd_ctrl_rate
    res["excess"] = {"NC": nc_excess, "pooled_KD": kd_excess,
                     "did_KD_minus_NC": kd_excess - nc_excess}
    add_row("T24 pooled KD scar rate/M", "19.17", kd_scar_rate,
            "preprint/final MANUSCRIPT_NUMBER_CHECKS")
    add_row("T24 pooled KD control rate/M", "35.83", kd_ctrl_rate,
            "preprint/final MANUSCRIPT_NUMBER_CHECKS")
    add_row("T24 pooled KD excess/M", "-16.66", kd_excess,
            "preprint/final MANUSCRIPT_NUMBER_CHECKS")
    add_row("T24 DiD excess/M", "-27.36", kd_excess - nc_excess,
            "preprint/final MANUSCRIPT_NUMBER_CHECKS")
    # illustrative dispersion widening of pooled scar CI (4*alpha/3)
    base = res["rr_vs_nc"]["POOLED_KD_scar"]
    res["widening"] = {}
    for alpha, rep_lo, rep_hi, src in (
            (0.02, "0.261", "0.538", "preprint/final main.tex"),
            (0.05, "0.220", "0.639", "preprint/final main.tex")):
        se = math.sqrt(1 / 291 + 1 / 258 + 4 * alpha / 3)
        lo = math.exp(math.log(base["rr"]) - Z975 * se)
        hi = math.exp(math.log(base["rr"]) + Z975 * se)
        res["widening"][str(alpha)] = {"se": se, "ci95": [lo, hi]}
        add_row(f"T24 widened scar CI lo alpha={alpha}", rep_lo, lo, src)
        add_row(f"T24 widened scar CI hi alpha={alpha}", rep_hi, hi, src)
    # STATISTICAL_VERIFICATION.md prints 0.640 for alpha=0.05 hi
    add_row("T24 widened scar CI hi alpha=0.05 (STAT_VERIF printing)", "0.640",
            res["widening"]["0.05"]["ci95"][1],
            "preprint/final STATISTICAL_VERIFICATION.md sec.6")
    add_row("T24 pooled scar counting SE", "0.086",
            base["se_log_rr"], "preprint/final MANUSCRIPT_NUMBER_CHECKS")
    add_row("T24 pooled scar counting SE (4dp)", "0.0855",
            base["se_log_rr"], "preprint/final STATISTICAL_VERIFICATION.md sec.8")
    # mycoplasma: only reported integers exist on disk (PHASE0_REPORT)
    myco_t24 = {"BLANK": 247, "NC": 412, "MITD1si1": 258,
                "MITD1si2": 354, "MITD1si3": 512}
    res["mycoplasma_per_million_reported_only"] = myco_t24
    res["mycoplasma_mean"] = statistics.mean(myco_t24.values())
    add_row("T24 mycoplasma mean/M (from reported integers)", "356.6",
            res["mycoplasma_mean"], "phase0 PHASE0_REPORT / STAT_VERIF sec.1")
    OUT["t24"] = res
    return res


# --------------------------------------------------------------------------
# 2. 786-O (Phase 1)
# --------------------------------------------------------------------------
def phase1():
    with open(os.path.join(P1, "per_sample_unblinded.tsv")) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    # order P1..P6 as in model_blinded/results.json
    rows.sort(key=lambda r: r["code"])
    codes = [r["code"] for r in rows]
    group = [1 if r["group"] == "GB" else 0 for r in rows]  # GB = siMITD1
    mapped = [int(r["mapped_primary_mapq20"]) for r in rows]
    res = {"codes": codes, "group_GB_siMITD1": group, "mapped": mapped,
           "per_sample": {}}
    for r in rows:
        n = int(r["mapped_primary_mapq20"])
        e = {"group": r["group"], "condition": r["condition"], "mapped": n}
        for cls in ("scar", "control", "both", "other"):
            ev = int(r[f"{cls}_events"])
            e[f"{cls}_events"] = ev
            e[f"{cls}_per_million"] = rate_per_m(ev, n)
        e["scar_unique_sites"] = int(r["scar_unique_sites"])
        e["mitd1_reads"] = int(r["mitd1_reads"])
        e["mitd1_per_million"] = rate_per_m(e["mitd1_reads"], n)
        e["scar_minus_control_per_million"] = (
            e["scar_per_million"] - e["control_per_million"])
        e["mycoplasma_per_million_mate1"] = float(r["mycoplasma_per_million_mate1"])
        res["per_sample"][r["code"]] = e
        add_row(f"786-O {r['code']} scar rate/M", r["scar_per_million"],
                e["scar_per_million"], "phase1 per_sample_unblinded.tsv")
        add_row(f"786-O {r['code']} control rate/M", r["control_per_million"],
                e["control_per_million"], "phase1 per_sample_unblinded.tsv")

    # recount from primary event tables: class counts, del thresholds,
    # unique sites (tx,L,R), top scar gene / RCN1 exclusion, medians
    recount = {}
    scar_gene_total = Counter()
    del_lens = defaultdict(list)   # (dataset class) -> lengths, 786-O
    for code in codes:
        path = os.path.join(P1, f"{code}_primary_events.tsv")
        with open(path) as fh:
            ev_rows = list(csv.DictReader(fh, delimiter="\t"))
        scar = [r for r in ev_rows if r["class"] == "scar"]
        ctrl = [r for r in ev_rows if r["class"] == "control"]
        for r in scar:
            scar_gene_total[r["gene"]] += 1
            del_lens["scar"].append(int(r["del_len"]))
        for r in ctrl:
            del_lens["control"].append(int(r["del_len"]))
        recount[code] = {
            "n_primary": len(ev_rows),
            "class_counts": dict(Counter(r["class"] for r in ev_rows)),
            "scar_del>=20": sum(int(r["del_len"]) >= 20 for r in scar),
            "scar_del>=50": sum(int(r["del_len"]) >= 50 for r in scar),
            "scar_unique_tx_L_R": len({(r["tx"], r["L"], r["R"]) for r in scar}),
            "control_unique_tx_L_R": len({(r["tx"], r["L"], r["R"]) for r in ctrl}),
            "scar_RCN1": sum(r["gene"] == "RCN1" for r in scar),
            "scar_excl_RCN1": sum(r["gene"] != "RCN1" for r in scar),
        }
    res["event_recount"] = recount
    res["top_scar_gene"] = scar_gene_total.most_common(5)
    res["del_len_median"] = {k: statistics.median(v) for k, v in del_lens.items()}
    res["del_len_n"] = {k: len(v) for k, v in del_lens.items()}
    add_row("786-O pooled scar events (recount)", "419",
            sum(recount[c]["class_counts"]["scar"] for c in codes),
            "phase1 P*_primary_events.tsv recount / STAT_VERIF sec.8")
    add_row("786-O pooled control events (recount)", "1692",
            sum(recount[c]["class_counts"]["control"] for c in codes),
            "phase1 P*_primary_events.tsv recount / STAT_VERIF sec.8")
    add_row("786-O RCN1 pooled scar events", "57", scar_gene_total["RCN1"],
            "phase1 model_blinded/report.md")
    add_row("786-O scar del_len median nt", "16", res["del_len_median"]["scar"],
            "preprint/final STATISTICAL_VERIFICATION.md")
    add_row("786-O control del_len median nt", "241",
            res["del_len_median"]["control"],
            "preprint/final STATISTICAL_VERIFICATION.md")

    def counts_of(key_fn):
        return [key_fn(c) for c in codes]

    model_inputs = {
        "scar_primary": counts_of(lambda c: res["per_sample"][c]["scar_events"]),
        "control_specificity": counts_of(lambda c: res["per_sample"][c]["control_events"]),
        "both_descriptive": counts_of(lambda c: res["per_sample"][c]["both_events"]),
        "other_descriptive": counts_of(lambda c: res["per_sample"][c]["other_events"]),
        "scar_unique_sites": counts_of(lambda c: recount[c]["scar_unique_tx_L_R"]),
        "control_unique_sites": counts_of(lambda c: recount[c]["control_unique_tx_L_R"]),
        "mitd1_qc": counts_of(lambda c: res["per_sample"][c]["mitd1_reads"]),
        "scar_del>=20": counts_of(lambda c: recount[c]["scar_del>=20"]),
        "scar_del>=50": counts_of(lambda c: recount[c]["scar_del>=50"]),
        "scar_excluding_RCN1": counts_of(lambda c: recount[c]["scar_excl_RCN1"]),
    }
    # reported model values (model_blinded/results.json, as printed in
    # report.md / PHASE1_REPORT / manuscript; 3 dp unless noted)
    reported_models = {
        "scar_primary": ("1.022", "0.772", "1.353", "0.844", "1.238", "0.837"),
        "control_specificity": ("1.155", "0.941", "1.419", "1.024", "1.304", "0.090"),
        "both_descriptive": ("1.171", "0.736", "1.865", "0.891", "1.541", "0.280"),
        "other_descriptive": ("1.057", "0.967", "1.156", "1.000", "1.117", "0.122"),
        "scar_unique_sites": ("0.950", "0.651", "1.386", "0.740", "1.220", "0.709"),
        "control_unique_sites": ("1.024", "0.676", "1.550", "0.803", "1.305", "0.832"),
        "mitd1_qc": ("0.278", "0.219", "0.352", "0.238", "0.324", "0.007"),
        "scar_del>=20": ("0.903", "0.582", "1.400", "0.685", "1.191", "0.511"),
        "scar_del>=50": ("0.998", "0.534", "1.861", "0.693", "1.435", "0.988"),
        "scar_excluding_RCN1": ("1.102", "0.817", "1.488", "0.897", "1.355", "0.408"),
    }
    res["models"] = {}
    for name, counts in model_inputs.items():
        m = fit_model(name, counts, mapped, group)
        res["models"][name] = m
        rep = reported_models[name]
        src = "phase1 model_blinded/results.json"
        add_row(f"786-O {name} RR", rep[0], m["rr"], src)
        add_row(f"786-O {name} F-CI lo", rep[1], m["ci95_F"][0], src)
        add_row(f"786-O {name} F-CI hi", rep[2], m["ci95_F"][1], src)
        add_row(f"786-O {name} chi2-CI lo", rep[3], m["ci95_chi2"][0], src)
        add_row(f"786-O {name} chi2-CI hi", rep[4], m["ci95_chi2"][1], src)
        add_row(f"786-O {name} p_LRT_F", rep[5], m["p_lrt_F"], src)

    # exact reported alpha / phi for primary + specificity classes
    for name, rep_alpha, rep_phi in (
            ("scar_primary", "0.00000614", "0.154"),
            ("control_specificity", "0.000591", "1.671"),
            ("both_descriptive", "0.00713", "2.270"),
            ("other_descriptive", "0.00000614", "0.732"),
            ("mitd1_qc", "0.00000614", "0.857")):
        m = res["models"][name]
        add_row(f"786-O {name} NB alpha", rep_alpha, m["alpha_nb"],
                "phase1 model_blinded/results.json")
        add_row(f"786-O {name} Poisson phi", rep_phi, m["dispersion_phi"],
                "phase1 model_blinded/results.json / STAT_VERIF sec.2")

    # BH over secondary family {control, both, other} F p-values
    fam = ["control_specificity", "both_descriptive", "other_descriptive"]
    qs = bh_qvalues([res["models"][f]["p_lrt_F"] for f in fam])
    res["bh_secondary"] = dict(zip(fam, qs))
    for f, q, rep in zip(fam, qs, ("0.184", "0.280", "0.184")):
        add_row(f"786-O BH q {f}", rep, q,
                "phase1 model_blinded/results.json")

    # pooled counting RR (for comparison with chi2 profile CI)
    for cls in ("scar", "control", "both", "other"):
        e1 = sum(res["per_sample"][c][f"{cls}_events"] for c in codes
                 if res["per_sample"][c]["group"] == "GB")
        e0 = sum(res["per_sample"][c][f"{cls}_events"] for c in codes
                 if res["per_sample"][c]["group"] == "GA")
        n1 = sum(res["per_sample"][c]["mapped"] for c in codes
                 if res["per_sample"][c]["group"] == "GB")
        n0 = sum(res["per_sample"][c]["mapped"] for c in codes
                 if res["per_sample"][c]["group"] == "GA")
        rr, lo, hi, se = counting_rr(e1, n1, e0, n0)
        res[f"pooled_counting_{cls}"] = {
            "events_siMITD1": e1, "events_control": e0,
            "mapped_siMITD1": n1, "mapped_control": n0,
            "rate_siMITD1_per_million": rate_per_m(e1, n1),
            "rate_control_per_million": rate_per_m(e0, n0),
            "rr": rr, "ci95": [lo, hi], "se_log_rr": se}
    add_row("786-O pooled scar rate siMITD1/M", "7.54",
            res["pooled_counting_scar"]["rate_siMITD1_per_million"],
            "preprint/final MANUSCRIPT_NUMBER_CHECKS")
    add_row("786-O pooled scar rate control/M", "7.38",
            res["pooled_counting_scar"]["rate_control_per_million"],
            "preprint/final MANUSCRIPT_NUMBER_CHECKS")
    add_row("786-O pooled control-motif rate siMITD1/M", "32.31",
            res["pooled_counting_control"]["rate_siMITD1_per_million"],
            "preprint/final MANUSCRIPT_NUMBER_CHECKS")
    add_row("786-O pooled control-motif rate control/M", "27.97",
            res["pooled_counting_control"]["rate_control_per_million"],
            "preprint/final MANUSCRIPT_NUMBER_CHECKS")
    add_row("786-O pooled counting scar RR", "1.022",
            res["pooled_counting_scar"]["rr"],
            "preprint/final STATISTICAL_VERIFICATION.md sec.1")
    add_row("786-O pooled counting scar CI lo", "0.844",
            res["pooled_counting_scar"]["ci95"][0],
            "preprint/final STATISTICAL_VERIFICATION.md sec.1")
    add_row("786-O pooled counting scar CI hi", "1.237",
            res["pooled_counting_scar"]["ci95"][1],
            "preprint/final STATISTICAL_VERIFICATION.md sec.1")

    # scar-minus-control excess by group
    res["excess"] = {}
    for grp, label in (("GA", "si-control"), ("GB", "siMITD1")):
        vals = [res["per_sample"][c]["scar_minus_control_per_million"]
                for c in codes if res["per_sample"][c]["group"] == grp]
        res["excess"][grp] = {"label": label, "per_replicate": vals,
                              "mean": statistics.mean(vals),
                              "sd": statistics.stdev(vals)}
    res["excess"]["diff_GB_minus_GA"] = (res["excess"]["GB"]["mean"]
                                         - res["excess"]["GA"]["mean"])
    add_row("786-O excess mean siMITD1/M", "-24.77", res["excess"]["GB"]["mean"],
            "phase1 model_blinded/report.md")
    add_row("786-O excess mean si-control/M", "-20.58", res["excess"]["GA"]["mean"],
            "phase1 model_blinded/report.md (final main.tex)")
    add_row("786-O excess mean si-control/M (STAT_VERIF printing)", "-20.59",
            res["excess"]["GA"]["mean"],
            "preprint/final STATISTICAL_VERIFICATION.md sec.8")
    add_row("786-O excess DiD/M", "-4.19", res["excess"]["diff_GB_minus_GA"],
            "phase1 model_blinded/report.md")

    # mycoplasma
    myco = {}
    for c in codes:
        d = load_json(os.path.join(P1, f"{c}_mycoplasma.json"))
        myco[c] = {"per_million_mate1": d["mycoplasma_mapped_primary"]
                   / d["mate1_reads"] * 1e6,
                   "mapq20_per_million_mate1": d["mycoplasma_mapped_mapq20"]
                   / d["mate1_reads"] * 1e6}
        add_row(f"786-O {c} mycoplasma/M mate1",
                f"{d['mycoplasma_per_million_mate1']:.2f}",
                myco[c]["per_million_mate1"], f"phase1 {c}_mycoplasma.json")
    res["mycoplasma"] = myco
    res["mycoplasma_mean"] = statistics.mean(
        v["per_million_mate1"] for v in myco.values())
    add_row("786-O mycoplasma mean/M", "105.3", res["mycoplasma_mean"],
            "preprint/final STATISTICAL_VERIFICATION.md sec.1")

    # replicate variability of scar rates
    res["replicate_variability"] = {}
    for grp in ("GA", "GB"):
        rates = [res["per_sample"][c]["scar_per_million"] for c in codes
                 if res["per_sample"][c]["group"] == grp]
        res["replicate_variability"][grp] = {
            "scar_rates_per_million": rates, "mean": statistics.mean(rates),
            "sd": statistics.stdev(rates),
            "cv": statistics.stdev(rates) / statistics.mean(rates)}

    # cell-cycle exploratory sensitivity (centred score covariate)
    scores = [float(r["cell_cycle_score"]) for r in rows]
    z = [s - statistics.mean(scores) for s in scores]
    res["cell_cycle_scores"] = dict(zip(codes, scores))
    for name, counts, rep in (
            ("scar_cell_cycle", model_inputs["scar_primary"],
             ("0.809", "0.091", "7.246", "0.237", "2.734", "0.755")),
            ("control_cell_cycle", model_inputs["control_specificity"],
             ("0.688", "0.180", "2.723", "0.366", "1.309", "0.318"))):
        m = fit_model(name, counts, mapped, group, z=z)
        res["models"][name] = m
        src = "phase1 cell_cycle_sensitivity.json"
        add_row(f"786-O {name} RR", rep[0], m["rr"], src)
        add_row(f"786-O {name} F-CI lo", rep[1], m["ci95_F"][0], src)
        add_row(f"786-O {name} F-CI hi", rep[2], m["ci95_F"][1], src)
        add_row(f"786-O {name} chi2-CI lo", rep[3], m["ci95_chi2"][0], src)
        add_row(f"786-O {name} chi2-CI hi", rep[4], m["ci95_chi2"][1], src)
        add_row(f"786-O {name} p_LRT_F", rep[5], m["p_lrt_F"], src)

    # decision rule (frozen): REFUTED iff F-CI includes 1 and excludes <=0.5
    m = res["models"]["scar_primary"]
    lo, hi = m["ci95_F"]
    res["decision"] = {
        "rule": "CONFIRMED: RR<=0.5, 95% CI excludes 1, control CI includes 1. "
                "REFUTED: CI includes 1 and excludes <=0.5. Else INCONCLUSIVE.",
        "scar_rr": m["rr"], "scar_F_CI": [lo, hi],
        "includes_1": bool(lo <= 1 <= hi), "excludes_le_0.5": bool(lo > 0.5),
        "verdict": "REFUTED" if (lo <= 1 <= hi and lo > 0.5) else
                   ("CONFIRMED" if m["rr"] <= 0.5 and hi < 1 else "INCONCLUSIVE"),
        "verdict_chi2_CI": "REFUTED" if (m["ci95_chi2"][0] <= 1 <= m["ci95_chi2"][1]
                                         and m["ci95_chi2"][0] > 0.5) else "other",
    }
    OUT["phase1_786O"] = res
    return res


# --------------------------------------------------------------------------
# 3. Synthetic validation recount
# --------------------------------------------------------------------------
def simulation():
    val = load_json(os.path.join(P0, "sim_validation.json"))
    truth = {}
    with open(os.path.join(P0, "sim_truth.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            truth[r["read"]] = r["read"].split("_")[1]  # sim_<class>_<i>
    detected = Counter()
    with open(os.path.join(P0, "sim_filtered.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["primary"] != "1":
                continue
            base = r["read"].rsplit("/", 1)[0]
            detected[(truth[base], r["class"])] += 1
    res = {"truth_counts": dict(Counter(truth.values())),
           "primary_detected": {f"{a}->{b}": v for (a, b), v in
                                sorted(detected.items())}}
    for cls in ("plain", "scar", "control", "other", "chimera"):
        n = res["truth_counts"][cls]
        det = {b: detected.get((cls, b), 0)
               for b in ("scar", "control", "both", "other")}
        det["no_event"] = n - sum(det.values())
        res[cls] = {"n": n, "events": det}
        rep = val[cls]
        for ev, cnt in rep["events"].items():
            add_row(f"sim {cls} -> {ev}", str(cnt), det[ev],
                    "phase0 sim_validation.json (recount sim_truth x sim_filtered primary)")
    # length-binned scar-only sensitivity: needs truth del_len
    bins = [(10, 20), (20, 50), (50, 100), (100, 300), (300, 1001)]
    truth_rows = {}
    with open(os.path.join(P0, "sim_truth.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            truth_rows[r["read"]] = r
    det_class = {}
    with open(os.path.join(P0, "sim_filtered.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["primary"] == "1":
                det_class[r["read"].rsplit("/", 1)[0]] = r["class"]
    res["scar_length_bins"] = {}
    for lo, hi in bins:
        members = [name for name, r in truth_rows.items()
                   if name.startswith("sim_scar_")
                   and lo <= int(r["del_len"]) < hi]
        scar_only = sum(det_class.get(m) == "scar" for m in members)
        res["scar_length_bins"][f"{lo}-{hi}"] = {
            "n": len(members), "scar_only": scar_only,
            "sensitivity": scar_only / len(members) if members else None}
        rep = val[f"scar_del_{lo}_{hi}"]
        add_row(f"sim scar del {lo}-{hi} n", str(rep["n"]), len(members),
                "phase0 sim_validation.json (recount)")
        add_row(f"sim scar del {lo}-{hi} scar-only",
                str(rep["detected_scar_only"]), scar_only,
                "phase0 sim_validation.json (recount)")
    # sensitivity ratio + misclassification difference with Wald CIs
    p_s, p_c = 782 / 2000, 791 / 2000
    ratio = p_s / p_c
    se_log = math.sqrt(1 / 782 - 1 / 2000 + 1 / 791 - 1 / 2000)
    res["sensitivity"] = {
        "scar_only": p_s, "control_only": p_c,
        "scar_incl_both": (782 + 138) / 2000,
        "control_incl_both": (791 + 109) / 2000,
        "ratio": ratio,
        "ratio_ci95": [math.exp(math.log(ratio) - Z975 * se_log),
                       math.exp(math.log(ratio) + Z975 * se_log)]}
    add_row("sim scar-only sensitivity %", "39.1", p_s * 100,
            "phase0 PHASE0_REPORT")
    add_row("sim control-only sensitivity %", "39.6", p_c * 100,
            "phase0 PHASE0_REPORT")
    add_row("sim sensitivity ratio", "0.989", ratio,
            "preprint/final MANUSCRIPT_NUMBER_CHECKS")
    add_row("sim sensitivity ratio CI lo", "0.915", res["sensitivity"]["ratio_ci95"][0],
            "preprint/final MANUSCRIPT_NUMBER_CHECKS")
    add_row("sim sensitivity ratio CI hi", "1.068", res["sensitivity"]["ratio_ci95"][1],
            "preprint/final MANUSCRIPT_NUMBER_CHECKS")
    d = (48 - 43) / 2000
    se_d = math.sqrt((48 / 2000) * (1 - 48 / 2000) / 2000
                     + (43 / 2000) * (1 - 43 / 2000) / 2000)
    res["misclassification"] = {"other_to_scar": 48, "other_to_control": 43,
                                "difference": d,
                                "ci95": [d - Z975 * se_d, d + Z975 * se_d]}
    add_row("sim misclassification difference", "0.0025", d,
            "preprint/final MANUSCRIPT_NUMBER_CHECKS")
    add_row("sim misclassification diff CI lo", "-0.0067",
            res["misclassification"]["ci95"][0],
            "preprint/final MANUSCRIPT_NUMBER_CHECKS")
    add_row("sim misclassification diff CI hi", "0.0117",
            res["misclassification"]["ci95"][1],
            "preprint/final MANUSCRIPT_NUMBER_CHECKS")
    OUT["simulation"] = res
    return res


# --------------------------------------------------------------------------
# 4. Power: Phase 0 exact-Poisson table + 786-O MDRR
# --------------------------------------------------------------------------
def _exact_poisson_power(mu0, rr):
    """Two-sided exact Poisson test, control mean mu0 treated as known,
    alpha=0.05: reject X<=cL with P_mu0(X<=cL)<=0.025 (largest such cL)
    or X>=cU with P_mu0(X>=cU)<=0.025 (smallest such cU)."""
    c_lo = -1
    x = 0
    while stats.poisson.cdf(x, mu0) <= 0.025:
        c_lo, x = x, x + 1
    c_hi = int(stats.poisson.ppf(0.975, mu0)) + 1
    while stats.poisson.sf(c_hi - 1, mu0) > 0.025:
        c_hi += 1
    while c_hi > 0 and stats.poisson.sf(c_hi - 2, mu0) <= 0.025:
        c_hi -= 1
    mu = mu0 * rr
    power = (stats.poisson.cdf(c_lo, mu) if c_lo >= 0 else 0.0) \
        + stats.poisson.sf(c_hi - 1, mu)
    return float(power)


def _mdrr_grid(mu0):
    best = None
    for i in range(1, 101):
        rr = i / 100
        if _exact_poisson_power(mu0, rr) >= 0.80:
            best = rr
    return best


def power():
    rep = load_json(os.path.join(P0, "power.json"))
    res = {"poisson_table": [], "perturbseq_scenarios": []}
    for row in rep["poisson_table"]:
        mu0 = row["mu0_expected_control_rate_events"]
        entry = {"mu0": mu0, "mdrr_80pct": _mdrr_grid(mu0)}
        for rr in (0.1, 0.3, 0.5):
            entry[f"power_rr{rr}"] = _exact_poisson_power(mu0, rr)
            add_row(f"power.json mu0={mu0} power RR={rr}",
                    f"{row[f'power_rr{rr}']:.3f}", entry[f"power_rr{rr}"],
                    "phase0 power.json")
        if row["mdrr_80pct_power"] is not None:
            add_row(f"power.json mu0={mu0} MDRR",
                    f"{row['mdrr_80pct_power']:.2f}", entry["mdrr_80pct"],
                    "phase0 power.json")
        res["poisson_table"].append(entry)
    for i, row in enumerate(rep["perturbseq_scenarios"]):
        mu0_exact = (row["panel_umis"] * row["bulk_rate_per_million"] / 1e6
                     * row["detect_frac_vs_bulk"])
        # power.json stores mu0 rounded to 1 dp but its power/MDRR values
        # are reproduced only at the unrounded mu0 (verified: scenario 0
        # power 0.606 at mu0=5.00175 vs 0.607 at mu0=5.0; scenario 4
        # 0.850 at mu0=6.84 vs 0.851 at mu0=6.8), so use mu0_exact here.
        entry = {"scenario": i, "mu0_exact": mu0_exact,
                 "mdrr_80pct": _mdrr_grid(mu0_exact),
                 "power_rr0.1": _exact_poisson_power(mu0_exact, 0.1)}
        add_row(f"power.json scenario{i} mu0", f"{row['mu0']:.1f}", mu0_exact,
                "phase0 power.json")
        if row["mdrr"] is not None:
            add_row(f"power.json scenario{i} MDRR", f"{row['mdrr']:.2f}",
                    entry["mdrr_80pct"], "phase0 power.json")
        add_row(f"power.json scenario{i} power RR=0.1",
                f"{row['power_rr0.1']:.3f}", entry["power_rr0.1"],
                "phase0 power.json")
        res["perturbseq_scenarios"].append(entry)

    # 786-O design MDRR: -log rho = (k + z_0.80) * SE(rho),
    # SE = sqrt(1/207 + 1/(207 rho) + 2 alpha/3)
    z80 = float(stats.norm.ppf(0.80))
    res["mdrr_786O"] = {}
    for calib, k in (("F", math.sqrt(float(stats.f.ppf(0.95, 1, 4)))),
                     ("chi2", Z975)):
        for alpha in (0.0, 0.005, 0.02, 0.05):
            def eqn(rho, k=k, alpha=alpha):
                return -math.log(rho) - (k + z80) * math.sqrt(
                    1 / 207 + 1 / (207 * rho) + 2 * alpha / 3)
            root = optimize.brentq(eqn, 0.05, 0.999, xtol=1e-12)
            res["mdrr_786O"][f"{calib}_alpha{alpha}"] = root
    add_row("786-O MDRR F alpha=0", "0.673", res["mdrr_786O"]["F_alpha0.0"],
            "preprint/final main.tex (0.67/0.673)")
    add_row("786-O MDRR F alpha=0 (4dp)", "0.6726",
            res["mdrr_786O"]["F_alpha0.0"],
            "preprint/final STATISTICAL_VERIFICATION.md sec.5")
    add_row("786-O MDRR chi2 alpha=0", "0.74", res["mdrr_786O"]["chi2_alpha0.0"],
            "preprint/final main.tex")
    add_row("786-O MDRR chi2 alpha=0 (3dp)", "0.742",
            res["mdrr_786O"]["chi2_alpha0.0"],
            "preprint/final MANUSCRIPT_NUMBER_CHECKS")
    for alpha, rep3, rep2 in ((0.005, "0.635", "0.64"), (0.02, "0.552", "0.55"),
                              (0.05, "0.449", "0.45")):
        add_row(f"786-O MDRR F alpha={alpha}", rep3,
                res["mdrr_786O"][f"F_alpha{alpha}"],
                "preprint/final MANUSCRIPT_NUMBER_CHECKS")
        add_row(f"786-O MDRR F alpha={alpha} (main.tex 2dp)", rep2,
                res["mdrr_786O"][f"F_alpha{alpha}"],
                "preprint/final main.tex")
    # Wald-F vs realised F log-width for primary
    m = OUT["phase1_786O"]["models"]["scar_primary"]
    res["log_width_F_realised"] = m["log_ci95_F"][1] - m["log_ci95_F"][0]
    res["log_width_F_wald"] = 2 * math.sqrt(float(stats.f.ppf(0.95, 1, 4))) \
        * math.sqrt(1 / 212 + 1 / 207)
    add_row("786-O realised F log-width", "0.561", res["log_width_F_realised"],
            "preprint/final MANUSCRIPT_NUMBER_CHECKS")
    add_row("786-O Wald-F log-width", "0.543", res["log_width_F_wald"],
            "preprint/final MANUSCRIPT_NUMBER_CHECKS")
    OUT["power"] = res
    return res


# --------------------------------------------------------------------------
# 5. Proposition numerics (dilution / buried / hiding / Clopper-Pearson)
# --------------------------------------------------------------------------
def propositions():
    t = OUT["t24"]["rr_vs_nc"]["POOLED_KD_scar"]
    lam0_t24, lam1_t24 = t["nc_rate_per_million"], t["kd_rate_per_million"]
    p = OUT["phase1_786O"]["pooled_counting_scar"]
    lam0, lam1 = p["rate_control_per_million"], p["rate_siMITD1_per_million"]
    res = {"t24_rates": [lam0_t24, lam1_t24], "o786_rates": [lam0, lam1]}
    res["dilution_t24"] = {}
    for b, rep in ((0, "0.375"), (5, "0.307"), (10, "0.223"), (15, "0.115")):
        rho = (lam1_t24 - b) / (lam0_t24 - b)
        res["dilution_t24"][str(b)] = rho
        add_row(f"dilution T24 rho(b={b}/M)", rep, rho,
                "preprint/math-formal PROOF_VERIFICATION (task brief)")
    add_row("dilution T24 rho(b=15/M) (final main.tex printing)", "0.116",
            res["dilution_t24"]["15"], "preprint/final main.tex rem:mixture-numerics")
    res["dilution_786O"] = {str(b): (lam1 - b) / (lam0 - b)
                            for b in (0, 2, 4, 6, 7)}
    # buried-component bound from rerun F lower limit
    L = OUT["phase1_786O"]["models"]["scar_primary"]["ci95_F"][0]
    res["buried"] = {"L": L, "one_minus_L": 1 - L}
    for f, rep in ((0.75, "0.696"), (0.50, "0.544"), (0.25, "0.088")):
        bound = max(0.0, 1 - (1 - L) / f)
        res["buried"][str(f)] = bound
        add_row(f"buried bound f={f}", rep, bound,
                "preprint/final main.tex (uses rounded 1-L=0.228)")
    add_row("buried bound f=0.25 (PROOF_VERIF printing)", "0.087",
            res["buried"]["0.25"], "preprint/math-formal PROOF_VERIFICATION")
    add_row("buried 1-L", "0.228", 1 - L, "preprint/final main.tex")
    # group-specific background hiding rho<=1/2
    # b1-b0 >= lam1 - 0.5*lam0 - 0.5*b0 ; b0=(1-f)*lam0
    const = lam1 - 0.5 * lam0 - 0.5 * lam0       # f=0 limit: lam1-lam0
    slope = 0.5 * lam0
    res["hiding"] = {"intercept": const, "slope_per_f": slope}
    add_row("hiding intercept/M", "0.16", const, "preprint/final main.tex eq:hide")
    add_row("hiding slope/M per f", "3.69", slope, "preprint/final main.tex eq:hide")
    for f, rep in ((0.25, "1.08"), (0.50, "2.01"), (0.75, "2.93"), (1.0, "3.85")):
        val = const + slope * f
        res["hiding"][str(f)] = val
        add_row(f"hiding required b1-b0 f={f} /M", rep, val,
                "preprint/final main.tex")
    # control-motif rise + tracking thresholds + ratio of RRs
    ctrl = OUT["phase1_786O"]["pooled_counting_control"]
    rise = ctrl["rate_siMITD1_per_million"] - ctrl["rate_control_per_million"]
    res["control_rise_per_million"] = rise
    add_row("786-O control-motif rise/M", "4.34", rise, "preprint/final main.tex")
    b0_thresh = (lam1 - 0.5 * lam0) / (ctrl["rr"] - 0.5)
    res["proportional_tracking"] = {"b0_threshold": b0_thresh,
                                    "f_max": 1 - b0_thresh / lam0}
    add_row("proportional-tracking b0 threshold/M", "5.88", b0_thresh,
            "preprint/final main.tex")
    add_row("proportional-tracking f max", "0.20",
            res["proportional_tracking"]["f_max"], "preprint/final main.tex")
    ror_786 = OUT["phase1_786O"]["models"]["scar_primary"]["rr"] \
        / OUT["phase1_786O"]["models"]["control_specificity"]["rr"]
    ror_t24 = t["rr"] / OUT["t24"]["rr_vs_nc"]["POOLED_KD_control"]["rr"]
    res["ratio_of_rrs"] = {"786O": ror_786, "T24": ror_t24}
    add_row("ratio of RRs 786-O", "0.88", ror_786, "preprint/final main.tex")
    add_row("ratio of RRs T24", "0.42", ror_t24, "preprint/final main.tex")
    # Clopper-Pearson at zero events (per million reads)
    res["clopper_pearson"] = {}
    for n, label, rep1, rep2 in ((20000, "plain", "149.8", "184.4"),
                                 (1000, "chimera", "2991", "3682")):
        one = (1 - 0.05 ** (1 / n)) * 1e6
        two = (1 - 0.025 ** (1 / n)) * 1e6
        res["clopper_pearson"][label] = {"n": n, "one_sided95_per_M": one,
                                         "two_sided95_per_M": two}
        add_row(f"CP {label} 0/{n} one-sided 95% upper/M", rep1, one,
                "preprint/final main.tex prop:fpr")
        add_row(f"CP {label} 0/{n} two-sided 95% upper/M", rep2, two,
                "preprint/final main.tex prop:fpr")
    OUT["propositions"] = res
    return res


def main():
    t24()
    phase1()
    simulation()
    power()
    propositions()
    with open(os.path.join(HERE, "rerun_results.json"), "w") as fh:
        json.dump(OUT, fh, indent=1, default=float)
    with open(os.path.join(HERE, "REPORTED_VS_RERUN.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["quantity", "reported", "rerun", "abs_diff",
                    "match_within_rounding", "source"])
        for r in ROWS:
            w.writerow([r["quantity"], r["reported"], f"{r['rerun']:.6g}",
                        f"{r['abs_diff']:.3g}", r["match"], r["source"]])
    n_match = sum(r["match"] == "Y" for r in ROWS)
    print(f"{len(ROWS)} comparisons, {n_match} match within rounding, "
          f"{len(ROWS) - n_match} mismatch")
    for r in ROWS:
        if r["match"] == "N":
            print(f"  MISMATCH {r['quantity']}: reported {r['reported']} "
                  f"rerun {r['rerun']:.6g} diff {r['abs_diff']:.3g} "
                  f"[{r['source']}]")
    m = OUT["phase1_786O"]["models"]["scar_primary"]
    print(f"786-O primary RR {m['rr']:.4f} F-CI {m['ci95_F']} "
          f"chi2-CI {m['ci95_chi2']} p_F {m['p_lrt_F']:.4f} "
          f"verdict {OUT['phase1_786O']['decision']['verdict']}")


if __name__ == "__main__":
    main()
