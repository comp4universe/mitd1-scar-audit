#!/usr/bin/env python3
"""
Phase 1 primary model -- MITD1 scar study (Claude Conjecture #322), GSE214635.
Frozen preregistration: phase1/PREREGISTRATION_FROZEN_2026-12-21.md
Blinded analysis: groups are GA / GB. This script never needs, and must not
be given, the unblinding key. Both RR orientations are reported.

INPUT FORMAT (coordinator produces this from detector outputs)
---------------------------------------------------------------
A per-sample summary file, TSV (header row) or JSON (list of objects, or
{"samples": [...]}) with one row per sample. Required fields:

  code                    sample code (string, unique; blinded)
  group                   "GA" or "GB" (blinded; any two labels accepted,
                          sorted order defines the reference, with a warning)
  mapped_primary_mapq20   denominator: primary mapped reads, MAPQ>=20 (>0)
                          aliases: mapped, mapped_reads, mapped_mapq20
  scar_events             scar-only deletion events, del>=5 (primary endpoint)
  control_events          control-only motif events, del>=5
  both_events             both-motif events, del>=5
  other_events            other-motif events, del>=5

Optional fields (used only if present and non-missing for every sample):

  scar_unique_sites / control_unique_sites / both_unique_sites /
  other_unique_sites      unique sites per class (aliases: scar_unique, ...)
  mitd1_reads             MITD1 reads (knockdown QC model, same offset)
  batch                   batch label (categorical covariate)
  reads_per_cell          continuous covariate (bulk: usually absent)
  pct_expr                MITD1 pct_expr / remaining fraction
                          (alias: mitd1_fraction). POST-TREATMENT: flagged
                          as mediator/collider risk, never in primary model.
  cell_cycle_score        continuous covariate
  event_tsv               path (relative to the summary file) to a per-sample
                          event table for deletion-length / top-gene
                          sensitivities. Columns: gene (aliases gene_id,
                          symbol), del_len (aliases deletion_length,
                          del_length, length), class (aliases motif_class,
                          category; values scar/control/both/other, with
                          "-only" suffixes accepted). One row per event.

MODEL (preregistration, frozen)
-------------------------------
Primary endpoint: scar-only rate. Negative-binomial (NB2: Var = mu +
alpha*mu^2) count model, log link, offset log(mapped_primary_mapq20),
group term, two-sided alpha = 0.05. Identical model for control motif
(specificity), both/other classes (descriptive), unique-site counts,
MITD1 reads (QC), and event-table sensitivities.
Inference: NB2 maximum likelihood (scipy); 95% CI for log RR by profile
likelihood with a small-sample F critical value (LR crit = F_{1,df_resid}
95th percentile instead of chi2_1), p by the corresponding F-calibrated
likelihood-ratio test. Rationale (dummy-data validation, model_validation
.md): at n=6 the usual chi2 profile/LRT is anti-conservative (95% CI
coverage 84-89%, type-I error 11-16% at nominal 5% when alpha>0, because
alpha is downward-biased at n=6); the F crit restores coverage to
96-99% / type-I 1-2%. The uncalibrated chi2 profile CI and LRT p are
reported alongside as sensitivities. The preregistration fixes the NB
model and alpha=0.05, not the critical value; this calibration is the
pre-unblinding choice that honours the stated alpha.
Wald (z and t with residual df), Poisson, and quasi-Poisson fits are
reported as comparisons. If statsmodels is importable (venv:
phase1/.venv_model), its NegativeBinomial fit of the identical likelihood
is run as a cross-check and the agreement is recorded; headline numbers
come from the scipy fit because it supports profile CIs and the
alpha->0 / zero-count boundaries that occur at n=6.

COVARIATE RULE (pre-specified here, before unblinding; deviation logged)
------------------------------------------------------------------------
Preregistration lists covariates batch, reads/cell, MITD1 pct_expr,
cell-cycle. With n=6 (3 vs 3) that full set is generally inestimable, and
pct_expr (knockdown efficiency) is post-treatment: it lies on the causal
path siMITD1 -> MITD1 mRNA down -> scar rate down, so conditioning on it
biases the group effect toward the null (mediator/collider risk). Rule:
  1. pct_expr / mitd1_fraction is NEVER in the primary model; it is fitted
     only as a labelled sensitivity. (Logged deviation, with rationale.)
  2. Attempt the remaining preregistration covariate model
     (batch + reads_per_cell + cell_cycle_score, whichever are present,
     non-constant, complete). Accept it as primary only if: residual
     df >= 2, design full rank / not confounded with group, fit converges,
     group SE finite. Continuous covariates are centred/scaled (per SD).
  3. If that fails but batch alone is crossed with group and estimable
     (residual df >= 2), batch-adjusted model is primary (design-based).
  4. Otherwise group-only model is primary. Every fallback is logged in
     the output as a deviation with its reason.
  The group-only model is ALWAYS also reported as a sensitivity, and each
  single covariate is fitted one-at-a-time as a sensitivity when df >= 2.
  Policy flag --covariate-policy design instead makes only crossed batch
  eligible for the primary model (all else sensitivity); default is
  "prereg" (steps above). Choose before unblinding; do not switch after.

DECISION RULE (applied only after unblinding, to siMITD1 vs si-control)
----------------------------------------------------------------------
  CONFIRMED:    RR <= 0.5, 95% CI excludes 1 (upper < 1), control-motif
                95% CI includes 1.
  REFUTED:      95% CI includes 1 and excludes <= 0.5 (lower > 0.5).
  INCONCLUSIVE: anything else.
Blinded output shows the hypothetical decision under each orientation.

USAGE
-----
  python3 primary_model.py --input summary.tsv --outdir results/blinded_run
  phase1/.venv_model/bin/python primary_model.py --input ... --outdir ...
      (same, plus statsmodels cross-check)
  python3 primary_model.py --self-test
  python3 primary_model.py --validate --outdir results/validation [--sims 500]
Outputs in outdir: results.json, report.md (validation: validation.json/.md).
No real Phase 1 data were used in developing or validating this script;
all validation is on synthetic dummy summaries.
"""
import argparse
import csv
import json
import math
import os
import sys

import numpy as np
from scipy import optimize, special, stats

ALPHA_LEVEL = 0.05
CHI2_95_1 = float(stats.chi2.ppf(0.95, 1))  # 3.8415
LOG_ALPHA_BOUNDS = (-12.0, math.log(5.0))    # alpha in [6e-6, 5]
BETA_BOUND = 30.0

ALIASES = {
    "mapped_primary_mapq20": ["mapped_primary_mapq20", "mapped", "mapped_reads",
                              "mapped_mapq20", "mapped_primary"],
    "scar_events": ["scar_events", "scar"],
    "control_events": ["control_events", "control"],
    "both_events": ["both_events", "both"],
    "other_events": ["other_events", "other"],
    "scar_unique_sites": ["scar_unique_sites", "scar_unique", "unique_scar_sites"],
    "control_unique_sites": ["control_unique_sites", "control_unique",
                             "unique_control_sites"],
    "both_unique_sites": ["both_unique_sites", "both_unique", "unique_both_sites"],
    "other_unique_sites": ["other_unique_sites", "other_unique",
                           "unique_other_sites"],
    "mitd1_reads": ["mitd1_reads", "mitd1"],
    "batch": ["batch"],
    "reads_per_cell": ["reads_per_cell", "reads_cell"],
    "pct_expr": ["pct_expr", "mitd1_fraction", "mitd1_pct_expr"],
    "cell_cycle_score": ["cell_cycle_score", "cell_cycle"],
    "event_tsv": ["event_tsv", "events_tsv", "event_file"],
}
REQUIRED = ["code", "group", "mapped_primary_mapq20", "scar_events",
            "control_events", "both_events", "other_events"]
COUNT_FIELDS = ["scar_events", "control_events", "both_events", "other_events",
                "scar_unique_sites", "control_unique_sites",
                "both_unique_sites", "other_unique_sites", "mitd1_reads"]


# --------------------------------------------------------------------------
# Input
# --------------------------------------------------------------------------
def _get(row, field):
    for name in ALIASES.get(field, [field]):
        if name in row and row[name] not in (None, "", "NA", "nan"):
            return row[name]
    return None


def load_summary(path):
    """Load TSV/JSON summary; return (rows, warnings). Rows are normalised."""
    warnings = []
    if path.endswith(".json"):
        with open(path) as fh:
            data = json.load(fh)
        raw = data["samples"] if isinstance(data, dict) else data
    else:
        with open(path, newline="") as fh:
            raw = list(csv.DictReader(fh, delimiter="\t"))
    if not raw:
        raise ValueError("summary file has no rows")
    rows = []
    for r in raw:
        row = {"code": str(r.get("code", "")).strip(),
               "group": str(r.get("group", "")).strip()}
        for field in ALIASES:
            v = _get(r, field)
            if v is None:
                row[field] = None
            elif field in ("batch", "event_tsv"):
                row[field] = str(v).strip()
            else:
                row[field] = float(v)
        rows.append(row)
    # validation
    codes = [r["code"] for r in rows]
    if len(set(codes)) != len(codes) or any(not c for c in codes):
        raise ValueError(f"sample codes must be non-empty and unique: {codes}")
    groups = sorted(set(r["group"] for r in rows))
    if len(groups) != 2:
        raise ValueError(f"expected exactly 2 groups, got {groups}")
    if groups != ["GA", "GB"]:
        warnings.append(f"group labels are {groups}, not GA/GB; reference is "
                        f"{groups[0]!r}, contrast is {groups[1]} vs {groups[0]}")
    for g in groups:
        n = sum(r["group"] == g for r in rows)
        if n < 2:
            raise ValueError(f"group {g} has only {n} sample(s)")
        if n != 3:
            warnings.append(f"group {g} has n={n} (preregistration expects 3)")
    for r in rows:
        for f in REQUIRED[2:]:
            if r[f] is None:
                raise ValueError(f"{r['code']}: missing required field {f}")
        if r["mapped_primary_mapq20"] <= 0:
            raise ValueError(f"{r['code']}: mapped_primary_mapq20 must be > 0")
        for f in COUNT_FIELDS:
            if r[f] is not None:
                if r[f] < 0:
                    raise ValueError(f"{r['code']}: {f} is negative")
                if abs(r[f] - round(r[f])) > 1e-6:
                    warnings.append(f"{r['code']}: {f}={r[f]} not an integer")
                r[f] = int(round(r[f]))
        for cls in ("scar", "control", "both", "other"):
            u, e = r[f"{cls}_unique_sites"], r[f"{cls}_events"]
            if u is not None and e is not None and u > e:
                warnings.append(f"{r['code']}: {cls} unique sites ({u}) exceed "
                                f"events ({e})")
    return rows, warnings


# --------------------------------------------------------------------------
# NB2 / Poisson likelihood machinery
# --------------------------------------------------------------------------
def _nb_negll_grad(theta, y, X, offset, fixed_idx=None, fixed_val=0.0):
    """Negative log-likelihood and gradient. theta = [beta..., log_alpha],
    or with beta[fixed_idx] held at fixed_val and removed from theta."""
    if fixed_idx is None:
        beta, log_alpha = theta[:-1], theta[-1]
    else:
        beta = np.insert(theta[:-1], fixed_idx, fixed_val)
        log_alpha = theta[-1]
    alpha = math.exp(log_alpha)
    eta = offset + X @ beta
    eta = np.clip(eta, -700, 700)
    mu = np.exp(eta)
    r = 1.0 / alpha
    ll = np.sum(special.gammaln(y + r) - special.gammaln(r)
                - special.gammaln(y + 1.0)
                + r * np.log(r / (r + mu)) + y * np.log(mu / (r + mu)))
    # d ll / d eta = (y - mu) / (1 + alpha*mu)
    score_eta = (y - mu) / (1.0 + alpha * mu)
    grad_beta = X.T @ score_eta
    # d ll / d r, then d/d log_alpha = -r * d/dr
    dll_dr = np.sum(special.digamma(y + r) - special.digamma(r)
                    + np.log(r / (r + mu)) + (mu - y) / (r + mu))
    grad_log_alpha = -r * dll_dr
    if fixed_idx is not None:
        grad_beta = np.delete(grad_beta, fixed_idx)
    grad = np.append(grad_beta, grad_log_alpha)
    return -ll, -grad


def _projected_grad_max(theta, y, X, offset, fixed_idx, fixed_val, bounds):
    """Max |projected gradient| of negll at theta (bound components whose
    gradient points out of the feasible region count as zero). L-BFGS-B
    reports ABNORMAL_TERMINATION_IN_LNSRCH at the alpha->0 boundary even
    at the optimum; this is the reliable convergence check there."""
    _, grad = _nb_negll_grad(theta, y, X, offset, fixed_idx, fixed_val)
    proj = []
    for val, gr, (lo, hi) in zip(theta, grad, bounds):
        if val <= lo + 1e-8 and gr > 0:
            proj.append(0.0)
        elif val >= hi - 1e-8 and gr < 0:
            proj.append(0.0)
        else:
            proj.append(abs(gr))
    return max(proj) if proj else 0.0


def _fit_nb_theta(y, X, offset, fixed_idx=None, fixed_val=0.0, start=None, quick=False):
    """Maximise NB2 likelihood (optionally with one beta fixed). Multi-start."""
    p = X.shape[1]
    n_free_beta = p if fixed_idx is None else p - 1
    # sensible intercept start from pooled rate
    pooled = math.log(max(y.sum(), 0.5) / np.exp(offset).sum())
    starts = []
    if start is not None:
        starts.append(np.asarray(start, dtype=float))
        if quick:
            bounds = [(-BETA_BOUND, BETA_BOUND)] * n_free_beta + [LOG_ALPHA_BOUNDS]
            s = np.clip(starts[0], [b[0] + 1e-6 for b in bounds],
                        [b[1] - 1e-6 for b in bounds])
            res = optimize.minimize(
                _nb_negll_grad, s, args=(y, X, offset, fixed_idx, fixed_val),
                jac=True, method="L-BFGS-B", bounds=bounds,
                options={"maxiter": 500, "ftol": 1e-11, "gtol": 1e-8})
            theta = res.x
            if fixed_idx is None:
                beta, log_alpha = theta[:-1], theta[-1]
            else:
                beta = np.insert(theta[:-1], fixed_idx, fixed_val)
                log_alpha = theta[-1]
            conv = bool(res.success) or _projected_grad_max(
                theta, y, X, offset, fixed_idx, fixed_val, bounds) < 1e-3
            return {"beta": beta, "alpha": math.exp(log_alpha),
                    "loglik": -res.fun, "converged": conv,
                    "theta": theta, "message": str(res.message)}
    for la in (-3.0, -0.5, -6.0):
        b0 = np.zeros(n_free_beta)
        # intercept is beta[0]; if fixed_idx==0 it is not free (never our case)
        if fixed_idx != 0 and n_free_beta > 0:
            b0[0] = pooled
        starts.append(np.append(b0, la))
    bounds = [(-BETA_BOUND, BETA_BOUND)] * n_free_beta + [LOG_ALPHA_BOUNDS]
    best = None
    for s in starts:
        s = np.clip(s, [b[0] + 1e-6 for b in bounds],
                    [b[1] - 1e-6 for b in bounds])
        try:
            res = optimize.minimize(
                _nb_negll_grad, s, args=(y, X, offset, fixed_idx, fixed_val),
                jac=True, method="L-BFGS-B", bounds=bounds,
                options={"maxiter": 500, "ftol": 1e-11, "gtol": 1e-8})
        except Exception:
            continue
        if best is None or res.fun < best.fun - 1e-10:
            best = res
        # first start usually suffices (likelihood is unimodal in practice;
        # verified against statsmodels + large-n recovery in validation).
        # Only spend extra starts if the optimum looks unconverged.
        if _projected_grad_max(best.x, y, X, offset, fixed_idx, fixed_val,
                               bounds) < 1e-3:
            break
    if best is None:
        raise RuntimeError("NB optimisation failed for all starts")
    theta = best.x
    if fixed_idx is None:
        beta, log_alpha = theta[:-1], theta[-1]
    else:
        beta = np.insert(theta[:-1], fixed_idx, fixed_val)
        log_alpha = theta[-1]
    bounds = [(-BETA_BOUND, BETA_BOUND)] * n_free_beta + [LOG_ALPHA_BOUNDS]
    conv = bool(best.success) or _projected_grad_max(
        theta, y, X, offset, fixed_idx, fixed_val, bounds) < 1e-3
    return {"beta": beta, "alpha": math.exp(log_alpha), "loglik": -best.fun,
            "converged": conv, "theta": theta,
            "message": str(best.message)}


def _numeric_hessian_se(y, X, offset, theta):
    """SEs from finite-difference Hessian of negll at theta (full params)."""
    n = len(theta)
    f0, _ = _nb_negll_grad(theta, y, X, offset)
    H = np.zeros((n, n))
    steps = np.maximum(1e-5, 1e-5 * np.abs(theta))
    for i in range(n):
        ei = np.zeros(n); ei[i] = steps[i]
        fp, _ = _nb_negll_grad(theta + ei, y, X, offset)
        fm, _ = _nb_negll_grad(theta - ei, y, X, offset)
        H[i, i] = (fp - 2 * f0 + fm) / steps[i] ** 2
        for j in range(i + 1, n):
            ej = np.zeros(n); ej[j] = steps[j]
            fpp, _ = _nb_negll_grad(theta + ei + ej, y, X, offset)
            fpm, _ = _nb_negll_grad(theta + ei - ej, y, X, offset)
            fmp, _ = _nb_negll_grad(theta - ei + ej, y, X, offset)
            fmm, _ = _nb_negll_grad(theta - ei - ej, y, X, offset)
            H[i, j] = H[j, i] = (fpp - fpm - fmp + fmm) / (4 * steps[i] * steps[j])
    try:
        cov = np.linalg.inv(H)
        diag = np.diag(cov)
        se = np.where(diag > 0, np.sqrt(np.maximum(diag, 0)), np.nan)
        if not np.all(np.isfinite(se)):
            raise np.linalg.LinAlgError
        return se, cov
    except np.linalg.LinAlgError:
        return np.full(n, np.nan), None



def _profile_lr_fn(y, X, offset, fit, idx):
    """LR statistic for beta[idx]=b, profiling other betas and alpha.
    Warm-started from the previous evaluation for speed."""
    ll_max = fit["loglik"]
    theta_full = fit.get("theta")
    if theta_full is not None and len(theta_full) == X.shape[1] + 1:
        warm0 = np.delete(theta_full, idx)
    else:
        warm0 = None
    state = {"warm": warm0}

    def lr(b):
        f = _fit_nb_theta(y, X, offset, fixed_idx=idx, fixed_val=b,
                          start=state["warm"], quick=state["warm"] is not None)
        state["warm"] = f["theta"]
        return 2.0 * (ll_max - f["loglik"])
    return lr


def _bisect_lr(lr, crit, b_inside, b_outside, lr_inside=None, lr_outside=None):
    """Root of lr(b)=crit between a point inside CI (lr<crit) and outside.
    sqrt(LR) is ~linear in b, so interpolate on sqrt(LR) with bisection
    fallback; tolerance 5e-4 on log-RR scale (0.05% on RR)."""
    lo, hi = min(b_inside, b_outside), max(b_inside, b_outside)
    inside_is_lo = b_inside < b_outside
    lr_lo = lr_inside if inside_is_lo else lr_outside
    lr_hi = lr_outside if inside_is_lo else lr_inside
    if lr_lo is None:
        lr_lo = lr(lo)
    if lr_hi is None:
        lr_hi = lr(hi)
    for _ in range(60):
        if hi - lo < 5e-4:
            break
        s_lo, s_hi, s_crit = math.sqrt(max(lr_lo, 0)), math.sqrt(max(lr_hi, 0)), math.sqrt(crit)
        if s_hi > s_lo:
            mid = lo + (hi - lo) * (s_crit - s_lo) / (s_hi - s_lo)
        else:
            mid = 0.5 * (lo + hi)
        # keep proposal safely inside bracket
        margin = 0.02 * (hi - lo)
        mid = min(max(mid, lo + margin), hi - margin)
        lr_mid = lr(mid)
        if lr_mid < crit:
            if inside_is_lo:
                lo, lr_lo = mid, lr_mid
            else:
                hi, lr_hi = mid, lr_mid
        else:
            if inside_is_lo:
                hi, lr_hi = mid, lr_mid
            else:
                lo, lr_lo = mid, lr_mid
    return 0.5 * (lo + hi)


def _profile_ci(y, X, offset, fit, idx=1, level=0.95, se_i=None, crit=None):
    """Profile-likelihood CI for beta[idx] (log scale). A bound may be
    +/-inf under separation (zero total count in one group), in which case
    fit["beta"][idx] is +/-inf and fit["loglik"] is the supremum."""
    if crit is None:
        crit = float(stats.chi2.ppf(level, 1))
    b_hat = fit["beta"][idx]
    lr = _profile_lr_fn(y, X, offset, fit, idx)

    if not np.isfinite(b_hat):
        # lr(b) is monotone: decreasing in b if b_hat=-inf, increasing if +inf.
        # Finite bound is the unique root of lr(b)=crit (if it exists within
        # |b|<=25); the other bound is infinite.
        direction = +1 if b_hat < 0 else -1  # side of the finite bound
        # walk from 0 toward the finite-bound side and toward separation
        # to bracket the root
        b0 = 0.0
        lr0 = lr(b0)
        if lr0 >= crit:
            # root lies between 0 and separation direction (-direction)
            b_in = None
            step, b = 0.5, b0
            for _ in range(80):
                b_new = b - direction * step
                if abs(b_new) > 25:
                    break
                if lr(b_new) < crit:
                    b_in = b_new
                    break
                b, step = b_new, step * 1.6
            if b_in is None:
                bound = -direction * math.inf
            else:
                bound = _bisect_lr(lr, crit, b_in, b0 if b == b0 else b)
        else:
            # CI includes b=0; root lies on the finite-bound side of 0
            b_out = None
            step, b = 0.5, b0
            for _ in range(80):
                b_new = b + direction * step
                if abs(b_new) > 25:
                    break
                if lr(b_new) >= crit:
                    b_out = b_new
                    break
                b, step = b_new, step * 1.6
            bound = (direction * math.inf if b_out is None
                     else _bisect_lr(lr, crit, b, b_out))
        return (-math.inf, bound) if b_hat < 0 else (bound, math.inf)

    if se_i is None or not np.isfinite(se_i) or se_i <= 0:
        se, _ = _numeric_hessian_se(y, X, offset, fit["theta"])
        se_i = se[idx] if np.isfinite(se[idx]) and se[idx] > 0 else 0.5

    def find_bound(direction):
        step = max(math.sqrt(crit) * se_i, 0.05)
        b_in, lr_in = b_hat, 0.0  # lr(b_hat) = 0 < crit
        for _ in range(80):
            b_out = b_in + direction * step
            if abs(b_out) > 25:
                return direction * math.inf
            lr_out = lr(b_out)
            if lr_out >= crit:
                return _bisect_lr(lr, crit, b_in, b_out,
                                  lr_inside=lr_in, lr_outside=lr_out)
            b_in, lr_in, step = b_out, lr_out, step * 1.6
        return direction * math.inf

    return find_bound(-1), find_bound(+1)


def fit_poisson(y, X, offset):
    """Poisson GLM (log link, offset) by direct MLE; Pearson dispersion."""
    def negll_grad(beta):
        eta = np.clip(offset + X @ beta, -700, 700)
        mu = np.exp(eta)
        ll = np.sum(y * eta - mu - special.gammaln(y + 1.0))
        return -ll, -(X.T @ (y - mu))
    pooled = math.log(max(y.sum(), 0.5) / np.exp(offset).sum())
    b0 = np.zeros(X.shape[1]); b0[0] = pooled
    res = optimize.minimize(negll_grad, b0, jac=True, method="L-BFGS-B",
                            bounds=[(-BETA_BOUND, BETA_BOUND)] * X.shape[1])
    beta = res.x
    mu = np.exp(np.clip(offset + X @ beta, -700, 700))
    # Fisher information X' diag(mu) X
    XtWX = X.T @ (X * mu[:, None])
    try:
        cov = np.linalg.inv(XtWX)
        se = np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        se = np.full(len(beta), np.nan)
    df = len(y) - X.shape[1]
    pearson = float(np.sum((y - mu) ** 2 / np.maximum(mu, 1e-12)))
    return {"beta": beta, "se": se, "loglik": -res.fun, "mu": mu,
            "pearson_chi2": pearson, "df_resid": df,
            "dispersion_phi": pearson / df if df > 0 else float("nan"),
            "converged": bool(res.success)}


def fit_nb_statsmodels(y, X, offset):
    """Cross-check with statsmodels NegativeBinomial (same NB2 likelihood).
    Returns None if statsmodels is not importable."""
    try:
        import statsmodels.api as sm
    except Exception:
        return None
    try:
        import warnings as _warnings
        model = sm.NegativeBinomial(y, X, offset=offset)
        with _warnings.catch_warnings(record=True) as caught:
            _warnings.simplefilter("always")
            res = model.fit(disp=0, maxiter=500)
        return {"beta": [float(v) for v in res.params[:-1]],
                "alpha": float(res.params[-1]),
                "loglik": float(res.llf),
                "se_beta": [_clean(v) for v in res.bse[:-1]],
                "warnings": [str(w.message) for w in caught]}
    except Exception as exc:  # convergence failure is itself informative
        return {"error": f"{type(exc).__name__}: {exc}"}


# --------------------------------------------------------------------------
# Count model wrapper (group contrast is beta[1])
# --------------------------------------------------------------------------
def _exp_clean(x):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return None
    if x > 700:
        return None  # +inf
    if x < -700:
        return 0.0
    return math.exp(x)


def _clean(x):
    """JSON-safe float: inf/nan -> None."""
    if x is None:
        return None
    x = float(x)
    return x if math.isfinite(x) else None


def fit_count_model(y, X, offset, group_indicator, label="",
                    cross_check=False):
    """NB2 model y ~ X + offset; contrast = beta[1] (GB vs GA).
    group_indicator: 0/1 array identifying the contrast group, for
    zero-count separation detection. Returns a JSON-safe dict."""
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    offset = np.asarray(offset, dtype=float)
    g = np.asarray(group_indicator)
    n, p = X.shape
    df_resid = n - p
    out = {"label": label, "n": int(n), "n_params_beta": int(p),
           "df_resid": int(df_resid),
           "total_events_ref": int(y[g == 0].sum()),
           "total_events_contrast": int(y[g == 1].sum()),
           "flags": []}
    if y.sum() == 0:
        out.update({"estimable": False, "rr_gb_vs_ga": None,
                    "ci95_gb_vs_ga": [None, None], "p_lrt": None,
                    "flags": ["no events in either group; RR undefined"]})
        return out
    separated = (y[g == 0].sum() == 0) or (y[g == 1].sum() == 0)
    if separated and p == 2:
        # Supremum likelihood: fit intercept+alpha on the non-zero group.
        keep = g == (1 if y[g == 0].sum() == 0 else 0)
        sub = _fit_nb_theta(y[keep], np.ones((keep.sum(), 1)), offset[keep])
        direction = -1 if y[g == 1].sum() == 0 else +1
        fit = {"beta": np.array([sub["beta"][0], direction * math.inf]),
               "alpha": sub["alpha"], "loglik": sub["loglik"],
               "converged": True, "theta": None}
        out["flags"].append("zero total events in one group: RR at boundary "
                            "(0 or inf); one-sided profile CI")
    else:
        fit = _fit_nb_theta(y, X, offset)
        if separated:
            out["flags"].append("zero total events in one group with "
                                "covariates: separation possible, interpret "
                                "with caution")
    beta, alpha = fit["beta"], fit["alpha"]
    b1 = beta[1]
    # LRT p for beta1 = 0 (warm-started from full fit when available)
    if fit.get("theta") is not None:
        null = _fit_nb_theta(y, X, offset, fixed_idx=1, fixed_val=0.0,
                             start=np.delete(fit["theta"], 1), quick=True)
        # guard against a poor warm-start optimum
        if null["loglik"] > fit["loglik"] + 1e-6:
            null = _fit_nb_theta(y, X, offset, fixed_idx=1, fixed_val=0.0)
    else:
        null = _fit_nb_theta(y, X, offset, fixed_idx=1, fixed_val=0.0)
    lr_stat = max(0.0, 2.0 * (fit["loglik"] - null["loglik"]))
    p_lrt = float(stats.chi2.sf(lr_stat, 1))
    # Wald SEs (comparison); computed once, also seeds profile search
    if fit.get("theta") is not None:
        se, _ = _numeric_hessian_se(y, X, offset, fit["theta"])
        se1 = float(se[1]) if np.isfinite(se[1]) else float("nan")
    else:
        se1 = float("nan")
    # profile CIs: chi2 crit (sensitivity) and F crit (primary, see docstring)
    lo_c, hi_c = _profile_ci(y, X, offset, fit, idx=1, se_i=se1)
    if df_resid > 0:
        crit_f = float(stats.f.ppf(0.95, 1, df_resid))
        lo, hi = _profile_ci(y, X, offset, fit, idx=1, se_i=se1, crit=crit_f)
        p_lrt_f = float(stats.f.sf(lr_stat, 1, df_resid))
    else:
        crit_f, lo, hi, p_lrt_f = None, lo_c, hi_c, p_lrt
    z = float(stats.norm.ppf(0.975))
    tcrit = float(stats.t.ppf(0.975, df_resid)) if df_resid > 0 else float("nan")
    # Poisson + quasi-Poisson comparison
    pois = fit_poisson(y, X, offset)
    phi = pois["dispersion_phi"]
    # NB vs Poisson LRT (alpha=0 is a boundary: mixture p = 0.5*chi2_1 sf)
    lr_nb_pois = max(0.0, 2.0 * (fit["loglik"] - pois["loglik"]))
    p_nb_vs_pois = 0.5 * float(stats.chi2.sf(lr_nb_pois, 1)) if lr_nb_pois > 0 else 1.0
    if alpha <= math.exp(LOG_ALPHA_BOUNDS[0]) * 1.01:
        out["flags"].append("alpha at lower boundary (~0): NB reduces to "
                            "Poisson; no detectable overdispersion")
    if alpha >= 4.9:
        out["flags"].append("alpha at upper bound (5): extreme overdispersion, "
                            "fit unreliable")
    if not fit["converged"]:
        out["flags"].append("NB optimiser did not report convergence")
    rr = math.exp(b1) if np.isfinite(b1) else (0.0 if b1 < 0 else math.inf)
    out.update({
        "estimable": True,
        "log_rr_gb_vs_ga": _clean(b1),
        "rr_gb_vs_ga": _clean(rr),
        "rr_gb_vs_ga_is_inf": bool(not math.isfinite(rr)),
        "ci95_gb_vs_ga": [_clean(math.exp(lo)) if lo > -700 else 0.0,
                          _clean(math.exp(hi)) if hi < 700 else None],
        "ci95_log_rr": [_clean(lo), _clean(hi)],
        "ci_method_primary": "profile likelihood (NB2), F-calibrated crit",
        "ci95_profile_chi2_gb_vs_ga": [
            _clean(math.exp(lo_c)) if lo_c > -700 else 0.0,
            _clean(math.exp(hi_c)) if hi_c < 700 else None],
        "profile_crit_F": crit_f,
        "p_lrt": p_lrt,
        "p_lrt_F": p_lrt_f,
        "lr_stat": lr_stat,
        "alpha_nb": alpha,
        "loglik_nb": fit["loglik"],
        "se_log_rr_wald": _clean(se1),
        "ci95_wald_z": [_clean(math.exp(b1 - z * se1)),
                        _clean(math.exp(b1 + z * se1))] if np.isfinite(se1)
                       and np.isfinite(b1) else [None, None],
        "p_wald_z": float(2 * stats.norm.sf(abs(b1 / se1)))
                    if np.isfinite(se1) and se1 > 0 and np.isfinite(b1) else None,
        "ci95_wald_t": [_clean(math.exp(b1 - tcrit * se1)),
                        _clean(math.exp(b1 + tcrit * se1))]
                       if np.isfinite(se1) and np.isfinite(b1)
                       and np.isfinite(tcrit) else [None, None],
        "poisson": {
            "rr_gb_vs_ga": _exp_clean(pois["beta"][1]),
            "se_log_rr": _clean(pois["se"][1]),
            "pearson_chi2": pois["pearson_chi2"],
            "df_resid": pois["df_resid"],
            "dispersion_phi": _clean(phi),
            "loglik": pois["loglik"],
            "quasi_poisson_ci95_t": [
                _exp_clean(pois["beta"][1]
                           - tcrit * pois["se"][1] * math.sqrt(max(phi, 0))),
                _exp_clean(pois["beta"][1]
                           + tcrit * pois["se"][1] * math.sqrt(max(phi, 0)))]
                if np.isfinite(phi) and np.isfinite(tcrit)
                and np.isfinite(pois["se"][1]) else [None, None],
        },
        "nb_vs_poisson": {"lr_stat": lr_nb_pois,
                          "p_boundary_mixture": p_nb_vs_pois},
        "beta": [_clean(v) for v in beta],
    })
    # reciprocal orientation (GA vs GB), exact from log scale
    out["rr_ga_vs_gb"] = _clean(math.exp(-b1)) if np.isfinite(b1) else (
        None if b1 < 0 else 0.0)
    out["ci95_ga_vs_gb"] = [
        _clean(math.exp(-hi)) if hi < 700 else 0.0,
        _clean(math.exp(-lo)) if lo > -700 else None]
    if cross_check:
        sm_fit = fit_nb_statsmodels(y, X, offset)
        if sm_fit is None:
            out["statsmodels_cross_check"] = {"available": False}
        elif "error" in sm_fit:
            out["statsmodels_cross_check"] = {"available": True,
                                              "error": sm_fit["error"]}
        else:
            out["statsmodels_cross_check"] = {
                "available": True,
                "beta": sm_fit["beta"], "alpha": sm_fit["alpha"],
                "loglik": sm_fit["loglik"],
                "abs_diff_log_rr_vs_scipy": _clean(
                    abs(sm_fit["beta"][1] - b1)) if np.isfinite(b1) else None,
                "abs_diff_loglik_vs_scipy": abs(sm_fit["loglik"]
                                                - fit["loglik"])}
    return out


# --------------------------------------------------------------------------
# Design matrices / covariate rule
# --------------------------------------------------------------------------
def _covariate_columns(rows, names):
    """Build covariate columns for `names`. Returns (cols, col_names, notes)
    or (None, None, reason) if a named covariate is absent/incomplete/
    constant. Continuous covariates centred/scaled; batch dummy-coded."""
    cols, col_names, notes = [], [], []
    for name in names:
        vals = [r.get(name) for r in rows]
        if any(v is None for v in vals):
            return None, None, f"{name} absent or incomplete"
        if name == "batch":
            levels = sorted(set(vals))
            if len(levels) < 2:
                return None, None, "batch has a single level"
            for lev in levels[1:]:
                cols.append(np.array([1.0 if v == lev else 0.0 for v in vals]))
                col_names.append(f"batch={lev}")
            notes.append(f"batch: {len(levels)} levels, reference {levels[0]}")
        else:
            v = np.asarray(vals, dtype=float)
            if np.std(v) == 0:
                return None, None, f"{name} is constant"
            cols.append((v - v.mean()) / v.std(ddof=1))
            col_names.append(f"{name} (per SD)")
    return cols, col_names, notes


def build_design(rows, groups, covariate_names):
    """X = [intercept, I(group==groups[1]), covariates...].
    Returns (X, col_names, notes) or (None, None, reason)."""
    g = np.array([1.0 if r["group"] == groups[1] else 0.0 for r in rows])
    cols = [np.ones(len(rows)), g]
    col_names = ["intercept", f"group={groups[1]} vs {groups[0]}"]
    notes = []
    if covariate_names:
        ccols, cnames, cnotes = _covariate_columns(rows, covariate_names)
        if ccols is None:
            return None, None, cnotes
        cols += ccols
        col_names += cnames
        notes += cnotes
    X = np.column_stack(cols)
    if np.linalg.matrix_rank(X) < X.shape[1]:
        return None, None, ("design matrix rank-deficient (covariate "
                            "confounded with group or collinear)")
    cond = np.linalg.cond(X)
    if cond > 1e6:
        return None, None, f"design matrix ill-conditioned (cond={cond:.2g})"
    return X, col_names, notes


def choose_primary_design(rows, groups, policy="prereg"):
    """Apply the pre-specified covariate rule (see module docstring).
    Returns dict with X, col_names, model_name, deviations, notes.
    The same design is used for scar (primary) and control (specificity)."""
    n = len(rows)
    deviations, notes = [], []
    present = {}
    for name in ("batch", "reads_per_cell", "pct_expr", "cell_cycle_score"):
        vals = [r.get(name) for r in rows]
        present[name] = all(v is not None for v in vals)
    if present["pct_expr"]:
        deviations.append(
            "pct_expr present but EXCLUDED from primary model: post-treatment "
            "knockdown-efficiency variable on the causal path "
            "(mediator/collider risk; conditioning biases group effect "
            "toward null). Fitted as labelled sensitivity only. "
            "Deviation from literal preregistration covariate list, "
            "pre-specified in primary_model.py before unblinding.")
        notes.append("pct_expr flagged: post-treatment / mediator / collider "
                     "risk -- sensitivity only, never primary")
    candidates = []
    if policy == "prereg":
        full = [c for c in ("batch", "reads_per_cell", "cell_cycle_score")
                if present[c]]
        if full:
            candidates.append((f"preregistration covariates ({', '.join(full)}; "
                               "pct_expr excluded, see deviation)", full))
    elif policy != "design":
        raise ValueError(f"unknown covariate policy {policy!r}")
    if present["batch"]:
        candidates.append(("batch-adjusted (design-based)", ["batch"]))
    for model_name, covs in candidates:
        X, col_names, info = build_design(rows, groups, covs)
        if X is None:
            deviations.append(f"covariate model '{model_name}' inestimable: "
                              f"{info}; falling back")
            continue
        df = n - X.shape[1]
        if df < 2:
            deviations.append(
                f"covariate model '{model_name}' has residual df={df} "
                f"(n={n}, params={X.shape[1]}); df<=1 is inestimable/"
                "overfit at this sample size; falling back")
            continue
        # batch-only fallback must be crossed: every batch has both groups
        if covs == ["batch"]:
            crossed = all(
                len(set(r["group"] for r in rows if r["batch"] == lev)) == 2
                for lev in set(r["batch"] for r in rows))
            if not crossed and policy == "design":
                deviations.append("batch not crossed with group; batch "
                                  "adjustment not design-based; falling back")
                continue
            notes.append(f"batch crossed with group: {crossed}")
        notes += info if isinstance(info, list) else []
        return {"X": X, "col_names": col_names, "model_name": model_name,
                "covariates": covs, "deviations": deviations, "notes": notes,
                "df_resid": df}
    X, col_names, _ = build_design(rows, groups, [])
    if candidates or (policy == "design"
                      and (present["reads_per_cell"]
                           or present["cell_cycle_score"])):
        deviations.append(
            "primary model is group-only (no covariate model estimable "
            "under the pre-specified rule at n=%d); deviation from literal "
            "preregistration covariate list logged" % n)
    elif not present["pct_expr"]:
        notes.append("no covariates supplied; group-only model as "
                     "preregistered (covariates absent, not a deviation)")
    return {"X": X, "col_names": col_names, "model_name": "group-only",
            "covariates": [], "deviations": deviations, "notes": notes,
            "df_resid": n - 2}


# --------------------------------------------------------------------------
# Decision rule + multiple testing
# --------------------------------------------------------------------------
def decide(rr, ci_lo, ci_hi, control_ci_lo, control_ci_hi):
    """Preregistration decision rule, applied AFTER unblinding to
    RR = siMITD1 vs si-control with its 95% CI and the control-motif
    95% CI (same orientation). Returns CONFIRMED / REFUTED / INCONCLUSIVE.
      CONFIRMED:    rr <= 0.5, CI excludes 1 (ci_hi < 1),
                    control CI includes 1.
      REFUTED:      CI includes 1 and excludes <= 0.5 (ci_lo > 0.5).
      INCONCLUSIVE: anything else.
    ci_hi may be inf; ci_lo may be 0. Equality counts as inclusion."""
    for name, v in [("rr", rr), ("ci_lo", ci_lo), ("ci_hi", ci_hi),
                    ("control_ci_lo", control_ci_lo),
                    ("control_ci_hi", control_ci_hi)]:
        if v is None or (isinstance(v, float) and math.isnan(v)):
            raise ValueError(f"decide: {name} is missing/NaN")
    if ci_lo > ci_hi or control_ci_lo > control_ci_hi:
        raise ValueError("decide: CI lower bound exceeds upper bound")
    ci_excludes_1_below = ci_hi < 1.0
    ci_includes_1 = ci_lo <= 1.0 <= ci_hi
    control_includes_1 = control_ci_lo <= 1.0 <= control_ci_hi
    if rr <= 0.5 and ci_excludes_1_below and control_includes_1:
        return "CONFIRMED"
    if ci_includes_1 and ci_lo > 0.5:
        return "REFUTED"
    return "INCONCLUSIVE"


def benjamini_hochberg(pvals):
    """BH q-values, same order as input; None passes through as None."""
    idx = [i for i, p in enumerate(pvals) if p is not None]
    q = [None] * len(pvals)
    m = len(idx)
    if m == 0:
        return q
    order = sorted(idx, key=lambda i: pvals[i])
    running = 1.0
    for rank_from_end, i in enumerate(reversed(order)):
        rank = m - rank_from_end
        running = min(running, pvals[i] * m / rank)
        q[i] = min(1.0, running)
    return q


# --------------------------------------------------------------------------
# Event-table sensitivities
# --------------------------------------------------------------------------
def load_event_table(path):
    """Per-sample event TSV -> list of {gene, del_len, class}."""
    with open(path, newline="") as fh:
        raw = list(csv.DictReader(fh, delimiter="\t"))
    events = []
    for r in raw:
        gene = next((r[k] for k in ("gene", "gene_id", "symbol")
                     if r.get(k)), None)
        dl = next((r[k] for k in ("del_len", "deletion_length", "del_length",
                                  "length") if r.get(k) not in (None, "")), None)
        cls = next((r[k] for k in ("class", "motif_class", "category")
                    if r.get(k)), None)
        if gene is None or dl is None or cls is None:
            raise ValueError(f"{path}: event rows need gene, del_len, class "
                             f"columns; got {list(r.keys())}")
        cls = str(cls).strip().lower().replace("-only", "").replace("_only", "")
        events.append({"gene": str(gene).strip(), "del_len": float(dl),
                       "class": cls})
    return events


def event_sensitivities(rows, groups, base_dir, offset, g_ind):
    """del>=20 / del>=50 scar counts and scar excluding top recurrent gene,
    from optional per-sample event TSVs. Group-only design (sensitivities)."""
    if any(r.get("event_tsv") is None for r in rows):
        return {"available": False,
                "reason": "event_tsv not supplied for every sample; "
                          "deletion-length / top-gene sensitivities skipped"}
    per_sample = []
    for r in rows:
        path = r["event_tsv"]
        if not os.path.isabs(path):
            path = os.path.join(base_dir, path)
        per_sample.append(load_event_table(path))
    X0, _, _ = build_design(rows, groups, [])
    out = {"available": True, "models": {}, "notes": []}
    # consistency check vs summary scar counts
    for r, evs in zip(rows, per_sample):
        n_scar = sum(e["class"] == "scar" for e in evs)
        if n_scar != r["scar_events"]:
            out["notes"].append(
                f"{r['code']}: event table has {n_scar} scar events but "
                f"summary says {r['scar_events']} (del>=5 filter or class "
                "definition may differ; sensitivities use event table as-is)")
    for thresh in (20, 50):
        y = [sum(e["class"] == "scar" and e["del_len"] >= thresh for e in evs)
             for evs in per_sample]
        out["models"][f"scar_del>={thresh}"] = fit_count_model(
            y, X0, offset, g_ind, label=f"scar del>={thresh} (sensitivity)")
        out["models"][f"scar_del>={thresh}"]["counts"] = y
    # top recurrent scar gene, pooled blinded across all samples
    from collections import Counter
    pooled = Counter(e["gene"] for evs in per_sample for e in evs
                     if e["class"] == "scar")
    if pooled:
        top_count = max(pooled.values())
        top_genes = sorted(g for g, c in pooled.items() if c == top_count)
        top_gene = top_genes[0]
        out["top_scar_gene"] = {"gene": top_gene, "pooled_scar_events": top_count,
                                "tied_genes": top_genes,
                                "per_sample_scar_events_in_gene": [
                                    sum(e["class"] == "scar"
                                        and e["gene"] == top_gene for e in evs)
                                    for evs in per_sample]}
        if len(top_genes) > 1:
            out["notes"].append(f"top scar gene tie among {top_genes}; "
                                f"excluding {top_gene} (alphabetical first, "
                                "pre-specified tie-break)")
        y = [sum(e["class"] == "scar" and e["gene"] != top_gene for e in evs)
             for evs in per_sample]
        key = f"scar_excluding_top_gene_{top_gene}"
        out["models"][key] = fit_count_model(
            y, X0, offset, g_ind,
            label=f"scar excluding top recurrent gene {top_gene} (sensitivity)")
        out["models"][key]["counts"] = y
    return out


# --------------------------------------------------------------------------
# Full blinded analysis
# --------------------------------------------------------------------------
def analyse(rows, warnings, base_dir=".", policy="prereg", cross_check=True):
    groups = sorted(set(r["group"] for r in rows))
    mapped = np.array([r["mapped_primary_mapq20"] for r in rows], dtype=float)
    offset = np.log(mapped)
    g_ind = np.array([1 if r["group"] == groups[1] else 0 for r in rows])
    design = choose_primary_design(rows, groups, policy=policy)
    X = design["X"]
    X0, _, _ = build_design(rows, groups, [])

    def counts(field):
        return [r[field] for r in rows]

    # per-replicate rates
    rates = []
    for r in rows:
        m = r["mapped_primary_mapq20"] / 1e6
        entry = {"code": r["code"], "group": r["group"],
                 "mapped_primary_mapq20": int(r["mapped_primary_mapq20"])}
        for cls in ("scar", "control", "both", "other"):
            entry[f"{cls}_events"] = r[f"{cls}_events"]
            entry[f"{cls}_per_M"] = r[f"{cls}_events"] / m
            u = r[f"{cls}_unique_sites"]
            entry[f"{cls}_unique_sites"] = u
            entry[f"{cls}_unique_per_M"] = (u / m) if u is not None else None
        entry["scar_minus_control_per_M"] = (r["scar_events"]
                                             - r["control_events"]) / m
        entry["mitd1_reads"] = r["mitd1_reads"]
        entry["mitd1_per_M"] = (r["mitd1_reads"] / m
                                if r["mitd1_reads"] is not None else None)
        rates.append(entry)

    models = {}
    models["scar_primary"] = fit_count_model(
        counts("scar_events"), X, offset, g_ind,
        label="PRIMARY scar-only (del>=5)", cross_check=cross_check)
    models["control_specificity"] = fit_count_model(
        counts("control_events"), X, offset, g_ind,
        label="SPECIFICITY control-only (del>=5)", cross_check=cross_check)
    models["both_descriptive"] = fit_count_model(
        counts("both_events"), X, offset, g_ind, label="both (descriptive)")
    models["other_descriptive"] = fit_count_model(
        counts("other_events"), X, offset, g_ind, label="other (descriptive)")
    # group-only sensitivity for primary + control (always)
    models["scar_group_only"] = fit_count_model(
        counts("scar_events"), X0, offset, g_ind,
        label="scar group-only (sensitivity)")
    models["control_group_only"] = fit_count_model(
        counts("control_events"), X0, offset, g_ind,
        label="control group-only (sensitivity)")
    # unique-site sensitivities
    for cls in ("scar", "control"):
        if all(r[f"{cls}_unique_sites"] is not None for r in rows):
            models[f"{cls}_unique_sites"] = fit_count_model(
                counts(f"{cls}_unique_sites"), X0, offset, g_ind,
                label=f"{cls} unique sites (sensitivity)")
    # MITD1 knockdown QC
    if all(r["mitd1_reads"] is not None for r in rows):
        models["mitd1_qc"] = fit_count_model(
            counts("mitd1_reads"), X0, offset, g_ind,
            label="MITD1 reads (knockdown QC, descriptive)")
    # single-covariate sensitivities (incl. pct_expr, flagged)
    cov_sens = {}
    for cov in ("batch", "reads_per_cell", "pct_expr", "cell_cycle_score"):
        if all(r.get(cov) is not None for r in rows):
            Xc, cnames, info = build_design(rows, groups, [cov])
            if Xc is None:
                cov_sens[cov] = {"estimable": False, "reason": info}
            elif len(rows) - Xc.shape[1] < 2:
                cov_sens[cov] = {"estimable": False,
                                 "reason": f"residual df="
                                           f"{len(rows) - Xc.shape[1]} < 2"}
            else:
                m = fit_count_model(counts("scar_events"), Xc, offset, g_ind,
                                    label=f"scar + {cov} (sensitivity)")
                if cov == "pct_expr":
                    m["flags"].append(
                        "pct_expr is post-treatment (knockdown efficiency): "
                        "mediator/collider risk; this adjusted estimate is "
                        "NOT a valid primary causal estimate")
                cov_sens[cov] = m
    # scar-minus-control excess, descriptive
    excess = {}
    for gname in groups:
        vals = [e["scar_minus_control_per_M"] for e in rates
                if e["group"] == gname]
        excess[gname] = {"per_replicate_per_M": vals,
                         "mean_per_M": float(np.mean(vals)),
                         "sd_per_M": float(np.std(vals, ddof=1))
                         if len(vals) > 1 else None}
    excess["difference_gb_minus_ga_per_M"] = (
        excess[groups[1]]["mean_per_M"] - excess[groups[0]]["mean_per_M"])
    # BH over the secondary specificity family (control, both, other)
    fam = ["control_specificity", "both_descriptive", "other_descriptive"]
    qs = benjamini_hochberg([models[k]["p_lrt_F"] for k in fam])
    for k, q in zip(fam, qs):
        models[k]["q_bh_secondary_family"] = q
    # hypothetical decisions under each blinded orientation
    def orient(model, flip):
        rr = model["rr_ga_vs_gb"] if flip else model["rr_gb_vs_ga"]
        ci = model["ci95_ga_vs_gb"] if flip else model["ci95_gb_vs_ga"]
        rr = math.inf if rr is None else rr
        lo = 0.0 if ci[0] is None else ci[0]
        hi = math.inf if ci[1] is None else ci[1]
        return rr, lo, hi
    hypo = {}
    for name, flip in ((f"if {groups[1]} is siMITD1", False),
                       (f"if {groups[0]} is siMITD1", True)):
        rr, lo, hi = orient(models["scar_primary"], flip)
        _, clo, chi = orient(models["control_specificity"], flip)
        hypo[name] = decide(rr, lo, hi, clo, chi)
    hypo_group_only = {}
    for name, flip in ((f"if {groups[1]} is siMITD1", False),
                       (f"if {groups[0]} is siMITD1", True)):
        rr, lo, hi = orient(models["scar_group_only"], flip)
        _, clo, chi = orient(models["control_group_only"], flip)
        hypo_group_only[name] = decide(rr, lo, hi, clo, chi)
    ev = event_sensitivities(rows, groups, base_dir, offset, g_ind)
    return {
        "blinded": True, "groups": groups,
        "contrast": f"{groups[1]} vs {groups[0]} (reciprocal also reported)",
        "n_samples": len(rows),
        "input_warnings": warnings,
        "primary_design": {"model_name": design["model_name"],
                           "covariates": design["covariates"],
                           "columns": design["col_names"],
                           "df_resid": design["df_resid"],
                           "covariate_policy": policy,
                           "deviations": design["deviations"],
                           "notes": design["notes"]},
        "per_replicate_rates": rates,
        "models": models,
        "single_covariate_sensitivities_scar": cov_sens,
        "scar_minus_control_excess": excess,
        "event_sensitivities": ev,
        "hypothetical_decisions_blinded": hypo,
        "hypothetical_decisions_group_only_sensitivity": hypo_group_only,
        "decision_rule": "CONFIRMED: RR(siMITD1 vs si-control)<=0.5, 95% CI "
                         "excludes 1, control CI includes 1. REFUTED: CI "
                         "includes 1 and excludes <=0.5. Else INCONCLUSIVE. "
                         "Apply only after unblinding.",
        "alpha_level": ALPHA_LEVEL,
    }


def _fmt(x, digits=3, none_label="-"):
    if x is None:
        return none_label
    if isinstance(x, float) and not math.isfinite(x):
        return "inf"
    return f"{x:.{digits}g}"


def _model_line(m):
    ci = m["ci95_gb_vs_ga"]
    return (f"| {m['label']} | {_fmt(m['rr_gb_vs_ga'], none_label='inf')} | "
            f"{_fmt(ci[0], none_label='0')}--{_fmt(ci[1], none_label='inf')} | "
            f"{_fmt(m['rr_ga_vs_gb'], none_label='inf')} | "
            f"{_fmt(m.get('p_lrt_F', m['p_lrt']))} | {_fmt(m.get('alpha_nb'))} | "
            f"{_fmt(m['poisson']['dispersion_phi'])} |")


def render_report(res):
    g = res["groups"]
    lines = []
    lines.append("# Phase 1 primary model -- blinded results")
    lines.append("")
    lines.append(f"Groups (blinded): {g[0]} vs {g[1]}; n={res['n_samples']}. "
                 f"Contrast RR is {g[1]} vs {g[0]}; reciprocal also shown. "
                 "Two-sided alpha=0.05; NB2 model, log-mapped offset, "
                 "F-calibrated profile-likelihood 95% CI, F-calibrated LRT p "
                 "(chi2 versions in results.json).")
    lines.append("")
    d = res["primary_design"]
    lines.append(f"Primary design: **{d['model_name']}** "
                 f"(columns: {', '.join(d['columns'])}; residual df="
                 f"{d['df_resid']}; covariate policy={d['covariate_policy']}).")
    for dev in d["deviations"]:
        lines.append(f"- DEVIATION LOGGED: {dev}")
    for note in d["notes"]:
        lines.append(f"- Note: {note}")
    for w in res["input_warnings"]:
        lines.append(f"- Input warning: {w}")
    lines.append("")
    lines.append("## Per-replicate rates (per million MAPQ>=20 mapped reads)")
    lines.append("")
    lines.append("| code | group | mapped | scar ev | scar/M | control/M | "
                 "both/M | other/M | scar uniq/M | excess/M | MITD1/M |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for e in res["per_replicate_rates"]:
        lines.append(
            f"| {e['code']} | {e['group']} | {e['mapped_primary_mapq20']:,} | "
            f"{e['scar_events']} | {e['scar_per_M']:.2f} | "
            f"{e['control_per_M']:.2f} | {e['both_per_M']:.2f} | "
            f"{e['other_per_M']:.2f} | {_fmt(e['scar_unique_per_M'], 4)} | "
            f"{e['scar_minus_control_per_M']:.2f} | {_fmt(e['mitd1_per_M'], 4)} |")
    lines.append("")
    lines.append(f"## Models (RR {g[1]} vs {g[0]} and reciprocal)")
    lines.append("")
    lines.append(f"| model | RR {g[1]}/{g[0]} | 95% CI (profile) | "
                 f"RR {g[0]}/{g[1]} | p (LRT) | alpha_NB | Poisson phi |")
    lines.append("|---|---|---|---|---|---|---|")
    for m in res["models"].values():
        if m.get("estimable", True):
            lines.append(_model_line(m))
        else:
            lines.append(f"| {m['label']} | not estimable: "
                         f"{'; '.join(m['flags'])} | | | | | |")
    ev = res["event_sensitivities"]
    if ev.get("available"):
        for m in ev["models"].values():
            if m.get("estimable", True):
                lines.append(_model_line(m))
        if "top_scar_gene" in ev:
            t = ev["top_scar_gene"]
            lines.append("")
            lines.append(f"Top recurrent scar gene (pooled blinded): "
                         f"{t['gene']} ({t['pooled_scar_events']} scar events; "
                         f"per-sample {t['per_sample_scar_events_in_gene']}).")
    else:
        lines.append("")
        lines.append(f"Event-table sensitivities: {ev.get('reason')}")
    for m in list(res["models"].values()):
        for flag in m.get("flags", []):
            lines.append(f"- Flag [{m['label']}]: {flag}")
    if res["single_covariate_sensitivities_scar"]:
        lines.append("")
        lines.append("## Single-covariate sensitivities (scar)")
        lines.append("")
        for cov, m in res["single_covariate_sensitivities_scar"].items():
            if m.get("estimable", True) and "rr_gb_vs_ga" in m:
                lines.append(_model_line(m))
                for flag in m.get("flags", []):
                    lines.append(f"- Flag [{cov}]: {flag}")
            else:
                lines.append(f"- {cov}: not estimable ({m.get('reason')})")
    ex = res["scar_minus_control_excess"]
    lines.append("")
    lines.append("## Scar-minus-control excess (descriptive, per M)")
    lines.append("")
    for gname in g:
        lines.append(f"- {gname}: mean {ex[gname]['mean_per_M']:.2f}/M "
                     f"(per-replicate "
                     f"{[round(v, 2) for v in ex[gname]['per_replicate_per_M']]})")
    lines.append(f"- Difference {g[1]}-{g[0]}: "
                 f"{ex['difference_gb_minus_ga_per_M']:.2f}/M")
    lines.append("")
    lines.append("## Decision (blinded -- hypothetical orientations only)")
    lines.append("")
    lines.append(res["decision_rule"])
    for k, v in res["hypothetical_decisions_blinded"].items():
        lines.append(f"- {k}: **{v}** (primary design)")
    for k, v in res.get("hypothetical_decisions_group_only_sensitivity",
                        {}).items():
        lines.append(f"- {k}: **{v}** (group-only sensitivity)")
    lines.append("")
    lines.append("Secondary specificity family (control/both/other) BH "
                 "q-values are in results.json. Primary test is single, "
                 "unadjusted, per preregistration.")
    return "\n".join(lines) + "\n"


# --------------------------------------------------------------------------
# Synthetic-data validation (dummy data only; no Phase 1 data)
# --------------------------------------------------------------------------
def simulate_counts(rng, rr, alpha, base_rate_per_m=40.0, mapped=10e6,
                    n_per_group=3, mapped_jitter=0.15):
    """NB counts, GA rate=base, GB rate=base*rr. Returns y, X, offset, g."""
    g = np.array([0] * n_per_group + [1] * n_per_group)
    mapped_i = mapped * np.exp(rng.normal(0, mapped_jitter, size=2 * n_per_group))
    mu = base_rate_per_m * mapped_i / 1e6 * np.where(g == 1, rr, 1.0)
    if alpha > 0:
        lam = rng.gamma(shape=1.0 / alpha, scale=alpha * mu)
        y = rng.poisson(lam)
    else:
        y = rng.poisson(mu)
    X = np.column_stack([np.ones(len(g)), g.astype(float)])
    return y.astype(float), X, np.log(mapped_i), g


def _ci_contains(ci, value):
    lo = 0.0 if ci[0] is None else ci[0]
    hi = math.inf if ci[1] is None else ci[1]
    return lo <= value <= hi


def _summarise_fits(fits, true_rr):
    """Coverage / bias / power summary over fit_count_model dicts."""
    ok = [f for f in fits if f.get("estimable")]
    log_rr = np.array([f["log_rr_gb_vs_ga"] for f in ok
                       if f["log_rr_gb_vs_ga"] is not None])
    def cov(key):
        return float(np.mean([_ci_contains(f[key], true_rr) for f in ok])) \
            if ok else None
    widths = []
    for f in ok:
        lo, hi = f["ci95_log_rr"]
        if lo is not None and hi is not None:
            widths.append(hi - lo)
    return {
        "n_sims": len(fits), "n_estimable": len(ok),
        "bias_log_rr": float(np.mean(log_rr) - math.log(true_rr))
                       if len(log_rr) else None,
        "median_rr": float(np.median(np.exp(log_rr))) if len(log_rr) else None,
        "rmse_log_rr": float(np.sqrt(np.mean((log_rr - math.log(true_rr)) ** 2)))
                       if len(log_rr) else None,
        "coverage_profile95_Fcrit_primary": cov("ci95_gb_vs_ga"),
        "coverage_profile95_chi2": cov("ci95_profile_chi2_gb_vs_ga")
        if ok and "ci95_profile_chi2_gb_vs_ga" in ok[0] else None,
        "coverage_wald_z95": cov("ci95_wald_z"),
        "coverage_wald_t95": cov("ci95_wald_t"),
        "coverage_quasi_poisson_t95": float(np.mean(
            [_ci_contains(f["poisson"]["quasi_poisson_ci95_t"], true_rr)
             for f in ok])) if ok else None,
        "reject_rate_lrt_chi2_0.05": float(np.mean([f["p_lrt"] < 0.05 for f in ok]))
                                if ok else None,
        "reject_rate_lrt_F_0.05": float(np.mean(
            [f.get("p_lrt_F", f["p_lrt"]) < 0.05 for f in ok])) if ok else None,
        "reject_rate_profile_excl_1": float(np.mean(
            [not _ci_contains(f["ci95_gb_vs_ga"], 1.0) for f in ok]))
            if ok else None,
        "median_profile_width_log": float(np.median(widths)) if widths else None,
        "median_alpha_hat": float(np.median([f["alpha_nb"] for f in ok]))
                            if ok else None,
        "median_poisson_phi": float(np.median(
            [f["poisson"]["dispersion_phi"] for f in ok
             if f["poisson"]["dispersion_phi"] is not None])) if ok else None,
        "frac_alpha_at_lower_boundary": float(np.mean(
            [any("lower boundary" in fl for fl in f["flags"]) for f in ok]))
            if ok else None,
    }


def run_validation(sims=500, seed=20261221, checkpoint_path=None):
    def checkpoint(stage):
        print(f"[validation] {stage}", flush=True)
        if checkpoint_path:
            with open(checkpoint_path, "w") as fh:
                json.dump(out, fh, indent=2)
    rng = np.random.default_rng(seed)
    out = {"seed": seed, "sims_per_scenario": sims, "scenarios": {},
           "decision_operating_characteristics": {},
           "covariate_simulations": {}, "statsmodels_cross_check": {}}
    # main grid: base 40/M, mapped ~10M, 3 vs 3
    for rr in (0.35, 1.0):
        for alpha in (0.0, 0.02, 0.05, 0.1):
            fits = []
            for _ in range(sims):
                y, X, offset, g = simulate_counts(rng, rr, alpha)
                fits.append(fit_count_model(y, X, offset, g))
            key = f"RR={rr}, alpha={alpha}, base=40/M, mapped~10M"
            out["scenarios"][key] = _summarise_fits(fits, rr)
            checkpoint(f"done {key}")
    # decision operating characteristics at alpha=0.05 (control RR=1,
    # control base 38/M), scar RR 0.35 (should confirm) and 1.0 / 0.8
    for rr in (0.35, 1.0, 0.8):
        decisions = []
        for _ in range(sims):
            y, X, offset, g = simulate_counts(rng, rr, 0.05)
            # control counts on the same mapped/offset as scar
            mu_c = 38.0 * np.exp(offset) / 1e6
            lam = rng.gamma(shape=20.0, scale=0.05 * mu_c)
            yc = rng.poisson(lam).astype(float)
            fs = fit_count_model(y, X, offset, g)
            fc = fit_count_model(yc, X, offset, g)
            def orient(f):
                rr_ = math.inf if f["rr_gb_vs_ga"] is None else f["rr_gb_vs_ga"]
                lo = 0.0 if f["ci95_gb_vs_ga"][0] is None else f["ci95_gb_vs_ga"][0]
                hi = math.inf if f["ci95_gb_vs_ga"][1] is None else f["ci95_gb_vs_ga"][1]
                return rr_, lo, hi
            s_rr, s_lo, s_hi = orient(fs)
            _, c_lo, c_hi = orient(fc)
            decisions.append(decide(s_rr, s_lo, s_hi, c_lo, c_hi))
        out["decision_operating_characteristics"][
            f"scar RR={rr}, control RR=1, alpha=0.05"] = {
                d: float(np.mean([x == d for x in decisions]))
                for d in ("CONFIRMED", "REFUTED", "INCONCLUSIVE")}
        checkpoint(f"done decision RR={rr}")
    # low / zero counts
    for base, rr in ((0.5, 0.35), (0.05, 0.35), (0.05, 1.0)):
        fits, zero_frac = [], []
        for _ in range(sims):
            y, X, offset, g = simulate_counts(rng, rr, 0.05,
                                              base_rate_per_m=base)
            zero_frac.append(float(np.mean(y == 0)))
            fits.append(fit_count_model(y, X, offset, g))
        s = _summarise_fits(fits, rr)
        s["mean_frac_zero_counts"] = float(np.mean(zero_frac))
        s["frac_boundary_rr"] = float(np.mean(
            [f["rr_gb_vs_ga"] in (0.0, None) for f in fits
             if f.get("estimable")])) if any(f.get("estimable") for f in fits) else None
        out["scenarios"][f"LOW base={base}/M, RR={rr}, alpha=0.05"] = s
        checkpoint(f"done LOW base={base} RR={rr}")
    # covariate simulations
    # (a) random continuous covariate, no true effect: cost of adjustment
    unadj, adj = [], []
    for _ in range(sims):
        y, X, offset, g = simulate_counts(rng, 0.35, 0.05)
        cov = rng.normal(size=len(g))
        cov = (cov - cov.mean()) / cov.std(ddof=1)
        unadj.append(fit_count_model(y, X, offset, g))
        adj.append(fit_count_model(y, np.column_stack([X, cov]), offset, g))
    out["covariate_simulations"]["random covariate, no effect, RR=0.35"] = {
        "unadjusted": _summarise_fits(unadj, 0.35),
        "adjusted": _summarise_fits(adj, 0.35)}
    checkpoint("done random-covariate sims")
    # (b) paired batch: 3 batches, each GA+GB, batch log-effect sd=0.3
    unadj, adj = [], []
    for _ in range(sims):
        g = np.array([0, 1, 0, 1, 0, 1])
        batch_eff = rng.normal(0, 0.3, size=3)
        mapped_i = 10e6 * np.exp(rng.normal(0, 0.15, size=6))
        mu = (40.0 * mapped_i / 1e6 * np.where(g == 1, 0.35, 1.0)
              * np.exp(np.repeat(batch_eff, 2)))
        lam = rng.gamma(shape=20.0, scale=0.05 * mu)
        y = rng.poisson(lam).astype(float)
        X = np.column_stack([np.ones(6), g.astype(float)])
        Xb = np.column_stack([X, (np.arange(6) // 2 == 1).astype(float),
                              (np.arange(6) // 2 == 2).astype(float)])
        unadj.append(fit_count_model(y, X, np.log(mapped_i), g))
        adj.append(fit_count_model(y, Xb, np.log(mapped_i), g))
    out["covariate_simulations"]["paired batch effect sd=0.3, RR=0.35"] = {
        "unadjusted": _summarise_fits(unadj, 0.35),
        "batch_adjusted_df2": _summarise_fits(adj, 0.35)}
    checkpoint("done paired-batch sims")
    # (c) pct_expr mediator: scar depends on MITD1 remaining; adjusting
    # for observed pct_expr attenuates the group effect toward null
    unadj_rr, adj_rr = [], []
    for _ in range(sims):
        g = np.array([0, 0, 0, 1, 1, 1])
        remaining = np.where(g == 1, 0.25, 1.0) * np.exp(rng.normal(0, 0.15, 6))
        mapped_i = 10e6 * np.exp(rng.normal(0, 0.15, size=6))
        mu = 40.0 * mapped_i / 1e6 * remaining ** 0.76  # total RR ~0.35
        lam = rng.gamma(shape=20.0, scale=0.05 * mu)
        y = rng.poisson(lam).astype(float)
        pct = remaining * np.exp(rng.normal(0, 0.05, 6))  # observed pct_expr
        cov = (pct - pct.mean()) / pct.std(ddof=1)
        X = np.column_stack([np.ones(6), g.astype(float)])
        f0 = fit_count_model(y, X, np.log(mapped_i), g)
        f1 = fit_count_model(y, np.column_stack([X, cov]), np.log(mapped_i), g)
        if f0["log_rr_gb_vs_ga"] is not None:
            unadj_rr.append(f0["log_rr_gb_vs_ga"])
        if f1["log_rr_gb_vs_ga"] is not None:
            adj_rr.append(f1["log_rr_gb_vs_ga"])
    out["covariate_simulations"]["pct_expr mediator, total RR~0.35"] = {
        "median_log_rr_unadjusted": float(np.median(unadj_rr)),
        "median_rr_unadjusted": float(np.exp(np.median(unadj_rr))),
        "median_log_rr_pct_expr_adjusted": float(np.median(adj_rr)),
        "median_rr_pct_expr_adjusted": float(np.exp(np.median(adj_rr))),
        "note": "adjusting for the mediator attenuates RR toward 1; "
                "hence pct_expr is excluded from the primary model"}
    checkpoint("done mediator sims")
    # statsmodels cross-check on 20 fresh datasets
    diffs_b, diffs_ll, errors = [], [], 0
    available = fit_nb_statsmodels(*_sm_probe(rng)) is not None
    if available:
        for _ in range(20):
            y, X, offset, g = simulate_counts(rng, 0.35, 0.05)
            f = fit_count_model(y, X, offset, g, cross_check=True)
            cc = f.get("statsmodels_cross_check", {})
            if "error" in cc:
                errors += 1
            elif cc.get("abs_diff_log_rr_vs_scipy") is not None:
                diffs_b.append(cc["abs_diff_log_rr_vs_scipy"])
                diffs_ll.append(cc["abs_diff_loglik_vs_scipy"])
    out["statsmodels_cross_check"] = {
        "available": bool(available), "n_datasets": 20,
        "n_statsmodels_errors": errors,
        "max_abs_diff_log_rr": float(np.max(diffs_b)) if diffs_b else None,
        "max_abs_diff_loglik": float(np.max(diffs_ll)) if diffs_ll else None}
    return out


def _sm_probe(rng):
    y, X, offset, g = simulate_counts(rng, 0.35, 0.05)
    return y, X, offset


def render_validation_md(val):
    lines = ["# Primary model validation (synthetic dummy data only)", "",
             f"Seed {val['seed']}; {val['sims_per_scenario']} simulations per "
             "scenario; n=3 vs 3; mapped ~10M (lognormal jitter sd=0.15); "
             "NB2 counts (gamma-Poisson). No Phase 1 data used.", ""]
    lines.append("## Main + low-count scenarios")
    lines.append("")
    lines.append("| scenario | median RR | bias logRR | RMSE logRR | cov "
                 "profile | cov Wald-z | cov Wald-t | cov quasiPois-t | "
                 "reject LRT | med width log | med alpha_hat | med phi |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for key, s in val["scenarios"].items():
        def f(v, d=3):
            return "-" if v is None else f"{v:.{d}g}"
        lines.append(
            f"| {key} | {f(s['median_rr'])} | {f(s['bias_log_rr'])} | "
            f"{f(s['rmse_log_rr'])} | {f(s['coverage_profile95'])} | "
            f"{f(s['coverage_wald_z95'])} | {f(s['coverage_wald_t95'])} | "
            f"{f(s['coverage_quasi_poisson_t95'])} | "
            f"{f(s.get('reject_rate_lrt_F_0.05', s.get('reject_rate_lrt_0.05')))} | "
            f"{f(s['median_profile_width_log'])} | "
            f"{f(s['median_alpha_hat'])} | {f(s['median_poisson_phi'])} |")
        extra = []
        if "mean_frac_zero_counts" in s:
            extra.append(f"zero counts {s['mean_frac_zero_counts']:.2f}")
        if s.get("frac_boundary_rr") is not None:
            extra.append(f"boundary RR {s['frac_boundary_rr']:.3f}")
        extra.append(f"estimable {s['n_estimable']}/{s['n_sims']}")
        extra.append("alpha at lower boundary "
                     f"{s['frac_alpha_at_lower_boundary']:.2f}")
        lines.append(f"| _({'; '.join(extra)})_ |" + " |" * 11)
    lines.append("")
    lines.append("Reject rate = power when true RR=0.35, type-I error when "
                 "RR=1. Coverage is for the true RR at nominal 95%.")
    lines.append("")
    lines.append("## Decision-rule operating characteristics "
                 "(alpha=0.05, control RR=1)")
    lines.append("")
    lines.append("| scenario | CONFIRMED | REFUTED | INCONCLUSIVE |")
    lines.append("|---|---|---|---|")
    for key, d in val["decision_operating_characteristics"].items():
        lines.append(f"| {key} | {d['CONFIRMED']:.3f} | {d['REFUTED']:.3f} | "
                     f"{d['INCONCLUSIVE']:.3f} |")
    lines.append("")
    lines.append("## Covariate simulations")
    lines.append("")
    lines.append("```json")
    lines.append(json.dumps(val["covariate_simulations"], indent=2))
    lines.append("```")
    lines.append("")
    lines.append("## statsmodels cross-check")
    lines.append("")
    lines.append("```json")
    lines.append(json.dumps(val["statsmodels_cross_check"], indent=2))
    lines.append("```")
    return "\n".join(lines) + "\n"


# --------------------------------------------------------------------------
# Self-tests (unit tests; dummy data only)
# --------------------------------------------------------------------------
def run_self_tests():
    tests = []

    def check(name, cond, detail=""):
        tests.append({"name": name, "passed": bool(cond), "detail": detail})

    # decision rule: all branches and edges
    cases = [
        # (rr, lo, hi, clo, chi, expected)
        (0.35, 0.20, 0.60, 0.80, 1.20, "CONFIRMED"),
        (0.50, 0.30, 0.90, 0.90, 1.10, "CONFIRMED"),      # rr edge inclusive
        (0.35, 0.20, 0.60, 1.05, 1.40, "INCONCLUSIVE"),   # control not null
        (0.35, 0.20, 0.60, 0.60, 0.95, "INCONCLUSIVE"),   # control drops too
        (0.51, 0.30, 0.90, 0.80, 1.20, "INCONCLUSIVE"),   # rr > 0.5
        (0.35, 0.15, 1.00, 0.80, 1.20, "INCONCLUSIVE"),   # CI includes 1 (edge)
        (0.35, 0.15, 1.20, 0.80, 1.20, "INCONCLUSIVE"),   # CI wide
        (0.90, 0.60, 1.30, 0.80, 1.20, "REFUTED"),
        (1.00, 0.51, 1.90, 0.80, 1.20, "REFUTED"),
        (0.90, 0.50, 1.30, 0.80, 1.20, "INCONCLUSIVE"),   # lo=0.5 not excl <=0.5
        (0.90, 0.40, 1.30, 0.80, 1.20, "INCONCLUSIVE"),
        (1.80, 1.20, 2.70, 0.80, 1.20, "INCONCLUSIVE"),   # increase: not refuted
        (0.90, 0.60, 1.30, 1.10, 1.50, "REFUTED"),        # control irrelevant
        (0.00, 0.00, 0.40, 0.80, 1.20, "CONFIRMED"),      # boundary RR=0
        (0.35, 0.20, 0.60, 1.00, 1.30, "CONFIRMED"),      # control edge incl 1
    ]
    for rr, lo, hi, clo, chi, exp in cases:
        got = decide(rr, lo, hi, clo, chi)
        check(f"decide({rr},{lo},{hi},{clo},{chi})={exp}", got == exp,
              f"got {got}")
    try:
        decide(None, 0.2, 0.6, 0.8, 1.2)
        check("decide rejects None", False)
    except ValueError:
        check("decide rejects None", True)
    # BH known values
    q = benjamini_hochberg([0.01, 0.04, 0.03, None])
    check("BH q-values", q[3] is None and abs(q[0] - 0.03) < 1e-9
          and abs(q[1] - 0.04) < 1e-9 and abs(q[2] - 0.04) < 1e-9, str(q))
    # gradient check
    rng = np.random.default_rng(7)
    y, X, offset, g = simulate_counts(rng, 0.35, 0.05)
    theta = np.array([math.log(40e-6), -1.0, math.log(0.05)])
    f0, grad = _nb_negll_grad(theta, y, X, offset)
    num = []
    for i in range(3):
        e = np.zeros(3); e[i] = 1e-6
        fp, _ = _nb_negll_grad(theta + e, y, X, offset)
        fm, _ = _nb_negll_grad(theta - e, y, X, offset)
        num.append((fp - fm) / 2e-6)
    check("NB gradient vs finite difference",
          np.allclose(grad, num, rtol=1e-4, atol=1e-5),
          f"analytic {grad} numeric {num}")
    # Poisson closed form (group-only)
    pois = fit_poisson(y, X, offset)
    closed = math.log((y[g == 1].sum() / np.exp(offset[g == 1]).sum())
                      / (y[g == 0].sum() / np.exp(offset[g == 0]).sum()))
    check("Poisson beta1 closed form", abs(pois["beta"][1] - closed) < 1e-6,
          f"{pois['beta'][1]} vs {closed}")
    # large-n recovery of known RR and alpha
    y2, X2, off2, g2 = simulate_counts(rng, 0.35, 0.05, n_per_group=200)
    f2 = fit_count_model(y2, X2, off2, g2)
    check("large-n RR recovery (true 0.35)",
          abs(f2["rr_gb_vs_ga"] - 0.35) < 0.04, f"RR={f2['rr_gb_vs_ga']:.3f}")
    check("large-n alpha recovery (true 0.05)",
          abs(f2["alpha_nb"] - 0.05) < 0.02, f"alpha={f2['alpha_nb']:.3f}")
    check("large-n profile CI contains truth",
          _ci_contains(f2["ci95_gb_vs_ga"], 0.35), str(f2["ci95_gb_vs_ga"]))
    # zero-count behaviour
    off6 = np.log(np.full(6, 10e6))
    X6 = np.column_stack([np.ones(6), [0, 0, 0, 1, 1, 1.0]])
    g6 = np.array([0, 0, 0, 1, 1, 1])
    fz = fit_count_model([400, 380, 420, 0, 0, 0], X6, off6, g6)
    check("GB all zero: RR=0, finite upper CI <1",
          fz["rr_gb_vs_ga"] == 0.0 and fz["ci95_gb_vs_ga"][1] is not None
          and fz["ci95_gb_vs_ga"][1] < 1, str(fz["ci95_gb_vs_ga"]))
    fz2 = fit_count_model([0, 0, 0, 400, 380, 420], X6, off6, g6)
    check("GA all zero: RR inf, finite lower CI >1",
          fz2["rr_gb_vs_ga"] is None and fz2["ci95_gb_vs_ga"][0] > 1,
          str(fz2["ci95_gb_vs_ga"]))
    fz3 = fit_count_model([0] * 6, X6, off6, g6)
    check("both zero: not estimable", not fz3["estimable"])
    fz4 = fit_count_model([5, 3, 4, 0, 0, 0], X6, off6, g6)
    check("low counts GB zero: upper CI finite",
          fz4["ci95_gb_vs_ga"][1] is not None, str(fz4["ci95_gb_vs_ga"]))
    # covariate rule
    def dummy_rows(**extra):
        rows = []
        for i in range(6):
            r = {"code": f"S{i}", "group": "GA" if i < 3 else "GB",
                 "mapped_primary_mapq20": 10e6, "scar_events": 400,
                 "control_events": 380, "both_events": 100,
                 "other_events": 1000, "scar_unique_sites": None,
                 "control_unique_sites": None, "both_unique_sites": None,
                 "other_unique_sites": None, "mitd1_reads": None,
                 "batch": None, "reads_per_cell": None, "pct_expr": None,
                 "cell_cycle_score": None, "event_tsv": None}
            for k, v in extra.items():
                r[k] = v[i]
            rows.append(r)
        return rows
    d = choose_primary_design(dummy_rows(), ["GA", "GB"])
    check("no covariates -> group-only, no deviation",
          d["model_name"] == "group-only" and not d["deviations"])
    d = choose_primary_design(
        dummy_rows(pct_expr=[1.0, 0.9, 1.1, 0.25, 0.2, 0.3]), ["GA", "GB"])
    check("pct_expr only -> group-only primary + deviation logged",
          d["model_name"] == "group-only" and len(d["deviations"]) >= 1
          and "pct_expr" in d["deviations"][0])
    d = choose_primary_design(
        dummy_rows(batch=["b1", "b2", "b3", "b1", "b2", "b3"],
                   cell_cycle_score=[0.1, -0.2, 0.0, 0.2, 0.1, -0.1],
                   reads_per_cell=[100, 110, 90, 105, 95, 100]),
        ["GA", "GB"])
    check("full covariates df<=1 -> fallback (batch-adjusted df=2)",
          "batch" in d["model_name"] and d["df_resid"] == 2,
          d["model_name"])
    d = choose_primary_design(
        dummy_rows(batch=["b1", "b1", "b1", "b2", "b2", "b2"]), ["GA", "GB"])
    check("batch confounded with group -> group-only",
          d["model_name"] == "group-only", d["model_name"])
    d = choose_primary_design(
        dummy_rows(cell_cycle_score=[0.1, -0.2, 0.0, 0.2, 0.1, -0.1]),
        ["GA", "GB"])
    check("single covariate estimable (df=3) -> prereg model primary",
          d["df_resid"] == 3 and d["covariates"] == ["cell_cycle_score"],
          d["model_name"])
    d = choose_primary_design(
        dummy_rows(cell_cycle_score=[0.1, -0.2, 0.0, 0.2, 0.1, -0.1]),
        ["GA", "GB"], policy="design")
    check("design policy: cell-cycle sensitivity only -> group-only",
          d["model_name"] == "group-only")
    return tests


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Phase 1 MITD1 scar primary model (blinded GA/GB). "
                    "See module docstring for input format.")
    ap.add_argument("--input", help="per-sample summary TSV or JSON")
    ap.add_argument("--outdir", help="output directory")
    ap.add_argument("--covariate-policy", choices=["prereg", "design"],
                    default="prereg",
                    help="prereg (default): batch/reads_per_cell/cell_cycle "
                         "model primary if estimable (df>=2), pct_expr "
                         "never primary. design: only crossed batch.")
    ap.add_argument("--no-cross-check", action="store_true",
                    help="skip statsmodels cross-check even if available")
    ap.add_argument("--self-test", action="store_true",
                    help="run unit tests on dummy data and exit")
    ap.add_argument("--validate", action="store_true",
                    help="run synthetic validation simulations")
    ap.add_argument("--sims", type=int, default=500,
                    help="simulations per scenario for --validate")
    ap.add_argument("--seed", type=int, default=20261221)
    args = ap.parse_args(argv)
    if args.self_test:
        tests = run_self_tests()
        for t in tests:
            print(f"{'PASS' if t['passed'] else 'FAIL'}  {t['name']}"
                  + (f"  [{t['detail']}]" if t["detail"] else ""))
        n_fail = sum(not t["passed"] for t in tests)
        print(f"\n{len(tests) - n_fail}/{len(tests)} tests passed")
        return 1 if n_fail else 0
    if args.validate:
        if not args.outdir:
            ap.error("--validate needs --outdir")
        os.makedirs(args.outdir, exist_ok=True)
        val = run_validation(
            sims=args.sims, seed=args.seed,
            checkpoint_path=os.path.join(args.outdir, "validation.json"))
        with open(os.path.join(args.outdir, "validation.json"), "w") as fh:
            json.dump(val, fh, indent=2)
        with open(os.path.join(args.outdir, "validation.md"), "w") as fh:
            fh.write(render_validation_md(val))
        print(f"wrote {args.outdir}/validation.json and validation.md")
        return 0
    if not args.input or not args.outdir:
        ap.error("--input and --outdir are required (or --self-test / "
                 "--validate)")
    rows, warnings = load_summary(args.input)
    base_dir = os.path.dirname(os.path.abspath(args.input))
    res = analyse(rows, warnings, base_dir=base_dir,
                  policy=args.covariate_policy,
                  cross_check=not args.no_cross_check)
    os.makedirs(args.outdir, exist_ok=True)
    with open(os.path.join(args.outdir, "results.json"), "w") as fh:
        json.dump(res, fh, indent=2)
    with open(os.path.join(args.outdir, "report.md"), "w") as fh:
        fh.write(render_report(res))
    print(f"wrote {args.outdir}/results.json and report.md")
    print(f"primary design: {res['primary_design']['model_name']}")
    for k, v in res["hypothetical_decisions_blinded"].items():
        print(f"  {k}: {v}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
