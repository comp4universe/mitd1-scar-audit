# Independent statistical rerun — MITD1 scar study (Track B)

Date: 2026-12-22. Scope: recomputation from public-data aggregates and event
tables on disk only. No raw reads were reprocessed and no phase0/phase1 code
was imported. This is a statistical rerun of the reported numbers, not a
replication of the detector.

## Code and inputs

- Fresh code: `rerun_stats.py` (this directory). The NB2/Poisson log-offset
  model is implemented from scratch: Newton maximisation over beta at fixed
  dispersion alpha (score `X'(y-mu)/(1+alpha*mu)`, Hessian
  `-X'diag(mu(1+alpha*y)/(1+alpha*mu)^2)X`, step-halving), Brent search over
  log(alpha) in [-12, 0] after a coarse grid (alpha = exp(-12) = 6.14e-6 is
  the Poisson boundary), profile-likelihood CIs by Brent root-finding on
  `2(ll_max - ll_profile(b1)) = crit` with crit = F(1, df_resid) 95th
  percentile (F-calibrated, primary) and chi2(1) 95th percentile
  (secondary), LRT p-values under both calibrations. Counting intervals are
  log-method, SE = sqrt(1/e1 + 1/e0). Exact-Poisson power, Clopper-Pearson
  bounds, dilution/buried/hiding arithmetic and the MDRR root are likewise
  implemented here from scipy primitives. statsmodels is used only as an
  optional fixed-alpha GLM cross-check when importable (not importable in
  the system python used for the recorded run; the field is null in
  `rerun_results.json` and no number depends on it).
- Inputs: `../../phase0/results/{t24_aggregate,sim_validation,power}.json`,
  `../../phase0/results/{sim_truth,sim_filtered}.tsv`,
  `../../phase1/results/per_sample_unblinded.tsv`,
  `../../phase1/results/P{1..6}_primary_events.tsv`,
  `../../phase1/results/P{1..6}_mycoplasma.json`.
- Reported values were transcribed from `phase0/PHASE0_REPORT.md`,
  `phase1/PHASE1_REPORT.md`, `phase1/results/model_blinded/results.json`,
  `phase1/results/cell_cycle_sensitivity.json`,
  `preprint/final/main.tex`, `preprint/final/STATISTICAL_VERIFICATION.md`,
  `preprint/final/MANUSCRIPT_NUMBER_CHECKS.md` and
  `preprint/math-formal/PROOF_VERIFICATION.md`; the source of every
  comparison is named in `REPORTED_VS_RERUN.tsv`.
- Outputs: `REPORTED_VS_RERUN.tsv` (347 comparisons), `rerun_results.json`
  (every recomputed quantity), this report, and
  `../results/EVALUATION_ABLATION.md` + `../results/STATISTICAL_SUMMARY.md`.
- Run: `python3 rerun_stats.py` from this directory (numpy + scipy only).
  Wall time was minutes on the shared VM under heavy parallel load; the
  computation itself is small (12 NB fits with profile CIs, event-table
  recounts, exact-Poisson grids).

## Headline result

339 of 347 reported quantities match the rerun within the rounding implied
by their printed precision. The 8 exceptions are all last-digit or
rounding-boundary items (listed below); none changes any conclusion, and
the frozen decision-rule outcome is reproduced exactly:

- 786-O primary scar RR (siMITD1 vs si-control) = **1.0217**,
  F-calibrated 95% CI **[0.772, 1.353]**, chi2 profile CI [0.844, 1.238],
  p_LRT-F = 0.837, p_LRT-chi2 = 0.826. CI includes 1 and excludes <= 0.5
  under both calibrations => **REFUTED** by the frozen rule.
- T24 pooled knockdown scar RR vs NC = **0.375 [0.317, 0.444]**
  (291 vs 258 events, counting CI), control-motif pooled RR 0.887
  [0.755, 1.042], MITD1-reads pooled RR 0.253 [0.204, 0.314].
- Synthetic recount from `sim_truth.tsv` x `sim_filtered.tsv` (primary=1)
  reproduces every `sim_validation.json` count exactly, including the
  length-binned sensitivities.
- MDRR (786-O design, F, alpha=0) = **0.6726**, reported 0.673.

## What was recomputed

1. **T24**: scar/control/both/other rates per sample at del>=5/20/50,
   scar-minus-control excess, per-siRNA and pooled counting RRs vs NC
   (scar, control, other, both, MITD1 reads) with CIs, scar RRs vs BLANK,
   pooled del>=20 (RR 0.364 [0.297, 0.445]) and del>=50 (0.557
   [0.433, 0.715]) sensitivities, summed unique-site RR 0.352
   [0.288, 0.430] (unique sites summed over the three knockdowns, not
   deduplicated across samples; counting CI illustrative only), excess
   DiD -27.36/M, illustrative dispersion widening (alpha=0.02:
   [0.261, 0.538]; alpha=0.05: [0.220, 0.639]), mycoplasma mean 356.6/M
   from the reported per-sample integers (247/412/258/354/512; no
   per-sample mycoplasma source file exists for T24, so those five values
   are reported-only).
2. **786-O**: per-sample rates; event-table recount of class counts,
   del>=20/50 scar counts, unique sites keyed by (tx, L, R), RCN1 scar
   counts (pooled 57; per-sample P1..P6 = 10/9/4/14/8/12) and
   RCN1-excluded counts — all agree with the aggregates. NB models for
   scar (primary), control, both, other, scar/control unique sites,
   MITD1 QC, del>=20, del>=50, excl.-RCN1, and the exploratory
   cell-cycle-adjusted scar/control models (centred score covariate),
   each with F and chi2 profile CIs and both LRT p-values; BH q-values
   over the secondary family {control, both, other}; pooled counting
   RRs; scar-minus-control excess by group (siMITD1 mean -24.77/M,
   si-control -20.58/M, DiD -4.19/M); mycoplasma rates per sample
   (95.0-129.0/M mate-1, mean 105.3/M) recomputed from the
   `P*_mycoplasma.json` counts; replicate variability.
3. **Simulation**: full truth x detected recount (plain 0/20,000,
   chimera 0/1,000, scar-only 782/2,000 + 138 both, control-only
   791/2,000 + 109 both, other->scar 48 vs other->control 43),
   length-binned scar-only sensitivity 49.4/49.7/40.5/33.4/29.4%,
   sensitivity ratio 0.989 [0.915, 1.068], misclassification difference
   0.0025 [-0.0067, 0.0117].
4. **Power**: every entry of `phase0/results/power.json` (exact two-sided
   Poisson test, control mean known) and the 786-O MDRR roots
   (F: 0.6726/0.6348/0.5524/0.4492 at alpha = 0/0.005/0.02/0.05;
   chi2 alpha=0: 0.7420).
5. **Proposition numerics**: dilution rho(b) at b = 0/5/10/15 per M
   (0.375/0.307/0.223/0.115), 786-O rho(b) > 1 for shared b < 7.384/M,
   buried-component bound 1-(1-L)/f, group-specific hiding requirement
   b1-b0 >= 0.160 + 3.692f per M, control-motif rise +4.345/M,
   proportional-tracking threshold b0 >= 5.88/M (f <= 0.204), ratios of
   rate ratios (786-O 0.884, T24 0.423), Clopper-Pearson zero-event
   bounds (0/20,000: 149.8/M one-sided, 184.4/M two-sided; 0/1,000:
   2,991/M, 3,682/M), T24 widening CIs above.

## Mismatches beyond rounding (8 of 347)

All are last-digit; exact values from `REPORTED_VS_RERUN.tsv`:

| Quantity | Reported | Rerun | Assessment |
|---|---|---|---|
| T24 widened CI hi, alpha=0.05 (STATISTICAL_VERIFICATION sec.6) | 0.640 | 0.639269 | rounds to 0.639; final main.tex 0.639 is correct, STAT_VERIF stale |
| 786-O scar unique-sites chi2-CI lo | 0.740 (exact json 0.739554) | 0.739471 | profile-root tolerance, diff 8e-5 vs exact reported; crosses 3dp boundary |
| 786-O control unique-sites F-CI lo | 0.676 (exact json 0.676468) | 0.676612 | profile-root tolerance, diff 1.4e-4; crosses 3dp boundary |
| 786-O excess mean si-control/M (STAT_VERIF sec.8) | -20.59 | -20.5819 | rounds to -20.58; already fixed in final main.tex, STAT_VERIF stale |
| 786-O scar cell-cycle chi2-CI lo | 0.237 (exact json 0.237497) | 0.237542 | profile-root tolerance, diff 5e-5; crosses 3dp boundary |
| 786-O MDRR F alpha=0.005 (main.tex 2dp) | 0.64 | 0.634821 | rounds to 0.63 at 2dp (0.635 at 3dp); already flagged in STAT_VERIF sec.5 |
| Dilution T24 rho(b=15/M) (final main.tex) | 0.116 | 0.115444 | rounds to 0.115; PROOF_VERIFICATION 0.115 is correct, main.tex last digit wrong |
| Buried bound f=0.25 (PROOF_VERIFICATION) | 0.087 | 0.087636 | boundary-sensitive: exact reported L=0.771817 gives 0.087268 (->0.087), rerun L=0.771909 gives 0.087636 (->0.088), rounded 1-L=0.228 gives 0.088 as in main.tex; spread 7e-4, immaterial |

Notes on near-boundary agreement: profile-CI endpoints generally agree
with `model_blinded/results.json` to ~1e-4 in RR. At the reported primary
lower bound 0.771817 the rerun profile LR is 7.713 against the F critical
value 7.709, i.e. the original root tolerance was ~0.005 LR units
(~9e-5 in RR); the rerun root is 0.771909. Both round to 0.772 and the
verdict is unaffected. The buried-bound f=0.25 value inherits this
tolerance, hence the 0.087/0.088 spread above.

Two further observations, not counted as mismatches:

- `power.json` stores mu0 rounded to 1 dp but its scenario power/MDRR
  values are reproduced only at the unrounded mu0 (scenario 0 power
  0.606 at mu0=5.00175 vs 0.607 at mu0=5.0; scenario 4 power 0.850 at
  mu0=6.84 vs 0.851 at mu0=6.8). The rerun uses unrounded mu0 for
  scenarios and then matches every entry.
- `power.json` reports MDRR as null at mu0=5 (and scenario 0). Under the
  stated exact test a grid MDRR of 0.04 exists there (power 0.82 at
  RR=0.04, rejection region X=0); null therefore reflects an unstated
  convention (e.g. search floor RR>=0.1, at which power is only 0.61).
  At mu0=3 null is exact (no lower rejection region at alpha=0.05).

## Figures

Exact copies (byte-identical, sha256 verified, no redraw) in
`../figures/`:

| File | Source | sha256 (first 16) |
|---|---|---|
| fig1_rates.pdf | preprint/figures/ | 3d55f48d65639b82 |
| fig1_rates.tex | preprint/figures/ | c97265c531a35629 |
| fig2_forest.pdf | preprint/figures/ | e6796fafd698c2bc |
| fig2_forest.tex | preprint/figures/ | 73500627ff2a97d3 |
| fig_public_data.pdf | preprint/final/figures/ | 2cdbce9570a2179e |
| fig_public_data.tsv | preprint/final/figures/ | c75d0b6d4e19f744 |
| make_fig_public_data.py | preprint/final/figures/ | 9b51ca4392c0d6d9 |

## Limitations of this rerun

Aggregates/event tables only: detector behaviour, alignment, subsampling
and blinding are taken as given. T24 mycoplasma per-sample values and the
conjecture-page external numbers have no source file on disk and were not
verified. NB alpha is at the exp(-12) boundary for most endpoints, so
alpha itself is a boundary marker, not an estimate. F calibration is a
predeclared heuristic; this rerun reproduces its arithmetic, not its
coverage.
