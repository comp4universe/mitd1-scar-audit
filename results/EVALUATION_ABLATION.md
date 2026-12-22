# Evaluation and ablation — MITD1 scar detector and endpoints

All numbers recomputed by `../rerun/rerun_stats.py` from aggregates/event
tables on disk (see `../rerun/RERUN_REPORT.md` for method and the
reported-vs-rerun comparison, 339/347 within rounding). Rates are per
million MAPQ>=20 mapped reads unless stated. 786-O contrast is siMITD1
(GB, n=3) vs si-control (GA, n=3); CIs are NB F-calibrated profile 95%
unless stated. T24 CIs are counting-only (n=1 per condition).

## 1. Synthetic validation (recount: sim_truth x sim_filtered, primary=1)

| Truth class | n | scar-only | control-only | both | other | no event |
|---|---|---|---|---|---|---|
| plain | 20,000 | 0 | 0 | 0 | 0 | 20,000 |
| scar deletion | 2,000 | 782 | 0 | 138 | 2 | 1,078 |
| control deletion | 2,000 | 0 | 791 | 109 | 5 | 1,095 |
| other-motif deletion | 2,000 | 48 | 43 | 10 | 1,011 | 888 |
| chimera | 1,000 | 0 | 0 | 0 | 0 | 1,000 |

- Scar-only sensitivity 39.1% (46.0% including "both"); control-only
  39.6% (45.0% including "both"). Sensitivity ratio scar/control
  0.989, 95% CI [0.915, 1.068] — no detectable motif bias in simulation.
- Misclassification asymmetry: other->scar 48 vs other->control 43 per
  2,000; difference 0.0025, 95% CI [-0.0067, 0.0117].
- False positives: 0/20,000 plain, 0/1,000 chimeras. Exact
  Clopper-Pearson 95% upper bounds are nevertheless weak in absolute
  terms: 149.8/M one-sided (184.4/M two-sided) for plain reads,
  2,991/M (3,682/M) for chimeras — far above the measured 786-O scar
  rate (~7.5/M). Comparative inference rests on background cancellation
  and the control motif, not on absolute FPR smallness.

Length-binned scar-only sensitivity (truth deletion length):

| Deletion length | n | scar-only | sensitivity |
|---|---|---|---|
| 10-20 nt | 332 | 164 | 49.4% |
| 20-50 nt | 372 | 185 | 49.7% |
| 50-100 nt | 301 | 122 | 40.5% |
| 100-300 nt | 467 | 156 | 33.4% |
| 300-1001 nt | 528 | 155 | 29.4% |

## 2. Control motif (specificity)

| Dataset | Scar RR | Control-motif RR | Reading |
|---|---|---|---|
| T24 pooled KD vs NC | 0.375 [0.317, 0.444] | 0.887 [0.755, 1.042] | scar drop is motif-specific in direction |
| 786-O siMITD1 vs si-control | 1.022 [0.772, 1.353] | 1.155 [0.941, 1.419] | control trends up, opposite to scar hypothesis |

786-O control detail: F-CI [0.941, 1.419] includes 1 (p_LRT-F = 0.090,
BH q = 0.184); chi2 profile CI [1.024, 1.304] excludes 1
(p_LRT-chi2 = 0.026). "Control null" is therefore calibration-dependent
and must be phrased as null under the adopted F calibration. Pooled
control-motif rates 32.31/M (siMITD1) vs 27.97/M (si-control), rise
+4.34/M. Scar-minus-control excess is negative in both 786-O groups
(siMITD1 mean -24.77/M, SD 2.77; si-control -20.58/M, SD 0.93;
DiD -4.19/M), i.e. no scar-motif excess over complement background in
786-O, unlike T24 NC (+10.69/M; pooled KD -16.66/M; DiD -27.36/M).
Level exchangeability of the motifs is empirically false in 786-O; the
control motif is a check on change, not an unbiased background level.

## 3. Both / other classes

| Dataset | both RR | other RR |
|---|---|---|
| T24 pooled KD vs NC (counting) | 0.631 [0.481, 0.829] (150 vs 79 ev) | 0.910 [0.832, 0.996] (1,757 vs 642 ev) |
| 786-O (NB, F-CI) | 1.171 [0.736, 1.865], p_F 0.280, q 0.280 | 1.057 [0.967, 1.156], p_F 0.122, q 0.184 |

T24 both/other drops are nominal, exploratory, counting-only (no
multiplicity control in Phase 0). In 786-O neither class drops; other
chi2 CI [1.000, 1.117] (p = 0.051) vs F-CI above is the same
calibration sensitivity as the control motif.

## 4. Deletion-length thresholds

786-O scar (NB, F-CI; counts recounted from primary event tables):

| Threshold | Events siMITD1 vs control | RR [95% CI] | p_F |
|---|---|---|---|
| del>=5 (primary) | 212 vs 207 | 1.022 [0.772, 1.353] | 0.837 |
| del>=20 | 96 vs 106 | 0.903 [0.582, 1.400] | 0.511 |
| del>=50 | 83 vs 83 | 0.998 [0.534, 1.861] | 0.988 |

T24 pooled KD vs NC scar (counting):

| Threshold | Events KD vs NC | RR [95% CI] |
|---|---|---|
| del>=5 | 291 vs 258 | 0.375 [0.317, 0.444] |
| del>=20 | 199 vs 182 | 0.364 [0.297, 0.445] |
| del>=50 | 164 vs 98 | 0.557 [0.433, 0.715] |

The T24 drop persists at del>=20 and attenuates at del>=50; no 786-O
threshold shows a drop. Median deletion length in primary events:
786-O scar 16 nt vs control 241 nt (n=419/1,692, recounted).

## 5. Unique sites

Unique site = distinct (tx, L, R) in the primary event table (recount
agrees with aggregates for every sample).

| Dataset | Unique-site RR [95% CI] | Events basis |
|---|---|---|
| 786-O scar unique (NB F-CI) | 0.950 [0.651, 1.386], p_F 0.709 | 120 vs 126 sites |
| 786-O control unique (NB F-CI) | 1.024 [0.677, 1.550], p_F 0.832 | 312 vs 304 sites |
| T24 scar unique, summed (counting) | 0.352 [0.288, 0.430] | 197 (summed over 3 KD) vs 186 NC |

786-O unique-site analysis removes recurrent-site dependence and stays
null. T24 summed uniques are not deduplicated across knockdown samples;
the counting CI is illustrative only.

## 6. Top-gene (RCN1) exclusion, 786-O

RCN1 is the top recurrent scar gene pooled across blinded samples:
57/419 scar events (per-sample P1..P6 = 10/9/4/14/8/12, recounted).
Excluding RCN1 scar events: counts 190 (siMITD1) vs 172 (si-control),
RR 1.102 [0.817, 1.488], p_F 0.408 — null unchanged, point estimate
moves away from the hypothesised drop.

## 7. Background-mixture ablation (dilution / buried / hiding)

Shared-background dilution, component RR rho(b) = (lambda1-b)/(lambda0-b):

| Background b (/M) | T24 rho(b), rates 19.17 vs 51.10/M | 786-O rho(b), rates 7.54 vs 7.38/M |
|---|---|---|
| 0 | 0.375 | 1.022 |
| 2 | — | 1.030 |
| 4 | — | 1.047 |
| 5 | 0.307 | — |
| 6 | — | 1.116 |
| 7 | — | 1.417 |
| 10 | 0.223 | — |
| 15 | 0.115 | — |

A shared background of 10-15/M would reconcile the T24 measured 0.375
with a component ratio near the originally reported magnitude; no
shared background converts the 786-O point estimate into rho<1.
(final main.tex prints rho(15)=0.116; exact value 0.115444 rounds to
0.115 — see RERUN_REPORT mismatches.)

Buried-component bound from the 786-O F lower limit L=0.772,
rho >= max(0, 1-(1-L)/f):

| Component fraction f | 0.75 | 0.50 | 0.25 | <=0.228 |
|---|---|---|---|---|
| Lower bound on rho | 0.696 | 0.544 | 0.088 | 0 (vacuous) |

(f=0.25 is rounding-boundary sensitive: 0.087-0.088 depending on L
precision; see RERUN_REPORT.)

Group-specific background needed to hide rho<=1/2 in 786-O:
b1-b0 >= 0.160 + 3.692f per M, i.e. 1.08/2.01/2.93/3.85 per M at
f = 0.25/0.50/0.75/1. The observed control-motif rise (+4.34/M) exceeds
the requirement at every f under additive tracking; under proportional
tracking (ratio 1.155) hiding requires b0 >= 5.88/M, i.e. f <= 0.204.
Neither tracking assumption is established. Ratio of rate ratios:
786-O 0.884, T24 0.423.

## 8. Knockdown and contamination checks

- MITD1 reads: T24 pooled RR 0.253 [0.204, 0.314] (147 vs 193);
  per-siRNA 0.279/0.155/0.326. 786-O RR 0.278 [0.219, 0.352]
  (205 vs 735 reads; 59-73 vs 229-255 per sample). Knockdown worked in
  both datasets; the 786-O scar null is not a failed-knockdown artefact.
- Mycoplasma (M. hyorhinis, per M mate-1): 786-O 95.0-129.0, mean
  105.3 (recomputed from counts); T24 reported 247-512, mean 356.6
  (reported integers only, no source file). Ratio of means 3.4x;
  ranges do not overlap.
- Exploratory cell-cycle adjustment (786-O, post-unblinding marker set,
  collinear with group): scar RR 0.809 [0.091, 7.246], control RR 0.688
  [0.180, 2.723] — uninformative, not decision-changing.
