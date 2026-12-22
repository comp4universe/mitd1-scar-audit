# Statistical summary — MITD1 scar study (independent rerun)

Recomputed by `../rerun/rerun_stats.py` from aggregates/event tables;
339/347 reported quantities match within rounding (exceptions are
last-digit items in `../rerun/RERUN_REPORT.md`). Model: NB2 count ~
group + offset(log MAPQ>=20 mapped), Var = mu + alpha*mu^2. Primary CI
is profile-likelihood with F(1,4) critical value 7.709 (adopted
pre-unblinding); chi2 critical value 3.841 shown alongside.

## 1. Primary and secondary models, 786-O (siMITD1 vs si-control, n=3 vs 3)

| Endpoint | Events | RR | F 95% CI | chi2 95% CI | p_LRT-F | p_LRT-chi2 | alpha | phi |
|---|---|---|---|---|---|---|---|---|
| Scar del>=5 (primary) | 212 vs 207 | 1.022 | [0.772, 1.353] | [0.844, 1.238] | 0.837 | 0.826 | ~0* | 0.154 |
| Control motif | 908 vs 784 | 1.155 | [0.941, 1.419] | [1.024, 1.304] | 0.090 | 0.026 | 0.00059 | 1.671 |
| Both | 229 vs 195 | 1.171 | [0.736, 1.865] | [0.891, 1.541] | 0.280 | 0.212 | 0.00713 | 2.270 |
| Other | 2,621 vs 2,474 | 1.057 | [0.967, 1.156] | [1.000, 1.117] | 0.122 | 0.051 | ~0* | 0.732 |
| Scar unique sites | 120 vs 126 | 0.950 | [0.651, 1.386] | [0.739, 1.220] | 0.709 | 0.688 | ~0* | 0.386 |
| Control unique sites | 312 vs 304 | 1.024 | [0.677, 1.550] | [0.803, 1.305] | 0.832 | 0.821 | 0.00659 | 2.484 |
| MITD1 reads (QC) | 205 vs 735 | 0.278 | [0.219, 0.352] | [0.238, 0.324] | 0.007 | <0.001 | ~0* | 0.857 |
| Scar del>=20 | 96 vs 106 | 0.903 | [0.582, 1.400] | [0.685, 1.191] | 0.511 | 0.471 | ~0* | 0.653 |
| Scar del>=50 | 83 vs 83 | 0.998 | [0.534, 1.861] | [0.693, 1.435] | 0.988 | 0.988 | ~0* | 1.497 |
| Scar excl. RCN1 | 190 vs 172 | 1.102 | [0.817, 1.488] | [0.897, 1.355] | 0.408 | 0.356 | ~0* | 0.088 |
| Scar + cell-cycle (expl.) | 212 vs 207 | 0.809 | [0.091, 7.246] | [0.238, 2.734] | 0.755 | 0.733 | ~0* | 0.158 |

*alpha at the exp(-12)=6.14e-6 lower boundary: NB reduces to Poisson;
read as alpha~0, not a measured value. phi = Poisson Pearson
dispersion (chi2/df, df=4; df=3 for cell-cycle). NB-vs-Poisson
boundary-mixture LRT: scar p=1.0, control p=0.39, both p=0.21 — no
detectable overdispersion in the primary endpoint; scar replicates are
if anything under-dispersed (phi=0.15), which at n=3/group is weak
evidence about true biological variance. The profile CI still prices
in unidentified dispersion because alpha is re-profiled away from the
null (profile alpha ~0.0067 at the primary CI bounds).

Pooled counting-only scar RR = 1.022 [0.844, 1.237], essentially the
chi2 profile CI, as expected at alpha~0. Realised F log-width 0.561 vs
Wald-F 0.543; chi2 log-width 0.384 (F is 1.46x wider on log scale).

## 2. T24 (n=1 per condition, counting CIs only)

| Contrast vs NC | RR [95% CI] |
|---|---|
| Scar si1 / si2 / si3 | 0.406 [0.323, 0.509] / 0.399 [0.317, 0.501] / 0.321 [0.251, 0.411] |
| Scar pooled KD (291 vs 258 ev) | 0.375 [0.317, 0.444], SE(log RR)=0.0855 |
| Control pooled (544 vs 204) | 0.887 [0.755, 1.042] |
| Other pooled / both pooled | 0.910 [0.832, 0.996] / 0.631 [0.481, 0.829] |
| MITD1 reads pooled (147 vs 193) | 0.253 [0.204, 0.314] |
| NC scar vs BLANK | 1.648 [1.351, 2.009] |

n=1 is saturation (no residual df; dispersion not estimable), so these
CIs are sample-conditional counting statements, share the NC
denominator across siRNA contrasts, and pool distinct reagents.
Illustrative widening under per-sample NB dispersion alpha
(Var(log RR) adds 4alpha/3): alpha=0.02 => SE 0.184, CI [0.261, 0.538];
alpha=0.05 => SE 0.272, CI [0.220, 0.639]. Direction survives plausible
dispersion; precise magnitude does not.

## 3. Calibration: F vs chi2

The verdict is calibration-robust: primary F-CI [0.772, 1.353] and
chi2-CI [0.844, 1.238] both include 1 and exclude <=0.5. Calibration
does matter for the specificity controls: control-motif chi2 CI
excludes 1 (p=0.026) while F-CI includes 1 (p_F=0.090, BH q=0.184);
other-motif chi2 p=0.051 vs p_F=0.122. F calibration (simulation
coverage 96-99% vs chi2 84-89% at alpha>0 in the validation sims) is a
predeclared heuristic, not exact; at alpha=0 it is conservative.
Decision-rule error control (<=2.5% per boundary) is conditional on
one-sided CI validity, which the F calibration only approximates.

## 4. Multiplicity

One primary test (scar RR, alpha=0.05 two-sided, unadjusted per
preregistration). Secondary family {control, both, other} BH on
F-calibrated p {0.090, 0.280, 0.122} gives q {0.184, 0.280, 0.184}
(recomputed monotone step-up; matches reported). Sensitivities (unique
sites, del thresholds, excl. RCN1, cell-cycle) and MITD1 QC are outside
the family as predeclared non-decision-changing checks; none is near
significant. T24 had no multiplicity control and is a direction
replication, not a confirmatory test.

## 5. Replicate variability (786-O scar rates/M)

| Group | Per-replicate rates | Mean | SD | CV |
|---|---|---|---|---|
| si-control (GA) | 7.27, 7.27, 7.60 | 7.38 | 0.19 | 2.6% |
| siMITD1 (GB) | 7.89, 7.02, 7.72 | 7.54 | 0.46 | 6.1% |

Mapped depth is near-constant (9.33-9.40M/sample), so rate and count
variability coincide. Observed dispersion is at or below Poisson for
the primary endpoint (phi=0.154); alpha is poorly identified with 6
observations and the NB/F machinery is the preregistered conservative
vehicle, not a response to observed overdispersion.

## 6. Power / minimum detectable RR (786-O design)

Delta-method SE(log RR) = sqrt(1/207 + 1/(207*rho) + 2*alpha/3);
80% power to exclude 1 (normal approximation, wrong tail neglected):

| Calibration | alpha=0 | alpha=0.005 | alpha=0.02 | alpha=0.05 |
|---|---|---|---|---|
| F (k=2.776) | 0.6726 | 0.6348 | 0.5524 | 0.4492 |
| chi2 (k=1.960) | 0.7420 | 0.7098 | 0.6380 | 0.5447 |

Reported MDRR 0.673 (F, alpha=0) reproduced. MDRR is power to exclude
1, not P(Confirmed): confirmation also requires RR-hat<=0.5, which at
true rho=0.5 binds with probability ~1/2. Phase 0 `power.json` is a
separate one-sample exact-Poisson Perturb-seq calculation (control
rate known); every entry reproduces, with scenario values at unrounded
mu0 (see RERUN_REPORT). It must not be cited as 786-O power.

## 7. Decision rule outcome

Frozen rule: CONFIRMED iff RR<=0.5, 95% CI excludes 1, and control CI
includes 1; REFUTED iff CI includes 1 and excludes <=0.5; else
INCONCLUSIVE. Observed scar RR 1.022, F-CI [0.772, 1.353]: includes 1,
lower bound 0.772 > 0.5 => **REFUTED**. Same under chi2 CI
[0.844, 1.238] and under every sensitivity in section 1 (all CIs
include 1 with lower bounds >0.5 except the uninformative cell-cycle
adjustment, whose CI [0.091, 7.246] would alone be inconclusive but is
exploratory and not decision-changing). The refutation covers the
measured scar class in 786-O under these conditions: a >=2-fold
reduction is excluded. It does not exclude a buried component below
~23% of the measured class (bound vacuous for f<=0.228; rho>=0.544 at
f=0.5), a T24-specific or mycoplasma-linked effect, or direct nuclease
activity in other settings. No equivalence claim beyond the 0.5
threshold is supported ("excludes <=0.5", not "no effect").
