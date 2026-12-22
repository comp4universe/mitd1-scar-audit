# Analysis configuration (Track A) — frozen parameters
Sources: PHASE0_REPORT, PHASE1_REPORT, PREREGISTRATION_FROZEN_2026-12-21.md,
ANALYSIS_DECISIONS_PRE_UNBLINDING.md, code in ../code/ (read, not modified),
preprint/math-formal/FIGURE_PROVENANCE.md (preprint/final/FIGURE_PROVENANCE.md
does not exist).

## Preregistration integrity
- `phase1/PREREGISTRATION_FROZEN_2026-12-21.md` sha256 computed now =
  `507061820183919ce19533b6bc8bb34d500fbf14655198feccbd4a02c78af5be`
  — MATCHES the expected hash. Approved by Ji 2026-12-21 15:40 CST, frozen
  before Phase 1 counting; NOT posted to OSF (no external timestamp).
- Blinding: labels hashed before counting (blind.py, fresh secret seed in
  phase1/blinding_key.json — seed value NOT copied into this package);
  primary model run blinded 2026-12-21T13:03:18Z, unblinded 13:03:31Z
  (GB=siMITD1, GA=sicontrol_for_siMITD1).

## Alignment + detector (identical Phase 0/1, frozen)
- minimap2 2.28 `-x sr -a -t 4 --secondary=no` vs principal_tx.fa
  (GENCODE v44 longest protein_coding/gene, 19,702 genes).
- Candidate reads (detect2.py): primary mapped with soft-clip>=20,
  supplementary alignment, CIGAR D>=5, or NM>=8.
- Exact-anchor junction refinement: 16-mer anchors (K=16, step 16),
  deletion 5–5,000 nt, exact flanks >=15 nt both sides.
- Motif classes over microhomology equivalence range: scar-only (cuts after
  G/T, before A/C at both ends; RNA G/U…A/C), control-only (exact complement),
  both, other; each ~1/16 prior.
- Primary filter (filter_events.py): intra-exon cuts >=5 nt from principal
  exon ends; MAPQ>=20; microhomology <=2; not an annotated splice junction
  (Ensembl 110, 413,251 junctions); cuts >5 genomic nt from any known exon
  boundary of the gene (any isoform).
- Denominator: mapped primary reads MAPQ>=20; rates per million.
- Depth: T24 first 3M pairs/sample; 786-O first 6M pairs/sample (first-N,
  deterministic, identical protocol within dataset; order-bias limitation).
- Mycoplasma QC: mate1 vs M. hyorhinis CP003914.1, minimap2 `-x sr
  --secondary=no`, reads/million mate1; preregistered exclusion only if >1%
  (none excluded; 786-O 95–129/M, T24 247–512/M).
- Sensitivities (predeclared, not decision-changing): unique sites,
  del>=20, del>=50, exclude top recurrent gene; both/other classes;
  cell-cycle adjustment exploratory only (post-unblinding marker set).

## Statistical model (Phase 1 primary)
- Endpoint: scar-only primary event count, siMITD1 vs si-control (n=3 vs 3).
- NB2 count model: scar ~ group + offset(log mapped MAPQ>=20), log link,
  dispersion alpha estimated (bounds log_alpha in [-12, log 5]);
  group-only in primary analysis (deviations below). Two-sided alpha=0.05.
- CI/p: F-calibrated profile likelihood adopted pre-unblinding (chi2
  anti-conservative at n=6: coverage 84–89% vs F 96–99% in validation sims,
  seed 20261221); chi2 CI also reported. statsmodels cross-check.
- Secondary family (control/both/other): Benjamini-Hochberg q-values.
  Specificity control: control-motif rate must be null for confirmation.
- Phase 0 T24 ratios: log-method 95% CIs (counting uncertainty only, n=1).

## Decision rules (frozen preregistration)
- CONFIRMED: primary RR <=0.5, 95% CI excludes 1, control motif null
  (CI includes 1). (Genome-wide top-1% only for stronger MITD1-specific
  claim if Perturb-seq stratum runs — it did not.)
- REFUTED (general role): CI includes 1 and excludes <=0.5, or MITD1
  mid-pack genome-wide (rank percentile >10%).
- INCONCLUSIVE: anything else / Phase 0 power failure. No subgroup dredging.
- Outcome under rule: RR 1.02 [0.772, 1.353] => REFUTED (PHASE1_REPORT).

## Deviations from preregistration (logged pre-unblinding / in report)
1. Covariates batch/reads-per-cell/pct_expr/cell-cycle dropped from primary:
   batch unverifiable, reads/cell N/A bulk, pct_expr post-treatment mediator
   (sim bias RR 0.345->0.680), cell-cycle sensitivity only.
2. F-calibrated CI (preregistration fixed model+alpha, not CI construction);
   verdict identical under chi2 CI [0.844, 1.238].
3. Depth 6M vs full ~22.6M pairs (bandwidth/cap; identical across samples).
4. Model-input plumbing fix (make_model_input.py); no counts changed.
5. Operational reruns (download/counting restarts); no detector change.
6. No OSF timestamp (local freeze + sha256 only).
