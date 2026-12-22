# Reproducibility report — MITD1 mRNA scars (Claude Conjecture #322)
Date: 2026-12-22. Scope: Phase 0 (T24 SRP278535 detector validation +
replication) and Phase 1 (786-O GSE214635/SRP400698 preregistered blinded
primary). Phase 2 cattle/hen MRPL30 conditioning is a separate pending
stratum, not covered here. No patent claims are involved; Ji's generic
pipeline template was applied to this study. Public data only; nothing
submitted, posted, or paid.

## Verdict: REPRODUCED WITH FLAGS
Every load-bearing result reproduces. Flags are last-digit rounding items,
missing-by-design intermediates, and undocumented run-time package versions —
none conclusion-changing. Decision-rule outcome reproduced: **REFUTED**
(786-O scar RR 1.0217, F-CI [0.7719, 1.3525], p=0.837; reported 1.02
[0.772, 1.353], 0.837).

## Per-item verdicts
| Item | Verdict | Evidence |
|---|---|---|
| Data acquisition manifest | Reproduced with flags | manifest/DATA_MANIFEST.tsv (61 rows); 22/22 pre-existing hashes matched; 8 documented-missing (P1–P6 SAM deleted post-counting, Replogle never downloaded); 6 source URLs UNVERIFIED (not in logs) |
| Preprocessing / subsampling | Reproduced | First 3M pairs/sample T24, first 6M pairs/sample 786-O, identical protocol; FASTQ hashes/sizes match logs |
| Method implementation (frozen detector) | Reproduced | code/ copies 20/20 byte-identical, SHA256SUMS verified; minimap2 2.28-r1209 `-x sr -a --secondary=no`, MAPQ≥20, microhomology≤2, intra-exon ≥5 nt |
| End-to-end spot-check (P5) | Reproduced exactly | FASTQ→map→detect→filter→count rerun: every output byte-identical to originals; scar 72 (7.72/M), control 310, MITD1 59, mapped MAPQ≥20 9,330,349; ~100.5 min active under contention |
| Statistical rerun (fresh code) | Reproduced with flags | 339/347 quantities match within printed rounding; 8 last-digit mismatches listed below |
| Evaluation / ablation / controls | Reproduced | Synthetic recount exact (782/791 sensitivity, 48 vs 43 misclassification, FPR 0/20,000, chimera 0/1,000); sensitivities unique 0.950, del≥20 0.903, del≥50 0.998, excl. RCN1 1.102 |
| Statistical analysis / decision rule | Reproduced | REFUTED under F and chi2 calibration; BH q-values match; MDRR 0.6726 (reported 0.673) |
| Preregistration integrity | Reproduced | sha256 507061820183919ce19533b6bc8bb34d500fbf14655198feccbd4a02c78af5be verified; frozen locally, never externally timestamped (stated limitation) |
| Environment capture | Flagged | Captured now (Ubuntu 24.04.5, Python 3.12.3, minimap2 2.28-r1209, sra-tools 3.1.1); run-time Python/package versions undocumented, no lockfile — see manifest/ENVIRONMENT.md |
| Seeds | Reproduced with flag | simulate.py seed 20261220, model validation 20261221; blinding seed in phase1/blinding_key.json only (not copied into package) |

## Flags (complete list)
1. Eight last-digit mismatches beyond rounding (rerun/RERUN_REPORT.md):
   dilution rho(b=15) printed 0.116 vs exact 0.115; widened T24 CI hi 0.640
   vs 0.639; excess −20.59 vs −20.58/M; MDRR(alpha=0.005) 0.64 vs 0.63;
   buried-bound f=0.25 spread 0.087–0.088 by rounding route; three
   profile-CI endpoints crossing 3dp boundaries by root tolerance
   (diffs 5e-5–1.4e-4). None affects any verdict.
2. Missing on disk by design: phase1/data/P1.sam…P6.sam (deleted after
   counting, byte counts logged; P5 rerun SAM byte count matched log
   exactly); Replogle Perturb-seq raw/processed (access-blocked, audit only).
3. UNVERIFIED source URLs: GENCODE v44, Ensembl 110 GTF, CP003914,
   T24 .sra NCBI S3, Harmonizome, K562 explorer (accessions/versions known,
   exact URLs not in logs). ENA/Figshare URLs documented.
4. Run-time Python/package versions undocumented; scripts hardcode
   ~/workspace/anthropic-conjectures-astra/phase0|phase1 BASE paths.
5. power.json MDRR null at mu0=5 implies an unstated search floor;
   T24 mycoplasma per-sample values are reported-only (no source file).
6. First-N subsampling order bias and single-siRNA-reagent caveat stand as
   stated limitations of the study, not reproducibility failures.

## Package map
- README.md — rerun commands, expected outputs, tolerances
- manifest/ — DATA_MANIFEST.tsv/.md, ENVIRONMENT.md, CONFIG.md
- code/ — frozen phase0+phase1 code, SHA256SUMS.txt, CODE_INVENTORY.md
- rerun/ — rerun_stats.py (fresh implementation), REPORTED_VS_RERUN.tsv
  (347 comparisons), RERUN_REPORT.md, rerun_results.json, spotcheck/
- results/ — EVALUATION_ABLATION.md, STATISTICAL_SUMMARY.md
- figures/ — exact copies of manuscript data figures (no redraw)
- CITATION.cff (draft), LICENSE (placeholder — Ji decision pending;
  no repository created or posted)
