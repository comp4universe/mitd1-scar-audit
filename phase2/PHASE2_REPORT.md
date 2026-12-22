# Phase 2 report — cattle/hen MITD1 associations conditioned on MRPL30
Date: 2026-12-22. Ji authorised "do all" (preprint + Phase 2). Public data
only; no accounts/payment/submissions/outreach. Downloads: cattle <9.5GB,
hen ~10.5GB (caps ~12GB/arm; logs in each arm). Phase 2 cannot overturn
Phase 1 (786-O REFUTED, scar RR 1.02 [0.772,1.353]); it tests whether the
genetic associations survive conditioning on neighbouring MRPL30.

## Verdict: INCONCLUSIVE in both species — no association detected at
## feasible depth, so conditioning is moot; neither claim refuted nor supported
In neither arm did we detect the reported MITD1 association, and in neither
did MRPL30 conditioning move the estimate. That is NOT evidence MRPL30
explains the claims, and NOT a refutation: RNA-called genotypes at feasible
subsample depth are too sparse (codon coverage median 2 fragments/cow,
mean 1.8 reads/hen; hard calls 3/40 cattle, 2/25 hens), so dosage error
attenuates effects toward 1, and detector background dominates scar counts
(control-motif rate exceeds scar rate in both species, as in 786-O, unlike
T24). A decisive genetic test needs linked DNA genotypes or far deeper
per-sample counting across many more animals — outside this budget.

## Cattle (cattle/CATTLE_REPORT.md)
- 40 samples (SRP726461 16, SRP659851 10, SRP683619 7, SRP694078 7),
  evenly spaced by accession; SRP744228 dropped genotype-infeasible
  (globin-dominated newborn-calf blood, 0 MITD1/MRPL30 k-mer hits/400k pairs).
  Counting first 300k pairs/sample; genotype pileup 900k–1.6M pairs.
  Blinded hash codes during counting.
- Variant: human Lys247 = bovine Lys246, rs208291276, ARS-UCD2.0
  chr11:4,320,929 T>G (AAA→CAA). No metadata genotypes; RNA-called only.
  Codon depth median 2 (0–6), alt 39 : ref 65 fragments, EM AF 0.39.
- Scar RR/copy unconditioned 0.977 [0.716,1.335], p=0.878 (NB2, study FE,
  271 scar events); +MRPL30 expression 0.993 [0.723,1.368], p=0.963.
  Control motif 0.947 [0.860,1.044], unchanged by conditioning.
  Claimed RR 0.67 [0.57,0.80] lies just below our CI, but attenuation
  from dosage error precludes a refutation claim.
- Per-study scar RR heterogeneous in sign (0.62 / 1.00 / 1.35 / 1.62),
  all CIs include 1. No MRPL30 coding variant RNA-discoverable in ≥3
  samples, so MRPL30-variant/LD conditioning was impossible; only
  expression conditioning done (MRPL30 coef −0.05/log1p RPM, ~null).
- Scar 15.0/M vs control 83.5/M: no scar excess in cattle blood.
  Synthetic detector check motif-symmetric (sens. 37.6% vs 39.9%,
  plain FPR 0/20,000).

## Hens (hen/HEN_REPORT.md)
- 25 of 655 birds (SRP490144, duodenum; deterministic outcome-blind
  subset), counting first 300k pairs/bird, locus pileup 1.25–2.5M pairs.
  Blinded hash codes. No public genotypes; WGS infeasible under cap.
- Variant: MITD1 Asp213Asn, rs315438517, GRCg7b chr1:132,614,748 C>T;
  MRPL30 opposite-strand span encompasses MITD1. Codon reads 37 alt :
  8 ref (EM AF 0.815 — major-allele or allele-specific-expression
  anomaly; RNA pileup cannot distinguish, ASE would bias dosage).
- Scar RR/dosage 1.12 [0.69,1.80], p=0.64 (quasi-Poisson, phi=6.44;
  778 scar events); +MRPL30 SNP+expression 1.22 [0.68,2.20].
  Hom-alt class RR 0.80 [0.19,3.39] vs claimed 0.20–0.25 — CI wide,
  genotype error model assumptions load-bearing; not a refutation.
- Control motif RR 1.26 [0.89,1.80]. MRPL30 expression associates with
  scar (RR 1.67/log-CPM, p=0.016) AND control (1.65, p=0.0002) —
  not scar-specific, i.e. generic artefact correlation, not mechanism.
  Top MRPL30 SNP (tx999, r=−0.64 with codon dosage) alone null (1.07).
- Cut-after-A fraction: OR/dosage 1.02 [0.85,1.23] overall; scar-class
  OR 0.70 [0.48,1.04] — no sign of claimed shift, if anything opposite.
- Background dominates: scar 68.1/M vs control 152.9/M; IRF6 alone
  253/778 scar events (chicken annotation/isoform background).

## Interpretation for the preprint
Phase 2 adds a bounded negative: at feasible public-data depth, neither
genetic association reproduces, MRPL30 conditioning is moot, and no
scar-motif excess over control background exists in cattle blood, hen
duodenum, or 786-O — only T24 showed scar>control behaviour and a
knockdown response. Consistent picture: scar signal is context-specific
(cell type / mycoplasma / annotation background), general MITD1
dependence unsupported. Genetic claims remain untested at claim scale
pending DNA genotypes; state this limitation explicitly, do not claim
refutation of the cattle/hen associations.

## Files
- cattle/CATTLE_REPORT.md, cattle/results/{per_sample.tsv (40 rows;
  sample column repaired to run accession 2026-12-22, totals verified
  271 scar / 1,510 control), model_table.tsv, models.json,
  metadata_audit.tsv, pilot_and_feasibility.md, DEVIATIONS.md,
  download_log.md, discovered_variants.tsv}, cattle/code/
- hen/HEN_REPORT.md, hen/results/{per_sample.tsv (25 birds),
  model_tables.md, models.json, snp_sites.tsv, metadata_audit.md,
  DEVIATIONS.md, download_log.tsv, sim_validation.json}, hen/code/
Deviations (detector adaptations per species, subsampling, dropped
SRP744228, worker restarts with validated reuse) logged per arm.
