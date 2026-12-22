# Phase 2 hen arm — MITD1 Asp213Asn vs MRPL30 conditioning (SRP490144)
Date: 2026-12-22. Labels: VERIFIED = computed here; REPORTED = conjecture
page/literature/metadata. This arm cannot overturn Phase 1 (786-O REFUTED,
RR 1.02 [0.772,1.353]); it tests whether the hen genetic association
survives conditioning on neighbouring MRPL30. All numbers below verified
against results/per_sample.tsv, results/models.json, results/snp_sites.tsv
(per-sample counts re-checked programmatically against source summaries
and pileups, 25/25).

## Verdict: INCONCLUSIVE — no association detected; conditioning moot
In 25 hens, scar rate shows no association with RNA-called MITD1
Asp213Asn dosage (RR per dosage 1.12, 95% CI [0.69, 1.80], p=0.64,
permutation p=0.65), so there is no association here for MRPL30 to
explain, and conditioning does not move the estimate toward the claimed
protective effect (with MRPL30 SNP + expression: RR 1.22 [0.68, 2.20]).
This does NOT refute the claimed 4–5x hom-alt reduction at claim scale:
genotype information is sparse (mean codon coverage 1.8 reads/bird,
hard calls 2/25), codon reads are alt-dominated (37 alt : 8 ref, EM
AF 0.815 — possible allele-specific expression), scar counts are heavily
overdispersed (quasi-Poisson phi=6.44) and dominated by recurrent-gene
background (IRF6 = 253/778 scar events). Under the stated genotype error
model the CI excludes per-dosage RR <=0.69 (claimed hom-alt RR 0.20–0.25
implies per-dosage ~0.45–0.50), but that exclusion rests on the
no-ASE/error-model assumptions above and should not be quoted as a
refutation.

## Claim (REPORTED)
Hens homozygous MITD1 Asp213Asn had 4–5x fewer gut scars than noncarriers
(349 of 653 hens in bars, heterozygotes omitted; 393-bird blinded GWAS
scan LOD 11.6, 24 kb window containing MITD1), MITD1 mRNA and control
junctions unchanged, cut-site preference shift (more cuts after A);
limitation: linked variants incl. neighbouring MRPL30.

## Feasibility audit (VERIFIED; results/metadata_audit.md)
- SRP490144/PRJNA1077588: 655 runs (not 653), adult female Rhode Island
  Red duodenum mucosa, NovaSeq 2x150, median 11.02M pairs/run, 1.96 TB
  FASTQ total. Original: Lan et al. Microbiome 2025, 705-hen cohort,
  655 duodenal transcriptomes.
- No public genotype file; WGS PRJNA980845 (683 birds, median 4.29 GB/run)
  infeasible under ~12 GB cap for locus genotyping. Genotypes called from
  RNA-seq pileup at the codon.
- MITD1 chr1:132,613,244-132,617,613 minus strand (GRCg7b); principal tx
  ENSGALT00010038087.1 (250 aa), Asp213 codon GAT at tx pos 970-972,
  genomic C>T at chr1:132,614,748 = rs315438517. MRPL30 plus strand
  chr1:132,606,805-132,623,411 — gene span encompasses MITD1 opposite
  strand.

## Design (VERIFIED; results/DEVIATIONS.md)
25 birds: deterministic outcome-blind subset (sorted run accession,
every-33rd union pilot every-41st, first 25 in list order;
results/analysis_birds.tsv). First 9 fetched at 1.25M pairs/bird, next
16 at 2.5M pairs/bird (depth reallocated after pilot codon coverage
0.6 reads/bird at 1.25M; simulated power ~0.86 for hom-alt RR 0.22 at
AF 0.5, code/power_sim.py — realised overdispersion/AF made realised
power lower). Locus pileup (MITD1+MRPL30 principal tx) at full fetched
depth; scar counting first 300k pairs/bird (one bird 500k, one 166,667,
pre-counted; offset handles depth). Blinded hash codes during counting;
genotypes merged after. Frozen Phase 0 detector adapted to chicken
principal transcripts (Ensembl 116 GRCg7b, 17,007 genes; motif/anchor/
primary-filter rules unchanged; synthetic symmetry scar-only 719/2000 vs
control 734/2000, plain FPR 0/20,000).
Genotype error model: alt-read probability 0.01/0.5/0.99 for dosage
0/1/2, HWE prior, EM allele frequency, posterior dosage/class
probabilities; hard calls only at codon cov>=4 (noncarrier alt-frac
<=0.15, het 0.3-0.7, hom-alt >=0.85, else ambiguous/missing).
Models: quasi-Poisson (NB sensitivity) scar ~ genotype + offset(log
mapped MAPQ>=20), then + MRPL30 expression and/or top MRPL30 SNP dosage;
control motif identically; cut-after-A quasi-binomial secondary;
5,000-permutation p-values for primary terms.
Download: 8.02 GB logged (results/download_log.tsv) + ~2.4 GB unlogged
pre-kill transfers/prefixes/reference = ~10.5 GB total, within ~12 GB
cap. Three VM restarts killed workers; completed outputs validated and
reused, in-flight birds redone (DEVIATIONS 13).

## Results (VERIFIED)
### Genotyping
Mean codon coverage 1.8 reads/bird (dist: 0 reads 7 birds, 1:6, 2:5,
3:4, 4:1, 6:1, 7:1); >=1 read 18/25, >=4 reads 3/25. Hard calls:
1 hom-alt, 1 noncarrier, 23 ambiguous (call rate 2/25 = 8%). Total
codon reads 37 alt (Asn) : 8 ref (Asp); EM alt AF 0.815; posterior
dosage mean 1.63, variance 0.162. The alt dominance is anomalous vs
AF~0.5 implied by the claim's bar counts: either Asn is the major
allele in this line or the Asn allele is preferentially expressed
(ASE); RNA pileup cannot distinguish, and ASE would bias dosage
toward alt in heterozygotes.
SNP discovery (pooled, artefact-guarded; results/snp_sites.tsv):
14 sites. Top MRPL30 SNP tx999 G>A, genomic chr1:132,619,474, pooled
alt frac 0.367, EM AF 0.359, mean cov 19.6/bird, dosage correlation
with MITD1 codon dosage -0.64 (MRPL30 alt tags the Asp haplotype).
MITD1 sites at tx 37/2026 correlate positively with codon dosage
(+0.44/+0.54), sites 1734/2028/2074/2114/2142 negatively (-0.54 to
-0.74), consistent with two common haplotypes. MRPL30 tx1545/1549/1550
cluster is a probable locus-pass artefact (DEVIATIONS 4/11), not used
for conditioning (top SNP by pooled alt count is tx999, 180 alt reads).
### Scar/control rates
Mean scar 68.1/M mapped MAPQ>=20 (range 30.7-128.1), control 152.9/M
(56.2-240.4); totals 778 scar, 1,749 control events. Control >> scar
(unlike T24; cf. 786-O), and recurrent genes dominate: IRF6 253/778
scar events (33%), RAB8B 109; GSTM3 337/1,749 control (19%). This is
detector background / unannotated-isoform splicing in chicken
annotation, not a clean scar signal. Quasi-Poisson phi: scar 6.44,
control 7.35, other 25.1, both 1.33, scar unique-sites 1.27,
scar del>=20 0.69.
### Models (results/model_tables.md, results/models.json; 51 models)
- scar ~ dosage: RR 1.12 [0.69,1.80], p=0.644, perm p=0.647, phi=6.44.
  NB: RR 1.09 [0.72,1.65], alpha=0.153.
- scar ~ p_het + p_homalt: het RR 0.54 [0.08,3.73], hom-alt RR 0.80
  [0.19,3.39], perm p(homalt)=0.767.
- scar ~ dosage + log MRPL30 expression: dosage RR 1.03 [0.65,1.62];
  MRPL30 expression RR 1.67 [1.10,2.52] per log-CPM, p=0.016.
- scar ~ dosage + MRPL30 SNP999 dosage: dosage RR 1.40 [0.75,2.59];
  SNP RR 1.20 [0.88,1.64].
- scar ~ dosage + SNP + expression: dosage RR 1.22 [0.68,2.20],
  perm p=0.508; NB RR 1.14 [0.72,1.82]. SNP RR 1.15 [0.86,1.54],
  expression RR 1.63 [1.07,2.49], p=0.023.
- scar ~ MRPL30 SNP alone: RR 1.07 [0.84,1.37], perm p=0.590.
- control ~ dosage: RR 1.26 [0.89,1.80], p=0.197, perm p=0.205.
  Control + SNP + expression: dosage RR 1.24 [0.84,1.83]; MRPL30
  expression RR 1.65 [1.26,2.16], p=0.0002 — the expression association
  is NOT scar-specific, i.e. a generic library/annotation artefact
  correlation, not evidence for an MRPL30 scar mechanism.
- both ~ dosage RR 0.79 [0.53,1.18]; other RR 1.08 [0.81,1.45];
  scar del>=20 RR 0.89 [0.64,1.25]; scar unique sites RR 1.07
  [0.78,1.46]; scar excl. IRF6 RR 1.12 [0.77,1.63], phi=2.66.
- Exploratory SNP-dosage models (28 tests, post-hoc): no site survives
  multiplicity; smallest p=0.032 (MITD1 tx1504 scar RR 1.46
  [1.03,2.06], control same direction RR 1.21). Haplotype-tagging sites
  with better coverage than the codon (MITD1 2114/2142, MRPL30 999)
  all null for scar (RR 1.01-1.07).
- Expression: MITD1 mean 10.1 CPM (locus pass), correlation with
  dosage -0.03; MRPL30 mean 19.8 CPM, corr +0.14. No mRNA-dosage
  relationship detected (weak, consistent with claim's unchanged mRNA).
- Cut-site preference: fraction cuts after A overall 0.218 (all primary
  classes); OR per dosage 1.02 [0.85,1.23], p=0.84. Scar-class only:
  frac 0.132, OR 0.70 [0.48,1.04], p=0.079 — if anything opposite to
  the claimed shift toward cuts after A in hom-alt. Other+both:
  OR 1.07 [0.84,1.35].

## Limitations
1. n=25 of 655 birds; first-N-pairs subsampling (1.25-2.5M of ~11M
   pairs for genotyping, 300k for counting) with possible order bias.
2. RNA-called genotypes: mean codon cov 1.8, hard-call rate 8%,
   alt-dominated reads (AF/ASE anomaly above), no DNA genotypes,
   both mates counted separately, no PCR dedup.
3. Detector background dominates in chicken duodenum (control 2.2x
   scar rate; IRF6/GSTM3 recurrent events; phi 6.4). Absolute rates
   not comparable to human arms; only within-arm ratios interpretable,
   and those are noisy.
4. Conditioning set is limited to discovered transcript SNPs +
   expression; intronic/intergenic linked variants in the 24 kb window
   are unobserved. MRPL30 SNP999 is in LD with the codon (r=-0.64 on
   posterior dosages), so MITD1-vs-MRPL30 separation is intrinsically
   weak at this n even if an association existed.
5. Analyst saw pilot summaries before final design; selection rule was
   fixed before any genotype-scar association was computed, counting
   was blinded by hash code.
6. Marginal-likelihood latent-genotype model rejected pre-unblinding
   (anti-conservative under overdispersion; DEVIATIONS 12).

## Files
HEN_REPORT.md; results/{metadata_audit.md, DEVIATIONS.md, per_sample.tsv,
model_tables.md, models.json, snp_sites.tsv, download_log.tsv,
analysis_birds.tsv, final_birds.tsv, principal_tx.tsv, locus_info.json,
sim_validation.json, analysis_stdout.log, fetch25.log, orchestrate.log};
code/{build_reference, fetch, fetch_batches, orchestrate, run_one,
detect_hen, filter_hen, locus_pileup, simulate_hen, analysis,
power_sim}.py/sh. Per-bird events/filtered TSVs and locus pileup JSONs
in results/ under blinded codes.
