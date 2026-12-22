# Phase 2 cattle arm — MITD1 scar association conditioned on MRPL30
Date: 2026-12-22. Public data only; no accounts/payment/submissions/outreach.
Labels: VERIFIED = computed here; REPORTED = conjecture page/metadata.

## Verdict — INCONCLUSIVE / no association detected in this subset;
conditioning on MRPL30 changes nothing because there is no detectable
MITD1 signal to explain (VERIFIED, results/model_table.tsv)
40 samples (SRP726461 16, SRP659851 10, SRP683619 7, SRP694078 7;
SRP744228 dropped, below), scar counting first 300k pairs/sample,
genotype pileup 900k-1.6M pairs/sample. MITD1 Lys246Gln posterior
dosage (RNA-called): scar RR/copy 0.98 [0.72, 1.34], p=0.88
(NB2, study fixed effects, offset log mapped MAPQ>=20; 271 scar
events). Adding MRPL30 expression: RR 0.99 [0.72, 1.37], p=0.96;
MRPL30 expression coefficient -0.05 per log1p(RPM). No MRPL30 (or
MITD1) coding variant was RNA-discoverable in >=3 samples
(results/discovered_variants.tsv), so MRPL30-variant conditioning
was not possible. Control motif RR 0.95 [0.86, 1.04]. The claimed
RR 0.67 lies just below our CI, but RNA genotype depth was very low
(codon fragment depth median 2, range 0-6; hard calls 3/40), so
dosage measurement error attenuates toward 1 and this subset does
NOT refute the reported association; equally it provides no support
for it and no evidence that MRPL30 explains it. Phase 1 human-cell
refutation stands regardless.

## Context
Phase 1 REFUTED general human-cell MITD1 dependence in 786-O
(RR 1.02 [0.772,1.353]). This arm tests whether the cattle genetic
association survives conditioning on neighbouring MRPL30; it cannot
overturn Phase 1. REPORTED claim: cattle MITD1 Lys247Gln (human
numbering) scar RR 0.67/copy [0.57,0.80], control junctions 1.05;
203 cows SRP726461 + retest 127 samples SRP659851 (40), SRP683619 (40),
SRP744228 (31), SRP694078 (16); linked variants incl. MRPL30 possible,
not confirmed in 1/4 retest studies.

## Metadata / feasibility audit (VERIFIED, results/metadata_audit.tsv)
ENA filereport, 2026-12-22. All blood RNA-seq, paired 150/151 bp.
- SRP726461 (PRJNA1511643, GSE343491): 731 runs, 203 samples
  (3-4 runs/sample), NovaSeq X, cDNA, median 51.1M pairs/sample,
  1,466 GB FASTQ total. Maternal whole blood, Holstein/crossbred,
  control/LOS/stillbirth/abortion groups.
- SRP659851 (PRJNA1397547): 40 runs/samples, NovaSeq 6000, RANDOM
  selection, median 24.1M pairs, 215 GB. Blood, Holstein.
- SRP683619 (PRJNA1433689): 80 runs = 40 RNA-seq (NovaSeq 6000, cDNA,
  median 21.9M pairs, 128 GB) + 40 fecal rRNA amplicon (excluded).
  Dairy cow peripheral blood, Holstein.
- SRP744228 (PRJNA1542329): 31 runs/samples, NovaSeq X Plus, PolyA,
  median 20.9M pairs, 43 GB. Newborn calf whole blood.
- SRP694078 (PRJNA1431336): 16 runs/samples, NovaSeq 6000, cDNA,
  median 23.1M pairs, 54 GB. Multiparous Holstein whole blood.
No genotype fields in ENA metadata or BioSample attributes checked
(1 sample/study); genotypes must be called from RNA-seq reads.

## Variant identification (VERIFIED)
Human MITD1 canonical protein 249 aa, Lys247 codon AAA. Bovine MITD1
ENSBTAG00000003970, ARS-UCD2.0 chr11:4,320,182-4,336,803 strand -,
transcript ENSBTAT00000005179.5 (1,487 nt), protein 248 aa.
Alignment: human Lys247 = bovine Lys246 (HTK motif), codon AAA at
transcript bases 739-741 (0-based). rs208291276 chr11:4,320,929 T>G
genomic = transcript A>C, AAA>CAA Lys246Gln (bovine) = Lys247Gln
(human numbering). No MAF in Ensembl/EVA.
MRPL30 ENSBTAG00000038949 chr11:4,336,462-4,351,720 strand +,
transcript ENSBTAT00000005183.7, protein 161 aa; head-to-head with
MITD1, codon ~16 kb from MRPL30 start. Many rare MRPL30 missense
variants in Ensembl, none with MAF, no specific linked variant
identifiable a priori: conditioning on MRPL30 expression + any
RNA-discovered MRPL30 coding variants (limitation stated).

## Reference / detector
Ensembl 116 ARS-UCD2.0 principal transcripts (longest protein-coding
per gene, phase0 rule): 20,601 genes, 58.9 Mb; MITD1/MRPL30 principal
= their only protein-coding transcripts. Frozen detector logic
unchanged (results/DEVIATIONS.md); additions: MRPL30 counts,
fragment-level pileup for genotype calling, one validated
identical-output speed change. Synthetic check (27k reads, bovine
transcripts): scar primary sensitivity 751/2000 (37.6%), control
797/2000 (39.9%), plain FPR 0/20,000, chimera 0/1,000,
other-motif misclassified scar 42 vs control 45 — motif-symmetric.

## Pilot / depth decision (VERIFIED, results/pilot_and_feasibility.md)
SRP726461 pilot 400k pairs: mapped MAPQ>=20 584,580; scar 15.4/M,
control 65.0/M; MITD1 reads 18, MRPL30 17; codon fragment depth 2
(~5/1M pairs). K-mer expression probe per 400k pairs (MITD1/MRPL30
hits): SRP726461 91/85, SRP659851 138/43, SRP683619 33/26,
SRP694078 30/25, SRP744228 0/0 in two samples (HBA 62% of MAPQ>=20
reads; newborn-calf globin-dominated) — SRP744228 genotype calling
infeasible at any reasonable depth, study dropped with numbers.
Design (final, two-tier; DEVIATIONS.md item 7): 40 samples evenly
spaced by sample accession within study, first run per sample
(SRP726461 16, SRP659851 10, SRP683619 7, SRP694078 7). Scar/control
counting first 300k pairs/sample (1.2-2.4% of selected run) full
principal reference; genotype pileup at 900k pairs (SRP726461/
SRP659851, 3.7-7.1% of run; ~1.8% of SRP726461 sample total) or
1.6M pairs (SRP683619/SRP694078, 6.2-8.0% of run) locus alignment.
Hashed codes during counting, genotypes merged after. Posterior
expected dosage primary (fragment pileup, error e=0.01, EM allele
freq, Hardy-Weinberg prior; code/analyse.py); hard calls
(depth>=6, posterior>=0.90) sensitivity — only 3/40, not modelled.

## Results (VERIFIED, results/per_sample.tsv, model_table.tsv, models.json)
Counting: 40/40 samples reads_seen=600,000 (300k pairs); mapped
MAPQ>=20 total 18.08M; scar 271 events (15.0/M), control 1,510
(83.5/M), both 79, other 2,984 — scar class well below control-motif
background in cattle blood, as in pilot. Median scar/M by study:
SRP726461 16.0, SRP659851 17.7, SRP683619 8.9, SRP694078 23.4;
control/M medians 74-84.
Genotypes: codon fragment depth median 2 (0:3, 1:7, 2:11, 3:9, 4:5,
5:2, 6:3 samples); alt fragments 39, ref 65; EM alt freq 0.39;
posterior dosage SD 0.63 (variance 0.39 vs 0.48 under HW at p=0.39,
so shrinkage alone implies only modest attenuation, but allele-
specific expression / study structure are uncontrolled). Mean dosage
by study 0.53 (SRP659851) to 1.01 (SRP683619). Hard calls 3/40.
MRPL30 expression median RPM by study 4.3-15.7 (300k counting; 4
samples 0 MRPL30 reads); corr(dosage, log MRPL30 RPM)=0.10.
Models (NB2, study FE, offset log mapped; profile CI):
- scar unconditioned RR 0.977 [0.716, 1.335] p=0.878 alpha=0.157
- scar +MRPL30 expr RR 0.993 [0.723, 1.368] p=0.963 alpha=0.155
- control unconditioned RR 0.947 [0.860, 1.044] p=0.269
- control +MRPL30 expr RR 0.948 [0.859, 1.046] p=0.279
- both RR 0.699 [0.439, 1.103]; other RR 1.061 [0.983, 1.145]
Per-study scar RR: SRP726461 0.62 [0.34, 1.08] (n=16, 121 events),
SRP659851 1.00 [0.67, 1.46] (n=10, 69), SRP683619 1.35 [0.64, 3.11]
(n=7, 24), SRP694078 1.62 [0.70, 3.92] (n=7, 57) — signs heterogeneous,
every CI includes 1; per-study control RR 0.83-1.02, all include 1.
No discovered coding variant in MITD1 CDS or MRPL30 CDS met
alt>=2 fragments, alt frac>=0.2, depth>=4 in >=3 samples, so no
MRPL30-variant conditioning / LD estimate was possible at this depth.
Downloads: final FASTQ transfer estimated 7.23 GB (manifest
est_transfer_MB) + ~0.7 GB pilot/probe + 52 MB reference/metadata +
retries; total estimated <9.5 GB, under 12 GB cap
(results/download_log.md; per-attempt URLs in
data/final/download_log.txt).

## Limitations
First-N subsample; principal-transcript reference; scar class below
control-motif background in cattle blood (no scar excess); RNA
genotype depth low (dosage measurement error attenuates RR toward 1);
MRPL30 expression noisy at these depths, MRPL30 coding-variant
conditioning limited to RNA-discoverable variants; breed/population
structure uncontrolled beyond study fixed effects; SRP744228 dropped;
subset of each study counted (depth fractions in per_sample.tsv).
Phase 1 human-cell refutation stands regardless of this arm.

## Files
CATTLE_REPORT.md; results/metadata_audit.tsv, pilot_and_feasibility.md,
DEVIATIONS.md, download_log.md, final_manifest.tsv, per_sample.tsv,
model_table.tsv, models.json, discovered_variants.tsv,
sim_validation.json, ena_*.tsv, ensembl_*.json;
code/build_reference_bovine.py, detect_bovine.py,
filter_events_bovine.py, simulate_bovine.py, kmer_probe.py,
fetch_one.sh, count_one.sh, run_pipeline.sh, pileup_locus.py,
count_tier.sh, analyse.py;
data/ref/ (Ensembl cDNA/GTF, principal_tx.fa/.mmi, annotation JSONs),
data/final/ (subsampled FASTQs, events, summaries, download_log.txt,
sha256.txt), data/pilot/.
