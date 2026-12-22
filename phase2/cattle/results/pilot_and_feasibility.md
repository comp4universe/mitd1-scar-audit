# Pilot / feasibility (2026-12-22)

## Variant identification (VERIFIED from Ensembl 116 / EVA)
- Human MITD1 canonical ENSP00000289359, 249 aa; Lys247 codon AAA.
- Bovine MITD1 ENSBTAG00000003970, ARS-UCD2.0 chr11:4,320,182-4,336,803,
  strand -, single protein-coding transcript ENSBTAT00000005179.5
  (1,487 nt), protein ENSBTAP00000005179.3, 248 aa.
- Pairwise alignment: human Lys247 <-> bovine Lys246 (motif HTK;
  human ...FHKKHTKNI, bovine ...FHNKHTKKI). Bovine Lys246 codon AAA,
  transcript (0-based) bases 739-741, genomic bases 4,320,929/28/27.
- rs208291276 chr11:4,320,929 T>G (genomic) = transcript A>C,
  AAA->CAA, Lys246Gln bovine = Lys247Gln human numbering. EVA source,
  no MAF in Ensembl. This is the only missense variant at that codon
  base in Ensembl variation overlap.
- MRPL30 ENSBTAG00000038949, chr11:4,336,462-4,351,720, strand +,
  transcript ENSBTAT00000005183.7 (1,153 nt), protein 161 aa.
  Gene bodies overlap by ~340 bp at MITD1 5' end / MRPL30 5' end
  (head-to-head); MITD1 codon is ~16 kb from MRPL30 start.
  Ensembl lists many rare MRPL30 missense variants, none with MAF;
  no specific linked MRPL30 variant identifiable a priori ->
  condition on MRPL30 expression + RNA-discovered coding variants.

## Genotype availability
ENA filereport metadata for all 5 SRPs + BioSample attributes checked
(1 sample/study): no genotype fields. Genotypes must be called from
RNA-seq reads.

## Pilot counting (SRP726461 sample SAMN62365514, first 400k pairs)
Mapped MAPQ>=20 584,580/800,000 reads; scar 9 events 15.4/M,
control 38 events 65.0/M, both 1.7/M, other 135.1/M.
MITD1 reads 18, MRPL30 reads 17 per 400k pairs.
Codon fragment depth 2 (both ref). => ~5 codon fragments / 1M pairs.

## Expression probe (k-mer hits per 400k pairs, 1 sample/study;
## SRP726461 calibration MITD1 91 hits = 18 mapped reads, MRPL30 85 = 17)
- SRP726461 MITD1 91, MRPL30 85
- SRP659851 MITD1 138, MRPL30 43
- SRP683619 MITD1 33, MRPL30 26
- SRP694078 MITD1 30, MRPL30 25
- SRP744228 MITD1 0, MRPL30 0 (two samples; HBA = 62% of MAPQ>=20
  reads in SRR41238651 first 200k pairs; newborn-calf globin-dominated,
  no globin depletion evident) -> genotype infeasible, study dropped.
  Also SRR41238675_2.fastq.gz broken on ENA mirror (301 to directory
  listing) at check time.

## Design chosen
40 samples: SRP726461 16 x 900k pairs, SRP659851 10 x 900k,
SRP683619 7 x 1.6M, SRP694078 7 x 1.6M. Evenly spaced by sample
accession; first run per sample (SRP726461 samples split over 3-4 runs;
depth fraction vs run ~5-6%, vs sample total ~1.8%).
Expected codon fragment depth ~4.5 / ~6.8 / ~3.2 / ~3.1.
Hard genotype calls will be sparse; primary analysis uses posterior
expected dosage from genotype likelihoods (e=0.01, EM allele freq),
hard-call sensitivity. Attenuation toward null expected and stated.
Estimated transfer 7.23 GB for final counting + ~1.5 GB pilot/probe/
reference/retries, under 12 GB cap.
