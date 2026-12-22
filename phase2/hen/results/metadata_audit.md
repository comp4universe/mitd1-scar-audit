# SRP490144 metadata / feasibility audit (hen arm)
Date: 2026-12-22. Sources: ENA portal API filereport (data/ena_runs.tsv,
data/ena_wgs_runs.tsv), NCBI BioSample SAMN39974535, Lan et al. Microbiome
2025;13:62 (PMC11871680), Ensembl REST release 116.

## RNA-seq runs
- 655 runs / 655 samples / 655 unique aliases (duodenum_XXXX), all Gallus
  gallus, RNA-Seq, TRANSCRIPTOMIC, PAIRED, Illumina NovaSeq 6000,
  adult female duodenum (experiment title, all 655).
- Read length 150 bp both mates (base_count/read_count = 300/pair exactly).
- Pairs/run: median 11.02M, IQR 10.41–11.78M, min 9.52M, max 27.32M.
  Total 7.41B pairs; total FASTQ.gz 1.96 TB (median 2.99 GB/run).
- Study PRJNA1077588 / SRP490144 "Gallus gallus duodenal transcriptome",
  China Agricultural University, first public 2024-05-11.
- BioSample example SAMN39974535 (duodenum_414): breed Rhode Island Red,
  age 90 weeks, sex female, tissue duodenum mucosa, collection 2019-08,
  China:Beijing. No genotype attributes in BioSample metadata.
- Paper: 705 hens cohort (pure Rhode Island Red line); 655 duodenal mucosal
  transcriptomes (matches 655 runs), 680 hepatic, WGS from liver.
  Conjecture page says 653 hens / 393-bird scan / 349 in hom-alt+noncarrier
  bars: 653 vs 655 discrepancy is 2 birds (presumably QC/genotype
  exclusions by Anthropic; not verifiable from metadata).

## Genotype availability
- No MITD1 Asp213Asn or MRPL30 genotypes in ENA/BioSample metadata; no
  public genotype/VCF file found in the paper's data-availability statement.
- WGS raw reads ARE public: PRJNA980845, 683 runs, aliases g-XXXX
  (number matches duodenum_XXXX bird IDs, to be verified per bird),
  median 4.29 GB FASTQ.gz/run, 2.40 TB total. Genotyping one locus from
  WGS would require downloading essentially whole genomes (no server-side
  locus filter) — infeasible under the ~12 GB arm cap (683 birds) and even
  for a 16-bird subset (~69 GB).
- Therefore genotypes must be called from the RNA-seq reads themselves
  (targeted pileup at the codon), subject to MITD1 expression/coverage —
  measured in pilot. Allele-specific expression / RNA editing are stated
  error sources; homozygote calls are robust to ASE, heterozygote calls
  require adequate depth (error model in report).

## Locus (Ensembl 116, GRCg7b bGalGal1.mat.broiler)
- MITD1 ENSGALG00010015816, chr1:132,613,244–132,617,613, minus strand.
  Principal (longest protein-coding) transcript ENSGALT00010038087.1,
  2,388 nt, 250-aa protein; Asp213 in this numbering (canonical
  ENSGALT00010038082.1 is 252 aa, same residue = Asp215).
  Codon 213 = GAT at transcript pos 971–973 (1-based), genomic
  chr1:132,614,748–132,614,746 (minus strand). Asp213Asn = GAT→AAT,
  transcript G>A, genomic C>T at chr1:132,614,748. Known variant
  rs315438517 (EVA, alleles C/T, missense) at exactly this position —
  confirms identity. Transcript ref allele G (Asp), alt A (Asn).
- MRPL30 ENSGALG00010015813, chr1:132,606,805–132,623,411, PLUS strand —
  the gene span entirely encompasses MITD1 on the opposite strand.
  Principal transcript ENSGALT00010038074.1, 4,724 nt. Any "neighbouring
  MRPL30 variant" is therefore in/near the same 24 kb window; LD with
  rs315438517 in this line is unknown a priori and must be estimated from
  RNA pileup SNP discovery (common mismatch sites in MRPL30 transcript)
  plus MRPL30 expression conditioning.
- GRCg6a coordinates not used; all analysis on GRCg7b principal transcripts.
