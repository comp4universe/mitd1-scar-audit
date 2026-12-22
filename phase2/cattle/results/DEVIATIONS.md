# Deviations / adaptations from frozen human detector (Phase 0/1)

1. Reference: Ensembl release 116 Bos taurus ARS-UCD2.0 cDNA + GTF
   (current Ensembl assembly; task named ARS-UCD1.2/1.3 — rs208291276
   source note says EVA data remapped to ARS-UCD1.3, Ensembl 116 maps it
   to ARS-UCD2.0 chr11:4,320,929; coordinates reported on ARS-UCD2.0).
   Principal transcript = longest protein_coding transcript per gene
   (phase0 rule unchanged): 20,601 genes, 58.9 Mb. MITD1 principal
   ENSBTAT00000005179.5 (1,487 nt, only protein_coding transcript);
   MRPL30 principal ENSBTAT00000005183.7 (1,153 nt, only one).
2. Detector code: detect2.py copied to code/detect_bovine.py; motif
   classes, anchors, flank, deletion range, microhomology, MAPQ and
   candidate rules UNCHANGED. Additions only: bovine paths, MRPL30 read
   count, read-level pileup over MITD1/MRPL30 principal transcripts and
   fragment-level pileup (mates deduplicated) for RNA genotype calling.
   SAM SEQ used reference-sense as in detect2.
3. Filter: filter_events.py copied to code/filter_events_bovine.py;
   primary-event definition UNCHANGED (intra-exon >=5 nt from principal
   exon ends, MAPQ>=20, microhomology<=2, not annotated junction,
   >5 genomic nt from any known exon boundary of the gene), bovine
   annotation (275,616 annotated junctions).
4. Simulation: simulate.py copied to code/simulate_bovine.py, bovine
   principal transcripts, same seed/classes/counts. Result
   results/sim_validation.json.
5. Depth: deterministic first-N pairs streamed from ENA FASTQ (same
   first-N limitation as Phase 0/1). SRP726461: one run per sample
   (first by run accession; samples split over 3-4 runs) — see report.
6. Genotypes: no genotype fields in ENA/BioSample metadata checked;
   MITD1/MRPL30 genotypes called from RNA-seq pileup (error model in
   report). Scar counting on hashed sample codes; genotype merge after
   counting.
7. Two-tier depth (adopted 2026-12-22 after pilot/full-depth timing):
   full-depth scar counting for 40 samples was CPU-infeasible under
   shared VM load (11-22 min/sample wall at 900k-1.6M pairs; minimap2
   processes also died silently under memory contention in an early
   2-worker attempt, producing partial counts that were discarded;
   reads_seen validation added). Final: scar/control counting at
   first 300k pairs/sample (full principal reference, frozen detector)
   + genotype pileup at full fetched depth (900k/900k/1.6M/1.6M pairs
   by study) via locus-only alignment to MITD1+MRPL30 principal
   transcripts (code/pileup_locus.py, same pileup logic; validated on
   one sample: MITD1 reads and codon pileup identical to full-reference
   alignment, MRPL30 locus reads inflated 55 vs 26 so MRPL30 expression
   taken from full-reference 300k counting, not locus).
   Detector speed change (slice-equality pre-check) validated
   identical events/summary on synthetic data.
