# Deviations / adaptations — hen arm (Phase 2)
Frozen human detector: phase0/code/detect2.py + filter_events.py.
Adaptations, all documented here; motif definitions, anchor/flank rules,
primary filter (intra-exon >=5 nt from exon ends, MAPQ>=20, microhomology
<=2, not annotated junction, >5 nt from known exon boundary) UNCHANGED.

1. Reference: chicken Ensembl 116 GRCg7b principal transcripts (longest
   protein-coding per gene, 17,007 genes, 56.7 Mb) instead of GENCODE v44
   human (19,702 genes, 75.1 Mb). Exons/junctions/boundaries rebuilt from
   Ensembl 116 GTF with phase0 build logic (255,142 annotated junctions).
2. minimap2 2.28 `-x sr -a --secondary=no` vs prebuilt .mmi index of the
   same principal_tx.fa (phase0/1 mapped vs .fa; index identical content).
   SAM piped to detector stdin, never stored (phase1 stored then deleted).
3. Detector additions (no count changes): MRPL30 primary/MAPQ20 counts;
   MITD1/MRPL30 MAPQ20 counts; cut-site bases (cut1_prev/cut2_prev/
   cut1_next/cut2_next) per event; MITD1+MRPL30 pileup (primary MAPQ>=20,
   base qual>=20) sidecar JSON. Validated: synthetic symmetry on chicken
   transcripts (results/sim_validation.json: scar-only 719/2000, control
   734/2000, plain FPR 0/20,000, other misclassified 38 scar vs 42 control).
4. Genotyping from RNA-seq pileup (no public genotype file; WGS PRJNA980845
   infeasible under cap — see metadata_audit.md). Two-pass design:
   locus-only alignment (MITD1+MRPL30 principal tx) at 1.25M pairs/bird for
   codon pileup/SNP discovery; full-reference scar counting at first
   500k pairs/bird. Locus-only pileup validated on pilot bird 1 vs
   full-reference pileup: codon counts identical (970:A 1/1); locus pass
   maps ~12-19% more MITD1/MRPL30 reads (reads whose best full-reference
   hit is elsewhere / supplementary), so expression uses full-pass counts;
   locus pass used only for allele counts. Extra alt-site cluster in
   MRPL30 (tx 1514-1549) in locus pass only — SNP discovery therefore
   requires pooled support across birds and is flagged as locus-pass-based.
5. Sample subset: 35 of 655 birds, deterministic outcome-blind rule
   (sorted run accession, every 33rd union pilot every 41st), because
   (a) 12 GB cap: full 655 at genotype-callable depth impossible
   (codon coverage ~1 read/500k pairs; observed transfer ~200 B/pair
   both mates, so 655 birds x 1.25M pairs ~ 164 GB, and even 655 x 500k
   pairs ~ 66 GB), (b) counting CPU ~6 CPU-min per 500k pairs.
   Depth fraction: scar 500k/~11.0M median pairs = 4.5% of a run;
   locus/genotype 1.25M pairs = 11% of a run. An initial 2M-pair fetch
   for 35 birds was stopped after ~5 min when transfer arithmetic showed
   it would exceed the cap (~0.3 GB prefixes retained and reused). First-N pairs (order bias
   limitation, as Phase 0/1).
6. Blinding: sample codes = truncated SHA256(salt:run_accession);
   counting under codes; genotype merged after counting. Analyst (this
   agent) necessarily saw pilot bird 1 summary before final design;
   selection rule was fixed before any genotype-scar association computed.
7. Models: Poisson/NB GLM implemented in scipy (no statsmodels on VM),
   quasi-Poisson dispersion scaling + permutation p-values; genotype as
   posterior dosage / posterior class probabilities (EM allele frequency,
   1% allele error) plus hard-call sensitivity. Phase 1 used NB with
   F-calibrated profile CI at n=6; here n=35, quasi-Poisson + permutation
   is the stated equivalent.
8. No mycoplasma screen (chicken duodenum; Phase 0/1 human cell lines).
   No cell-cycle covariate (not frozen for hen arm).
9. Scar depth reduced 500k -> 150k pairs/bird mid-run (2026-12-22 ~03:00 UTC)
   due to CPU contention (minimap2 ~0.24 CPU share; 500k pairs ~48 min
   wall/bird). Birds H2f3fbe32a9 and H75f145f604 counted at 500k pairs;
   all others 150k pairs. Offset (log mapped MAPQ>=20) handles depth
   heterogeneity; depth per bird recorded via reads_seen. Scar events
   expected ~19/bird at pilot rate. Locus/genotype depth unchanged 1.25M.
10. Design change 2026-12-22 ~03:20 UTC (restart resume; feasibility only,
    no genotype-scar association computed yet): pilot locus pileups (5 birds)
    showed codon-970 coverage 0,0,1,1,1 reads at 1.25M pairs (mean 0.6/bird;
    MITD1 low expression, codon in low-coverage transcript region), so
    35 birds x 1.25M pairs has simulated power ~0.73 (scar 150k pairs) for
    hom-alt RR 0.22 at AF 0.5 with posterior-dosage regression. Reallocated
    remaining download budget (~7.8 GB of ~12 GB cap; 3.91 GB logged +
    ~0.28 GB unlogged partial prefixes/reference) to depth: analysis set =
    first 25 birds in final_birds.tsv order (deterministic, outcome-blind;
    results/analysis_birds.tsv), 9 already fetched at 1.25M pairs +
    next 16 fetched at 2.5M pairs (expected codon cov ~1.2/bird), scar
    counting first 300k pairs/bird (H2f3fbe32a9 already counted at 500k
    pairs, H75f145f604 at 166,667 pairs — correction to item 9, which
    misstated H75f145f604 as 500k; offset handles depth). Simulated power
    ~0.86 unconditioned, ~0.84 conditioning on uncorrelated MRPL30 SNP,
    ~0.75 if MRPL30 SNP dosage correlates r=0.5 with MITD1 dosage
    (code/power_sim.py). Expression conditioning uses locus-pass counts
    (full fetched depth; correction to item 4), full-pass CPM also reported.
11. SNP-discovery artefact guard: candidate sites must additionally have
    alt reads in >=3 birds and ref reads in >=3 birds (locus-pass mismatch
    clusters e.g. MRPL30 tx1514-1549 otherwise pass pooled thresholds).
12. Marginal-likelihood (latent-genotype mixture) model considered and
    REJECTED before unblinding: in simulation it is calibrated under exact
    Poisson but catastrophically anti-conservative under bird-level
    overdispersion (null rejection 94% at gamma frailty var 0.05), because
    scar counts themselves inform latent genotype. Posterior-dosage
    regression (genotype from codon reads only) retained as primary.
13. VM restarts killed fetch/orchestrate three times (2026-12-22 ~03:13,
    ~05:05, ~07:03 UTC). All completed locus/scar JSONs validated after
    each kill; in-flight birds redone from retained FASTQs/prefixes, no
    completed counting repeated. Download log therefore undercounts
    transfer: 8.02 GB logged + ~1.39 GB batch-2 mates completed pre-kill
    (fetch25.log) + ~0.76 GB partial prefixes later reused + ~0.28 GB
    initial prefixes/reference = ~10.5 GB total, within ~12 GB cap.
14. Exploratory SNP-dosage models (all discovered sites, scar+control)
    added after primary models; post-hoc, 28 tests, no multiplicity
    control. EM codon AF 0.815 with alt:ref reads 37:8 is anomalous vs
    AF~0.5 implied by claim bar counts — possible allele-specific
    expression favouring Asn allele or high Asn AF in this line; RNA
    genotypes cannot distinguish. Stated as limitation, not adjusted.
