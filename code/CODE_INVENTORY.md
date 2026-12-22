# Code inventory (Track A) — frozen copies, unmodified
Copied 2026-12-22 from `../phase0/code/` (12 files) and `../phase1/code/`
(8 files) into `code/phase0/`, `code/phase1/`; `__pycache__/` excluded.
`SHA256SUMS.txt` (paths relative to `code/`); every copy verified byte-identical
to its source by sha256 after copying (20/20, 0 mismatches). No code modified.
Note: scripts hardcode `~/workspace/anthropic-conjectures-astra/phase0|phase1`
BASE paths (except blind.py/download.py, which resolve relative to the script),
so reruns must recreate that layout or edit copies — originals untouched here.

## phase0/ (detector + Phase 0 analysis)
| file | purpose | parameters/defaults (from source) | seeds |
|---|---|---|---|
| build_reference.py | principal_tx.fa + principal_tx.tsv from GENCODE v44 | longest protein_coding tx/gene; src data/gencode.v44.transcripts.fa.gz | none |
| build_exons.py | exons.json transcript-coord exon intervals | Ensembl 110 GTF; principal list from results/principal_tx.tsv | none |
| build_junctions.py | annotated_junctions.json, gene_boundaries.json, principal_exons_genomic.json | all Ensembl 110 transcripts | none |
| detect.py | detector v1 (superseded; CIGAR-D + split events) | --sam/--sample/--events-out/--summary-out required; --ref default data/principal_tx.fa; --exons default data/exons.json; del>=5, segments>=25nt, MAPQ>=10 in docstring filter | none |
| detect2.py | FROZEN detector v2 used Phase 0+1 | same CLI/defaults as detect.py; K=16 anchors step 16; candidates soft-clip>=20/supplementary/CIGAR D>=5/NM>=8; exact flanks>=15nt; del 5-5000; intra-exon>=5nt from exon ends; summary counts MAPQ>=20, mh<=2 | none (deterministic) |
| filter_events.py | primary filter + rates/unique sites | --events/--summary/--out-prefix required; primary = intra_exon=1, MAPQ>=20, microhomology<=2, not annotated junction, cuts >5nt from known gene exon boundaries | none |
| simulate.py | synthetic validation reads+truth | random.seed(20261220); N plain 20000/scar 2000/control 2000/other 2000/chimera 1000; 150bp, 0.5% subst errors, del log-uniform 10-1000, flank>=30nt, tx length>=1500 length-weighted, reads shuffled | 20261220 (fixed) |
| aggregate.py | T24 aggregate ratios vs NC/BLANK | labels BLANK,NC,MITD1si1/2/3; log-method 95% CI (1.96); del thresholds 5/20/50 | none |
| power.py | Poisson power/MDRR audit | alpha=0.05 two-sided exact Poisson; RR grid 0.05-1.00 step 0.01; power>=0.80; scipy.stats.poisson | none |
| fetch_subsample.sh | stream first 3M pairs T24 from ENA | head -n 12000000 lines/mate, gzip -1, validate 12M lines, writes subsample_sha256.txt; BLANK/NC path actually used (si via .sra) | none |
| fetch_range.sh | range-download variant (UNUSED per PHASE0_REPORT) | TARGET=520000000 compressed bytes/mate, curl range, extract 12M lines | none |
| run_t24.sh | align+detect+filter one T24 sample | args LABEL RUN; minimap2 -x sr -a -t 4 --secondary=no; detect2.py; filter_events.py | none |

## phase1/ (blinding, download, counting, model)
| file | purpose | parameters/defaults (from source) | seeds |
|---|---|---|---|
| blind.py | assign P1-P6 / GA-GB, write blinding_key.json (chmod 600) + blinded_manifest.tsv | reads results/runs.tsv primary_phase1=true (assert 6, 3+3); refuses overwrite key | fresh secrets.randbits(63) per run; seed stored ONLY in blinding_key.json (not copied here); group assignment sha256(seed:condition) order |
| download.py | first 6M pairs/sample from ENA under blinded names | N_PAIRS=6_000_000, LINES=24_000_000, CHUNK=32MiB range chunks size-verified/retried, headers @CODE.counter, gzip -1 -n, validates lines+sha256, writes download_log.md + manifest columns | none |
| run_one_blinded.sh | frozen counting for one code | arg CODE; minimap2 -x sr -a -t 4 --secondary=no vs phase0 principal_tx.fa; phase0 detect2.py + filter_events.py unchanged; gene_counts_junction.py; mycoplasma mate1 minimap2 -x sr --secondary=no vs CP003914, per-million = count/6; SAM deleted after (cleanup log) | none |
| gene_counts_junction.py | QC gene counts + exon-boundary-spanning (not frozen detector) | args SAM CODE OUT_TSV OUT_JSON; primary MAPQ>=20; boundary span pos0<b<pos0+ref_span, flank>=10 variant | none |
| build_blinded_summary.py | blinded_summary.tsv with cross-checks | asserts filtered_summary/qc/gene-count sums agree, recounts primary events + top scar gene | none |
| make_model_input.py | primary-events-only tables + model_input_blinded.tsv | filtered.tsv rows primary==1; asserts count = scar+control+both+other summary total | none |
| primary_model.py | NB2 primary/secondary/sensitivity models, validation sims, self-test (~1719 lines) | --input/--outdir; --covariate-policy {prereg,design}; --no-cross-check; --self-test; --validate; --sims default 500; --seed default 20261221; ALPHA_LEVEL=0.05; LOG_ALPHA_BOUNDS=(-12,log 5); BETA_BOUND=30; offset log(mapped_primary_mapq20); F-calibrated profile CI primary, chi2/Wald/Poisson/quasi-Poisson reported; BH over secondary family | validation rng default_rng(20261221); self-test rng default_rng(7); model fit deterministic |
| unblind_and_sensitivity.py | per_sample_unblinded.tsv + cell-cycle sensitivity | S markers MCM2,MCM5,PCNA,RRM2,TYMS; G2/M TOP2A,MKI67,CCNB1,CDK1,BIRC5 (chosen post-unblinding); mean log1p CPM; imports primary_model.fit_count_model | none |

## Assumptions / caveats in code
- Principal-transcript-only reference; intra-exon/boundary filters stricter
  than Anthropic's stated method (absolute rates not comparable).
- detect.py v1 retained for provenance; results used detect2.py + filter_events.py.
- No duplicate/UMI handling (bulk, no UMIs); first-N subsample assumed
  exchangeable across conditions (order bias untestable).
- primary_model.py never reads the blinding key; both RR orientations reported.
- Dependencies: stdlib + numpy/scipy (power.py, primary_model.py),
  statsmodels cross-check + pandas in phase1/.venv_model (see ENVIRONMENT.md);
  minimap2 2.28, sra-tools 3.1.1, curl/gzip/awk in shell scripts.
