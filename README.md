# MITD1 mRNA-scar study — reproducibility package

Preregistered, blinded reanalysis of Claude Conjecture #322 (MITD1 motif-
specific mRNA deletions): T24 replication (SRP278535, Phase 0) and 786-O
refutation/boundary condition (GSE214635/SRP400698, Phase 1), plus
Phase 2 cattle/hen genetic-association reanalysis conditioning on MRPL30:
INCONCLUSIVE in both species (cattle scar RR/copy 0.977 [0.716, 1.335];
hens RR/dosage 1.12 [0.69, 1.80]; neither association reproduced at
feasible public-data depth, MRPL30 conditioning moot, not a refutation of
the genetic claims — RNA-called genotypes too sparse). Computational
reanalysis of public data; no grant funding.

## Directory map
- `REPRODUCIBILITY_REPORT.md` — verdict first: REPRODUCED WITH FLAGS
- `manifest/` — data manifest (61 rows, hashes), environment, config
- `code/phase0/`, `code/phase1/` — frozen analysis code (byte-identical
  copies; verify with `cd code && sha256sum -c SHA256SUMS.txt`)
- `rerun/` — independent statistical rerun (fresh code) + spot-check
- `results/` — evaluation/ablation and statistical summaries
- `figures/` — exact manuscript data figures
- `phase2/` — cattle/hen reports, code and summary results (per-event
  tables, FASTQ/SAM and reference data excluded; blinding key excluded)
- `CITATION.cff`, `LICENSE` (MIT)

## Data (not redistributed here; public accessions)
- T24: SRP278535, runs SRR12504978–SRR12504982, first 3M pairs/sample
- 786-O: GSE214635 / SRP400698, GSM6613476–81, SRR21782182–87,
  first 6M pairs/sample, labels blinded during counting
- Reference: GENCODE v44 principal protein-coding transcripts (longest
  per gene, 19,702 genes); Ensembl GRCh38.110 junctions;
  Mycoplasma hyorhinis CP003914.1 for contamination QC
- Full URLs, sizes, checksums, subsampling protocol:
  `manifest/DATA_MANIFEST.tsv`

## Rerun commands
Statistical rerun from aggregates/event tables (minutes):
```
cd reproducibility
python3 rerun/rerun_stats.py
# writes rerun/REPORTED_VS_RERUN.tsv and rerun/rerun_results.json
```
Expected: 339/347 quantities match reported values within printed
rounding; primary 786-O scar RR 1.0217, F-CI [0.7719, 1.3525], p=0.837,
decision REFUTED. Tolerances: counts exact; rates/RRs ±0.001 at 3dp
except the 8 flagged last-digit items in `rerun/RERUN_REPORT.md`.

End-to-end spot-check, one sample FASTQ→counts (~15–100 min depending on
contention; requires minimap2 2.28 and on-disk FASTQ + principal_tx.fa):
```
bash rerun/spotcheck/run_spotcheck_P5.sh
# compare against phase1/results/P5_* — byte-identical expected
```
Expected P5: mapped MAPQ≥20 9,330,349; scar 72 (7.72/M); control 310
(33.22/M); MITD1 reads 59.

Full pipeline: `code/phase0/run_t24.sh` and `code/phase1/run_one_blinded.sh`
(note: scripts hardcode `~/workspace/anthropic-conjectures-astra/phase0|phase1`
BASE paths — adjust before running elsewhere; see manifest/ENVIRONMENT.md).

## Key parameters
Detector: minimap2 `-x sr -a --secondary=no`, exact-anchor junction
refinement, intra-exon cuts ≥5 nt from exon ends, MAPQ≥20,
microhomology ≤2, annotated junctions excluded. Model: NB2 count ~
group + offset(log mapped MAPQ≥20), F-calibrated profile CI, alpha=0.05.
Frozen decision rule: CONFIRMED if RR≤0.5, CI excludes 1, control null;
REFUTED if CI includes 1 and excludes ≤0.5; else INCONCLUSIVE.
Preregistration sha256:
507061820183919ce19533b6bc8bb34d500fbf14655198feccbd4a02c78af5be
(frozen locally 2026-12-21, not externally timestamped).
Seeds: synthetic simulation 20261220; model validation 20261221.

## Limitations
First-N subsampling order bias; single 786-O siRNA reagent (sequence
unverified); T24 n=1 per siRNA, mycoplasma-positive; run-time package
versions undocumented (see manifest/ENVIRONMENT.md).


## Repository contents note

Figure PDFs and the two largest spot-check event tables
(`rerun/spotcheck/P5_events.tsv`, `rerun/spotcheck/P5_filtered.tsv`, ~27 MB
combined) are not included in this repository snapshot; figure sources
(`figures/*.tex`, `figures/make_fig_public_data.py`, `figures/fig_public_data.tsv`)
and all code, manifests, model inputs/outputs and summary tables needed to
regenerate them are included. The blinding key/seed is intentionally not
included.
