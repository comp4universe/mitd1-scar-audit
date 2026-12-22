# MITD1 reproducibility spot-check (Track C): end-to-end rerun of P5

Date: 2026-12-22 (UTC times below; start 12:13 CST). No downloads, no accounts, no payment.
Public/on-disk data only.

## Verdict

**EXACT MATCH.** Every rerun output file is byte-identical (`cmp`) to the reported
original in `phase1/results/`: `P5_summary.json`, `P5_filtered_summary.json`,
`P5_qc.json`, `P5_mycoplasma.json`, `P5_events.tsv` (13,018,333 B),
`P5_filtered.tsv` (13,989,967 B), `P5_gene_counts.tsv`, `P5_mycoplasma.paf`, and the
three `*_print.json` stdout captures. The only differing files are the two minimap2
logs, and only in their timing/CPU-fraction fields (batch counts, index statistics,
version and CMD lines identical). The rerun SAM was 5,065,801,651 bytes — exactly the
byte count in the original `phase1/results/P5_cleanup.log` — and was deleted after
detector+gene counts, mirroring the original script (see `P5_cleanup.log` here).

## Sample chosen

P5, the smallest FASTQ pair of P1–P6:
`phase1/data/P5_1.fq.gz` 504,646,805 B + `P5_2.fq.gz` 515,278,333 B
= 1,019,925,138 B total (others 1,058,493,626–1,065,171,280 B).
Per `phase1/results/per_sample_unblinded.tsv`, P5 = GB / siMITD1 replicate 3,
SRR21782182 / GSM6613481 (identity fields taken from that table, not re-derived).
Input SHA-256: P5_1 `9e78226c640997d16bd47e5ab76c4a54e9fbe97335413b41a4a7be9e3b664e81`,
P5_2 `153c650f2a09b89df6f5b49fd3f7169520e51cc8b16d23144211cb775bbfa33f`,
`phase0/data/principal_tx.fa` `891913f9112de9f6cfcb91c1fbb32e48bc62a74672439cff0a0051a889878dc3`.
Code SHA-256: `detect2.py` `760aec92bda5a0d68d4d09848acd859a3bb5a31a8bf577b82a8fa8c66d57ecaa`,
`filter_events.py` `8cec8d288cc8175444f0dee0b8eebc0995bf55da645c0916c22af09d0698c5ac`,
`gene_counts_junction.py` `189e91ca44b63842b890e64ea74a2c979071c5d0096b47f86ada747a9bed500d`,
`run_one_blinded.sh` `3a15f844c7b3177a58a97e010b855761b57788dd6febd1007794026acf45094d`.
minimap2 2.28-r1209 (on-disk binary), Python 3.12.3.

## Commands (verbatim)

Replication of `phase1/code/run_one_blinded.sh` for CODE=P5, with the sole change
that every output path is redirected from `phase1/data/`+`phase1/results/` into
`reproducibility/rerun/spotcheck/` so originals are untouched. Saved as
`run_spotcheck_P5.sh` in this directory; run from `~/workspace/anthropic-conjectures-astra`:

```bash
time bash reproducibility/rerun/spotcheck/run_spotcheck_P5.sh 2>&1 | tee reproducibility/rerun/spotcheck/run.log
```

whose computational commands are exactly:

```bash
phase0/tools/minimap2-2.28_x64-linux/minimap2 -x sr -a -t 4 --secondary=no \
  phase0/data/principal_tx.fa phase1/data/P5_1.fq.gz phase1/data/P5_2.fq.gz \
  > reproducibility/rerun/spotcheck/P5.sam 2> reproducibility/rerun/spotcheck/P5_minimap2.log
python3 phase0/code/detect2.py --sam reproducibility/rerun/spotcheck/P5.sam --sample P5 \
  --events-out reproducibility/rerun/spotcheck/P5_events.tsv \
  --summary-out reproducibility/rerun/spotcheck/P5_summary.json \
  > reproducibility/rerun/spotcheck/P5_detect_print.json
python3 phase0/code/filter_events.py --events reproducibility/rerun/spotcheck/P5_events.tsv \
  --summary reproducibility/rerun/spotcheck/P5_summary.json \
  --out-prefix reproducibility/rerun/spotcheck/P5 \
  > reproducibility/rerun/spotcheck/P5_filtered_summary_print.json
python3 phase1/code/gene_counts_junction.py reproducibility/rerun/spotcheck/P5.sam P5 \
  reproducibility/rerun/spotcheck/P5_gene_counts.tsv reproducibility/rerun/spotcheck/P5_qc.json \
  > reproducibility/rerun/spotcheck/P5_qc_print.json
phase0/tools/minimap2-2.28_x64-linux/minimap2 -x sr -t 4 --secondary=no \
  phase0/data/mycoplasma_hyorhinis_CP003914.fa phase1/data/P5_1.fq.gz \
  > reproducibility/rerun/spotcheck/P5_mycoplasma.paf \
  2> reproducibility/rerun/spotcheck/P5_mycoplasma_minimap2.log
awk -v code=P5 'BEGIN{n=0;n20=0} {n++; if($12>=20)n20++} END{printf "{\"code\":\"%s\",\"mate1_reads\":6000000,\"mycoplasma_mapped_primary\":%d,\"mycoplasma_mapped_mapq20\":%d,\"mycoplasma_per_million_mate1\":%.2f,\"mycoplasma_mapq20_per_million_mate1\":%.2f}\n", code, n, n20, n/6, n20/6}' \
  reproducibility/rerun/spotcheck/P5_mycoplasma.paf \
  > reproducibility/rerun/spotcheck/P5_mycoplasma.json
rm reproducibility/rerun/spotcheck/P5.sam   # 5,065,801,651 B, after detector+gene counts
```

Interruption: a VM restart killed the first `detect2.py` attempt ~14 min in
(mapping already complete, SAM intact at 5,065,801,651 B). The remaining stages
were resumed from the detector with the identical commands above
(`resume_spotcheck_P5.sh`, `time bash … | tee -a …/run.log`) — the same resume
pattern recorded for P5 in `phase1/results/counting_log.md` on 2026-12-21.
Mapping was not redone.

## Counts: reported vs rerun (all identical)

From `phase1/results/P5_summary.json`, `P5_filtered_summary.json`, `P5_qc.json`,
`P5_mycoplasma.json`, and the P5 row of `per_sample_unblinded.tsv`:

| quantity | reported | rerun |
|---|---|---|
| reads_seen | 12,000,000 | 12,000,000 |
| mapped_primary | 9,832,007 | 9,832,007 |
| mapped_primary_mapq20 | 9,330,349 | 9,330,349 |
| unmapped | 2,167,993 | 2,167,993 |
| candidate_reads | 857,098 | 857,098 |
| MITD1 primary reads (mitd1_reads) | 59 | 59 |
| MITD1 MAPQ≥20 reads (mitd1_mapq20) | 56 | 56 |
| scar events del≥5 (primary) | 72 | 72 |
| scar per million mapped MAPQ≥20 | 7.72 | 7.72 |
| scar unique sites | 37 | 37 |
| control events del≥5 | 310 | 310 |
| control per million | 33.22 | 33.22 |
| both events del≥5 | 69 | 69 |
| both per million | 7.4 | 7.4 |
| other events del≥5 | 884 | 884 |
| other per million | 94.74 | 94.74 |
| scar/control/both/other del≥20 events | 25 / 285 / 51 / 532 | 25 / 285 / 51 / 532 |
| scar/control/both/other del≥50 events | 21 / 274 / 50 / 383 | 21 / 274 / 50 / 383 |
| exon-boundary-spanning per million MAPQ≥20 | 515898.6 | 515898.6 |
| genes_with_counts | 13,995 | 13,995 |
| mycoplasma mapped primary / MAPQ≥20 (mate1) | 570 / 24 | 570 / 24 |
| mycoplasma per million mate1 | 95.0 | 95.0 |
| SAM bytes | 5,065,801,651 | 5,065,801,651 |

All remaining fields of both summary JSONs (exactJ_* strata, intraexon/annotated
counts, unique-site rates) also match, since the files are byte-identical.
Rerun output SHA-256: `P5_summary.json`
`249b6e7f95aaebf6774e7b7a12e317d0305db6e9d5c191598effa3f15e4e4fda`,
`P5_filtered_summary.json`
`022f2951f286a7d4c6aa6936603a6d7846e67e5ad0898085c90927b8a4ac4aa0`,
`P5_qc.json` `903e02f1ae35c0cb94f22f5c7b130bdc74312fb3b95c767a6d630c1d69ee41ef`,
`P5_mycoplasma.json` `e871ffe84bc3b9bc549e579bdf746e91e12a2e5d5b2873930a0360dec63d0b59`,
`P5_events.tsv` `90dba667f7bc63833fb75eb741b3f56de985cd55e113382b34ed18e52324e801`,
`P5_filtered.tsv` `74d5536957f1126b055fd6578633a34dccc08ff492e2deaf69d7e6a243fddc8a`,
`P5_gene_counts.tsv` `ac0c4f7313961aceeffe14bd751a3b0c0b714ae5c578fd81bcaf1f29c0942a6e`.

Not re-derived here (outside `run_one_blinded.sh`): unblinding/identity fields,
pairs_total/depth_fraction, cell-cycle scores, top_scar_gene (ANAPC1, 10) — these
come from downstream scripts not rerun in this spot-check. Every count that
`run_one_blinded.sh` produces was reproduced exactly.

## Runtime

Wall times under heavy CPU contention from parallel tracks on this VM
(1.5 shared CPUs; load average 4–9 during the run):

| stage | rerun wall | original (2026-12-21) |
|---|---|---|
| minimap2 mapping | 2,270 s (real 2,269.391 s, CPU 1,145.374 s, peak RSS 1.038 GB) | real 790.052 s, CPU 1,079.733 s, RSS 1.134 GB |
| detect2.py | 3,381 s (resumed attempt; first attempt killed by VM restart) | not separately logged |
| filter_events.py | 19 s | ~5 s (file mtimes, P1) |
| gene_counts_junction.py | 279 s | ~73 s (file mtimes, P1) |
| mycoplasma minimap2 + awk | 81 s (real 81.290 s, CPU 49.157 s) | real 37.026 s, CPU 48.198 s |

Active wall time excluding the restart gap: 6,032 s ≈ 100.5 min
(04:13:06→04:50:56 UTC mapping; 05:05:29→06:08:11 UTC resumed stages).
Elapsed start→done including the gap and killed detect attempt: 6,905 s ≈ 115.1 min.
CPU times are close to the original run's; the wall-time inflation is contention,
not a pipeline difference. Stage timestamps in `run.log`.

## Files kept in this directory

`SPOTCHECK.md` (this file), `run_spotcheck_P5.sh`, `resume_spotcheck_P5.sh`,
`run.log`, `P5_summary.json`, `P5_filtered_summary.json`, `P5_qc.json`,
`P5_mycoplasma.json`, `P5_detect_print.json`, `P5_filtered_summary_print.json`,
`P5_qc_print.json`, `P5_events.tsv`, `P5_filtered.tsv`, `P5_gene_counts.tsv`,
`P5_mycoplasma.paf`, `P5_minimap2.log`, `P5_mycoplasma_minimap2.log`,
`P5_cleanup.log` (total ~27 MB). The 5,065,801,651-byte SAM intermediate was
deleted after counting, as in the original run; no FASTQ copies were made.
