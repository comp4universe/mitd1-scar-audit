#!/bin/bash
# Align one T24 subsample to principal transcripts + scar detection.
# Usage: run_t24.sh LABEL RUN
set -eu
cd ~/workspace/anthropic-conjectures-astra/phase0
LABEL=$1; RUN=$2
tools/minimap2-2.28_x64-linux/minimap2 -x sr -a -t 4 --secondary=no \
  data/principal_tx.fa data/${LABEL}_${RUN}_1.fq.gz data/${LABEL}_${RUN}_2.fq.gz \
  > data/${LABEL}.sam 2> results/${LABEL}_minimap2.log
python3 code/detect2.py --sam data/${LABEL}.sam --sample $LABEL \
  --events-out results/${LABEL}_events.tsv \
  --summary-out results/${LABEL}_summary.json
python3 code/filter_events.py --events results/${LABEL}_events.tsv \
  --summary results/${LABEL}_summary.json --out-prefix results/${LABEL} \
  > results/${LABEL}_filtered_summary_print.json
