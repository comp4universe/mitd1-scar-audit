#!/bin/bash
# Blinded Phase 1 counting for one code. Frozen detector exactly as Phase 0.
set -eu
cd ~/workspace/anthropic-conjectures-astra
CODE=$1
echo "[$CODE] start $(date -Is)"
phase0/tools/minimap2-2.28_x64-linux/minimap2 -x sr -a -t 4 --secondary=no \
  phase0/data/principal_tx.fa phase1/data/${CODE}_1.fq.gz phase1/data/${CODE}_2.fq.gz \
  > phase1/data/${CODE}.sam 2> phase1/results/${CODE}_minimap2.log
echo "[$CODE] aligned $(date -Is) sam_bytes=$(stat -c%s phase1/data/${CODE}.sam)"
python3 phase0/code/detect2.py --sam phase1/data/${CODE}.sam --sample $CODE \
  --events-out phase1/results/${CODE}_events.tsv \
  --summary-out phase1/results/${CODE}_summary.json \
  > phase1/results/${CODE}_detect_print.json
echo "[$CODE] detected $(date -Is)"
python3 phase0/code/filter_events.py --events phase1/results/${CODE}_events.tsv \
  --summary phase1/results/${CODE}_summary.json --out-prefix phase1/results/${CODE} \
  > phase1/results/${CODE}_filtered_summary_print.json
echo "[$CODE] filtered $(date -Is)"
python3 phase1/code/gene_counts_junction.py phase1/data/${CODE}.sam $CODE \
  phase1/results/${CODE}_gene_counts.tsv phase1/results/${CODE}_qc.json \
  > phase1/results/${CODE}_qc_print.json
echo "[$CODE] gene_counts $(date -Is)"
# Mycoplasma: mate1 vs M. hyorhinis CP003914, minimap2 -x sr (Phase 0 method as reported; no script in phase0/code)
phase0/tools/minimap2-2.28_x64-linux/minimap2 -x sr -t 4 --secondary=no \
  phase0/data/mycoplasma_hyorhinis_CP003914.fa phase1/data/${CODE}_1.fq.gz \
  > phase1/results/${CODE}_mycoplasma.paf 2> phase1/results/${CODE}_mycoplasma_minimap2.log
awk -v code=$CODE 'BEGIN{n=0;n20=0} {n++; if($12>=20)n20++} END{printf "{\"code\":\"%s\",\"mate1_reads\":6000000,\"mycoplasma_mapped_primary\":%d,\"mycoplasma_mapped_mapq20\":%d,\"mycoplasma_per_million_mate1\":%.2f,\"mycoplasma_mapq20_per_million_mate1\":%.2f}\n", code, n, n20, n/6, n20/6}' \
  phase1/results/${CODE}_mycoplasma.paf > phase1/results/${CODE}_mycoplasma.json
echo "[$CODE] mycoplasma $(date -Is) $(cat phase1/results/${CODE}_mycoplasma.json)"
# Cleanup SAM after detector+gene counts (FASTQs retained; reproducible)
SAM_BYTES=$(stat -c%s phase1/data/${CODE}.sam)
rm phase1/data/${CODE}.sam
echo "code=$CODE sam_bytes=$SAM_BYTES action=deleted_after_detector_gene_counts date=$(date -Is)" > phase1/results/${CODE}_cleanup.log
echo "[$CODE] done $(date -Is) sam_deleted_bytes=$SAM_BYTES"
