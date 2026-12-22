#!/bin/bash
# Resume after VM restart killed detect2 mid-stage (mapping complete, SAM intact).
# Remaining commands verbatim from run_spotcheck_P5.sh / phase1/code/run_one_blinded.sh.
set -eu
cd ~/workspace/anthropic-conjectures-astra
CODE=P5
OUT=reproducibility/rerun/spotcheck
echo "[$CODE] resume_detect $(date -Is) epoch=$(date +%s) sam_bytes=$(stat -c%s ${OUT}/${CODE}.sam)"
python3 phase0/code/detect2.py --sam ${OUT}/${CODE}.sam --sample $CODE \
  --events-out ${OUT}/${CODE}_events.tsv \
  --summary-out ${OUT}/${CODE}_summary.json \
  > ${OUT}/${CODE}_detect_print.json
echo "[$CODE] detected $(date -Is) epoch=$(date +%s)"
python3 phase0/code/filter_events.py --events ${OUT}/${CODE}_events.tsv \
  --summary ${OUT}/${CODE}_summary.json --out-prefix ${OUT}/${CODE} \
  > ${OUT}/${CODE}_filtered_summary_print.json
echo "[$CODE] filtered $(date -Is) epoch=$(date +%s)"
python3 phase1/code/gene_counts_junction.py ${OUT}/${CODE}.sam $CODE \
  ${OUT}/${CODE}_gene_counts.tsv ${OUT}/${CODE}_qc.json \
  > ${OUT}/${CODE}_qc_print.json
echo "[$CODE] gene_counts $(date -Is) epoch=$(date +%s)"
phase0/tools/minimap2-2.28_x64-linux/minimap2 -x sr -t 4 --secondary=no \
  phase0/data/mycoplasma_hyorhinis_CP003914.fa phase1/data/${CODE}_1.fq.gz \
  > ${OUT}/${CODE}_mycoplasma.paf 2> ${OUT}/${CODE}_mycoplasma_minimap2.log
awk -v code=$CODE 'BEGIN{n=0;n20=0} {n++; if($12>=20)n20++} END{printf "{\"code\":\"%s\",\"mate1_reads\":6000000,\"mycoplasma_mapped_primary\":%d,\"mycoplasma_mapped_mapq20\":%d,\"mycoplasma_per_million_mate1\":%.2f,\"mycoplasma_mapq20_per_million_mate1\":%.2f}\n", code, n, n20, n/6, n20/6}' \
  ${OUT}/${CODE}_mycoplasma.paf > ${OUT}/${CODE}_mycoplasma.json
echo "[$CODE] mycoplasma $(date -Is) epoch=$(date +%s) $(cat ${OUT}/${CODE}_mycoplasma.json)"
SAM_BYTES=$(stat -c%s ${OUT}/${CODE}.sam)
rm ${OUT}/${CODE}.sam
echo "code=$CODE sam_bytes=$SAM_BYTES action=deleted_after_detector_gene_counts date=$(date -Is)" > ${OUT}/${CODE}_cleanup.log
echo "[$CODE] done $(date -Is) epoch=$(date +%s) sam_deleted_bytes=$SAM_BYTES"
