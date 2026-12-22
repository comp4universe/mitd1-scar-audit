#!/bin/bash
# Count one sample under blinded code. Usage: run_one.sh CODE RUN N_PAIRS THREADS
# Uses first N_PAIRS of data/RUN_{1,2}.fq.gz (file may hold more; truncated
# deterministically via head). SAM piped, never stored.
set -eu
CODE=$1; RUN=$2; N=$3; T=${4:-1}
cd ~/workspace/anthropic-conjectures-astra/phase2/hen
if [ -f results/${CODE}_filtered_summary.json ]; then echo "[$CODE] skip done"; exit 0; fi
echo "[$CODE] start $(date -Is)"
MM=~/workspace/anthropic-conjectures-astra/phase0/tools/minimap2-2.28_x64-linux/minimap2
# materialise truncated mates only if file has more pairs than N (checked by caller flag file)
if [ -f data/.${RUN}.pairs ]; then HAVE=$(cat data/.${RUN}.pairs); else HAVE=$N; fi
if [ "$HAVE" -gt "$N" ]; then
  for m in 1 2; do gzip -dc data/${RUN}_${m}.fq.gz | head -n $((4*N)) | gzip -1 -n > data/.${CODE}_${m}.fq.gz; done
  F1=data/.${CODE}_1.fq.gz; F2=data/.${CODE}_2.fq.gz
else
  F1=data/${RUN}_1.fq.gz; F2=data/${RUN}_2.fq.gz
fi
$MM -x sr -a -t $T --secondary=no data/principal_tx.mmi $F1 $F2 2> results/${CODE}_minimap2.log \
  | python3 code/detect_hen.py --sam - --sample $CODE \
      --events-out results/${CODE}_events.tsv \
      --summary-out results/${CODE}_summary.json \
      > results/${CODE}_detect_print.json
python3 code/filter_hen.py --events results/${CODE}_events.tsv \
  --summary results/${CODE}_summary.json --out-prefix results/${CODE} \
  > results/${CODE}_filtered_print.json
rm -f data/.${CODE}_1.fq.gz data/.${CODE}_2.fq.gz
echo "[$CODE] done $(date -Is)"
