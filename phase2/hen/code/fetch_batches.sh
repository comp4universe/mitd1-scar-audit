#!/bin/bash
cd ~/workspace/anthropic-conjectures-astra/phase2/hen
BIRDS=$(tail -n +2 results/final_birds.tsv | cut -f1)
i=0; batch=""
for r in $BIRDS; do
  batch="${batch:+$batch,}$r"; i=$((i+1))
  if [ $((i % 9)) -eq 0 ] || [ $i -eq 35 ]; then
    echo "=== batch ending bird $i $(date -Is)"
    python3 code/fetch.py 1250000 "$batch"
    awk -F'\t' 'NR>1{s+=$6} END{print "cumulative logged transferred GB",s/1e9}' results/download_log.tsv
    batch=""
  fi
done
echo "ALL BATCHES DONE $(date -Is)"
