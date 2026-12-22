#!/bin/bash
# Stream first 3M pairs per T24 run from ENA FASTQ, recompress, validate.
set -u
cd ~/workspace/anthropic-conjectures-astra/phase0/data
declare -A RUNS=( [BLANK]=SRR12504982 [NC]=SRR12504981 [MITD1si1]=SRR12504980 [MITD1si2]=SRR12504979 [MITD1si3]=SRR12504978 )
for label in BLANK NC MITD1si1 MITD1si2 MITD1si3; do
  r=${RUNS[$label]}; suf=${r: -2}
  for mate in 1 2; do
    out=${label}_${r}_${mate}.fq.gz
    if [ -s "$out" ]; then
      lines=$(gzip -dc "$out" 2>/dev/null | wc -l)
      if [ "$lines" = "12000000" ]; then echo "skip valid $out"; continue; fi
      echo "invalid $out lines=$lines, refetch"; rm -f "$out"
    fi
    for attempt in 1 2 3; do
      echo "fetch $label $r mate$mate attempt$attempt $(date -u +%H:%M:%S)"
      curl -sL --retry 3 https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR125/0${suf}/${r}/${r}_${mate}.fastq.gz \
        | gzip -dc 2>/dev/null | head -n 12000000 | gzip -1 > ${out}.tmp
      lines=$(gzip -dc ${out}.tmp 2>/dev/null | wc -l)
      echo "  lines=$lines size=$(stat -c%s ${out}.tmp)"
      if [ "$lines" = "12000000" ]; then mv ${out}.tmp $out; break; fi
      rm -f ${out}.tmp
    done
  done
done
ls -lh *.fq.gz
sha256sum *.fq.gz | tee subsample_sha256.txt
