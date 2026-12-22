#!/bin/bash
# Resumable range download of first ~520MB compressed of each ENA FASTQ mate,
# then extract first 3M reads (12M lines), validate, recompress.
# Compressed bytes/read ~70 (1.4GB/20M), so 520MB >> 3M reads (~210MB expected);
# extra margin for quality-score entropy variation. Partial gz is fine:
# gzip -dc emits complete lines until truncation.
set -u
cd ~/workspace/anthropic-conjectures-astra/phase0/data
declare -A RUNS=( [BLANK]=SRR12504982 [NC]=SRR12504981 [MITD1si1]=SRR12504980 [MITD1si2]=SRR12504979 [MITD1si3]=SRR12504978 )
TARGET=520000000
for label in BLANK NC MITD1si1 MITD1si2 MITD1si3; do
  r=${RUNS[$label]}; suf=${r: -2}
  for mate in 1 2; do
    out=${label}_${r}_${mate}.fq.gz
    if [ -s "$out" ]; then
      lines=$(gzip -dc "$out" 2>/dev/null | wc -l)
      if [ "$lines" = "12000000" ]; then echo "skip valid $out"; continue; fi
      rm -f "$out"
    fi
    part=${label}_${r}_${mate}.part.gz
    url=https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR125/0${suf}/${r}/${r}_${mate}.fastq.gz
    for attempt in 1 2 3 4 5 6; do
      size=0; [ -f "$part" ] && size=$(stat -c%s "$part")
      if [ "$size" -ge "$TARGET" ]; then break; fi
      echo "range fetch $label mate$mate attempt$attempt have=$size $(date -u +%H:%M:%S)"
      # download up to TARGET bytes total, resumable
      curl -sL --retry 5 --retry-all-errors -C - -r 0-$((TARGET-1)) -o "$part" "$url" || true
      # NOTE: -C - with -r may append wrongly on some servers; validate by extraction below.
    done
    echo "extract $label mate$mate part=$(stat -c%s "$part" 2>/dev/null)"
    gzip -dc "$part" 2>/dev/null | head -n 12000000 | gzip -1 > ${out}.tmp
    lines=$(gzip -dc ${out}.tmp 2>/dev/null | wc -l)
    echo "  lines=$lines"
    if [ "$lines" = "12000000" ]; then mv ${out}.tmp $out; rm -f "$part";
    else echo "  FAILED $out"; rm -f ${out}.tmp; fi
  done
done
ls -lh *.fq.gz
sha256sum *.fq.gz | tee subsample_sha256.txt
