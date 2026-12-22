#!/bin/bash
# Usage: run_sample.sh CODE FTP1 FTP2 NPAIRS OUTDIR
# Streams first NPAIRS pairs from ENA (deterministic first-N), validates line
# count (up to 3 attempts/mate; transient truncations observed), minimap2
# -x sr vs bovine principal transcripts, detector + primary filter.
# SAM deleted after counting; subsampled FASTQ retained in OUTDIR.
set -u
CODE=$1; FTP1=$2; FTP2=$3; N=$4; OUT=$5
BASE=$HOME/workspace/anthropic-conjectures-astra/phase2/cattle
MM=$HOME/workspace/anthropic-conjectures-astra/phase0/tools/minimap2-2.28_x64-linux/minimap2
mkdir -p "$OUT"
LINES=$((N*4))
for mate in 1 2; do
  if [ $mate -eq 1 ]; then URL="https://$FTP1"; else URL="https://$FTP2"; fi
  FQ="$OUT/${CODE}_${mate}.fq.gz"
  GOT=0
  if [ -s "$FQ" ]; then GOT=$(zcat "$FQ" 2>/dev/null | wc -l); fi
  attempt=0
  while [ "$GOT" -ne "$LINES" ] && [ $attempt -lt 6 ]; do
    attempt=$((attempt+1))
    curl -sL --max-time 1800 "$URL" 2>/dev/null | zcat 2>/dev/null | head -n $LINES | gzip -1 > "$FQ.tmp"
    mv "$FQ.tmp" "$FQ"
    GOT=$(zcat "$FQ" 2>/dev/null | wc -l)
    echo "$CODE mate$mate attempt$attempt url=$URL lines=$GOT retained_bytes=$(stat -c%s "$FQ")" >> "$OUT/download_log.txt"
  done
  if [ "$GOT" -ne "$LINES" ]; then echo "$CODE mate$mate LINES $GOT != $LINES" >&2; exit 1; fi
done
sha256sum "$OUT/${CODE}_1.fq.gz" "$OUT/${CODE}_2.fq.gz" >> "$OUT/sha256.txt"
$MM -x sr -a --secondary=no -t 1 "$BASE/data/ref/principal_tx.mmi" \
  "$OUT/${CODE}_1.fq.gz" "$OUT/${CODE}_2.fq.gz" 2> "$OUT/${CODE}_minimap2.log" | \
python3 "$BASE/code/detect_bovine.py" --sam /dev/stdin --sample "$CODE" \
  --events-out "$OUT/${CODE}_events.tsv" --summary-out "$OUT/${CODE}_summary.json" > /dev/null || exit 1
python3 - "$OUT/${CODE}_summary.json" "$N" << 'PYEOF'
import json,sys
d=json.load(open(sys.argv[1])); exp=2*int(sys.argv[2])
if d.get("reads_seen")!=exp:
    print(f"READS_SEEN {d.get('reads_seen')} != {exp}",file=sys.stderr); sys.exit(1)
PYEOF
[ $? -ne 0 ] && exit 1
python3 "$BASE/code/filter_events_bovine.py" --events "$OUT/${CODE}_events.tsv" \
  --summary "$OUT/${CODE}_summary.json" --out-prefix "$OUT/${CODE}" > /dev/null || exit 1
echo "$CODE done"
