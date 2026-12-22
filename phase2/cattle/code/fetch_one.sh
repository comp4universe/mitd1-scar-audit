#!/bin/bash
# fetch_one.sh CODE FTP1 FTP2 NPAIRS OUTDIR -- download+validate only
set -u
CODE=$1; FTP1=$2; FTP2=$3; N=$4; OUT=$5
mkdir -p "$OUT"; LINES=$((N*4))
for mate in 1 2; do
  if [ $mate -eq 1 ]; then URL="https://$FTP1"; else URL="https://$FTP2"; fi
  FQ="$OUT/${CODE}_${mate}.fq.gz"; GOT=0
  if [ -s "$FQ" ]; then GOT=$(zcat "$FQ" 2>/dev/null | wc -l); fi
  attempt=0
  while [ "$GOT" -ne "$LINES" ] && [ $attempt -lt 6 ]; do
    attempt=$((attempt+1))
    curl -sL --max-time 1800 "$URL" 2>/dev/null | zcat 2>/dev/null | head -n $LINES | gzip -1 > "$FQ.tmp.$$"
    mv "$FQ.tmp.$$" "$FQ"
    GOT=$(zcat "$FQ" 2>/dev/null | wc -l)
    echo "$CODE mate$mate attempt$attempt url=$URL lines=$GOT retained_bytes=$(stat -c%s "$FQ")" >> "$OUT/download_log.txt"
  done
  if [ "$GOT" -ne "$LINES" ]; then echo "$CODE mate$mate LINES $GOT != $LINES" >&2; exit 1; fi
done
touch "$OUT/${CODE}.fetch_done"
echo "$CODE fetched"
