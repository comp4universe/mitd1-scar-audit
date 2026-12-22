#!/bin/bash
# count_one.sh CODE NPAIRS OUTDIR -- minimap2+detector+filter, validates reads_seen
set -u
CODE=$1; N=$2; OUT=$3
BASE=$HOME/workspace/anthropic-conjectures-astra/phase2/cattle
MM=$HOME/workspace/anthropic-conjectures-astra/phase0/tools/minimap2-2.28_x64-linux/minimap2
if [ -s "$OUT/${CODE}_filtered_summary.json" ]; then echo "$CODE skip done"; exit 0; fi
while [ ! -f "$OUT/${CODE}.fetch_done" ]; do sleep 10; done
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
echo "$CODE counted"
