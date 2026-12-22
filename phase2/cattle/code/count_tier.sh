#!/bin/bash
# Two-tier counting: scar at first 300k pairs (full principal reference),
# genotype pileup at full fetched depth (locus-only MITD1+MRPL30 alignment).
# Rationale: full-depth scar counting CPU-infeasible under shared VM load;
# scar events ~linear in depth, genotype needs depth. See DEVIATIONS.md.
cd $HOME/workspace/anthropic-conjectures-astra/phase2/cattle
MM=$HOME/workspace/anthropic-conjectures-astra/phase0/tools/minimap2-2.28_x64-linux/minimap2
mkdir -p data/final300k
tail -n +2 results/final_manifest_interleaved.tsv | while IFS=$'\t' read -r study sample run code ftp1 ftp2 depth runpairs est title; do
  while [ ! -f "data/final/${code}.fetch_done" ]; do sleep 10; done
  if [ ! -s "data/final300k/${code}_filtered_summary.json" ]; then
    echo "$(date -u +%FT%TZ) scar300k start $code"
    for mate in 1 2; do
      zcat "data/final/${code}_${mate}.fq.gz" | head -n 1200000 | gzip -1 > "data/final300k/${code}_${mate}.fq.gz.tmp"
      mv "data/final300k/${code}_${mate}.fq.gz.tmp" "data/final300k/${code}_${mate}.fq.gz"
    done
    $MM -x sr -a --secondary=no -t 1 data/ref/principal_tx.mmi \
      "data/final300k/${code}_1.fq.gz" "data/final300k/${code}_2.fq.gz" \
      2> "data/final300k/${code}_minimap2.log" | \
    python3 code/detect_bovine.py --sam /dev/stdin --sample "$code" \
      --events-out "data/final300k/${code}_events.tsv" \
      --summary-out "data/final300k/${code}_summary.json" > /dev/null
    python3 - "data/final300k/${code}_summary.json" << 'PYEOF'
import json,sys
d=json.load(open(sys.argv[1]))
assert d.get("reads_seen")==600000, d.get("reads_seen")
PYEOF
    if [ $? -ne 0 ]; then echo "$code SCAR READS_SEEN FAIL"; continue; fi
    python3 code/filter_events_bovine.py --events "data/final300k/${code}_events.tsv" \
      --summary "data/final300k/${code}_summary.json" \
      --out-prefix "data/final300k/${code}" > /dev/null
    rm -f "data/final300k/${code}_1.fq.gz" "data/final300k/${code}_2.fq.gz"
    echo "$(date -u +%FT%TZ) scar300k end $code"
  fi
  if [ ! -s "data/final/${code}_locus.json" ]; then
    echo "$(date -u +%FT%TZ) locus start $code depth $depth"
    $MM -x sr -a --secondary=no -t 1 data/ref/locus_tx.mmi \
      "data/final/${code}_1.fq.gz" "data/final/${code}_2.fq.gz" \
      2> "data/final/${code}_locus_minimap2.log" | \
    python3 code/pileup_locus.py "$code" "data/final/${code}_locus.json"
    python3 - "data/final/${code}_locus.json" "$depth" << 'PYEOF'
import json,sys
d=json.load(open(sys.argv[1])); exp=2*int(sys.argv[2])
assert d.get("reads_seen")==exp, (d.get("reads_seen"),exp)
PYEOF
    [ $? -ne 0 ] && echo "$code LOCUS READS_SEEN FAIL"
    echo "$(date -u +%FT%TZ) locus end $code"
  fi
done
echo TIER_DONE
ls data/final300k/*_filtered_summary.json | wc -l
ls data/final/*_locus.json | wc -l
