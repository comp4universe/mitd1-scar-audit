#!/bin/bash
# Overlap downloads (2 workers, bandwidth) with counting (1 worker, CPU/memory).
cd $HOME/workspace/anthropic-conjectures-astra/phase2/cattle
mkdir -p data/final
# mark already-complete FASTQs as fetched
python3 - << 'PY'
import pandas as pd, os, subprocess
m = pd.read_csv('results/final_manifest_interleaved.tsv', sep='\t', dtype=str)
for _, r in m.iterrows():
    ok = True
    for mate in (1, 2):
        fq = f"data/final/{r.code}_{mate}.fq.gz"
        if not os.path.exists(fq): ok = False; break
        n = int(subprocess.check_output(f"zcat {fq} 2>/dev/null | wc -l", shell=True))
        if n != int(r.depth_pairs) * 4: ok = False; break
    if ok: open(f"data/final/{r.code}.fetch_done", "w").close()
print("prefetch markers done")
PY
tail -n +2 results/final_manifest_interleaved.tsv | awk -F'\t' '{print $4, $5, $6, $7}' | \
  xargs -P 2 -L 1 bash -c 'bash code/fetch_one.sh "$1" "$2" "$3" "$4" data/final' _ >> results/fetch.log 2>&1 &
FETCH_PID=$!
tail -n +2 results/final_manifest_interleaved.tsv | awk -F'\t' '{print $4, $7}' | \
  while read code depth; do
    echo "$(date -u +%FT%TZ) count start $code"
    bash code/count_one.sh "$code" "$depth" data/final
    echo "$(date -u +%FT%TZ) count end $code"
  done
wait $FETCH_PID
echo PIPELINE_DONE
ls data/final/*_filtered_summary.json | wc -l
