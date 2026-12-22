#!/bin/bash
cd $HOME/workspace/anthropic-conjectures-astra/phase2/cattle
mkdir -p data/final results/final
run_one() {
  code=$1; ftp1=$2; ftp2=$3; depth=$4
  if [ -s "data/final/${code}_filtered_summary.json" ]; then echo "$code skip done"; return 0; fi
  echo "$(date -u +%FT%TZ) start $code depth $depth"
  bash code/run_sample.sh "$code" "$ftp1" "$ftp2" "$depth" data/final
  echo "$(date -u +%FT%TZ) end $code rc=$?"
}
export -f run_one
tail -n +2 results/final_manifest_interleaved.tsv | awk -F'\t' '{print $4, $5, $6, $7}' | \
  xargs -P 1 -L 1 bash -c 'run_one "$@"' _
echo ALL_DONE
ls data/final/*_filtered_summary.json | wc -l
