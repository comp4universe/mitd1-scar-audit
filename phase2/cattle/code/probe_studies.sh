#!/bin/bash
cd $HOME/workspace/anthropic-conjectures-astra/phase2/cattle
python3 - << 'PY' > /tmp/probe_list.txt
import pandas as pd
p=pd.read_csv('results/pilot_samples.tsv',sep='\t',dtype=str)
for s,g in p.groupby('study',sort=False):
 r=g.iloc[0]; f=r.ftp.split(';'); print(s,r.code,f[0],f[1])
PY
while read study code ftp1 ftp2; do
 if [ "$study" = "SRP726461" ]; then echo "$study $code known_mapped_MITD1_18_MRPL30_17_per400k"; continue; fi
 for ftp in $ftp1 $ftp2; do
  curl -sL --max-time 900 "https://$ftp" 2>/dev/null | zcat 2>/dev/null | head -n 1600000 | grep -o -F -f data/ref/MITD1_MRPL30_25mers.txt
 done > /tmp/probe_${code}.txt
 python3 - "$study" "$code" << 'PY'
import collections,sys
mit=set(open('data/ref/MITD1_25mers.txt').read().split()); mrp=set(open('data/ref/MRPL30_25mers.txt').read().split())
c=collections.Counter(open(f'/tmp/probe_{sys.argv[2]}.txt').read().split())
print(sys.argv[1],sys.argv[2],'MITD1_kmer_hits',sum(v for k,v in c.items() if k in mit),'MRPL30_kmer_hits',sum(v for k,v in c.items() if k in mrp),flush=True)
PY
done < /tmp/probe_list.txt
echo PROBE_DONE
