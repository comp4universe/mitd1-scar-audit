#!/usr/bin/env python3
import json, math, os
BASE=os.path.expanduser("~/workspace/anthropic-conjectures-astra/phase0")
labels=['BLANK','NC','MITD1si1','MITD1si2','MITD1si3']
D={}
for L in labels:
    D[L]=json.load(open(f"{BASE}/results/{L}_filtered_summary.json"))

def rr_ci(k1,n1,k0,n0):
    # log-method 95% CI for rate ratio
    rr=(k1/n1)/(k0/n0)
    se=math.sqrt(1/k1+1/k0)
    return rr, rr*math.exp(-1.96*se), rr*math.exp(1.96*se)

out={'samples':{},'ratios_vs_NC':{},'ratios_vs_BLANK':{}}
for L in labels:
    d=D[L]; n=d['mapped_primary_mapq20']
    out['samples'][L]={
      'reads_seen':d['reads_seen'],'mapped_primary':d['mapped_primary'],
      'mapped_mapq20':n,'unmapped':d['unmapped'],'candidates':d['candidate_reads'],
      'mitd1_reads':d['mitd1_primary_reads'],
      'mitd1_per_million_mapped':round(d['mitd1_primary_reads']/n*1e6,2)}
    for cls in ['scar','control','other','both']:
        for thr in [5,20,50]:
            k=d.get(f'primary_{cls}_del>={thr}_events')
            if k is None: continue
            out['samples'][L][f'{cls}{thr}_events']=k
            out['samples'][L][f'{cls}{thr}_per_million']=round(k/n*1e6,2)
            out['samples'][L][f'{cls}{thr}_unique']=d.get(f'primary_{cls}_del>={thr}_unique_sites')
    # scar excess over control motif per million (descriptive)
    out['samples'][L]['scar_minus_control_per_million']=round(
        (d['primary_scar_del>=5_events']-d['primary_control_del>=5_events'])/n*1e6,2)

for ref in ['NC','BLANK']:
    for L in labels:
        if L==ref: continue
        for cls in ['scar','control','other']:
            k1=D[L][f'primary_{cls}_del>=5_events']; n1=D[L]['mapped_primary_mapq20']
            k0=D[ref][f'primary_{cls}_del>=5_events']; n0=D[ref]['mapped_primary_mapq20']
            rr,lo,hi=rr_ci(k1,n1,k0,n0)
            out[f'ratios_vs_{ref}'][f'{L}_{cls}']={'rr':round(rr,3),'ci95':[round(lo,3),round(hi,3)]}
        # MITD1 expression ratio
        rr,lo,hi=rr_ci(D[L]['mitd1_primary_reads'],D[L]['mapped_primary_mapq20'],
                       D[ref]['mitd1_primary_reads'],D[ref]['mapped_primary_mapq20'])
        out[f'ratios_vs_{ref}'][f'{L}_MITD1expr']={'rr':round(rr,3),'ci95':[round(lo,3),round(hi,3)]}

# pooled knockdown vs NC (caveat: distinct siRNAs, n=1 each)
for cls in ['scar','control','other','both']:
    k1=sum(D[L][f'primary_{cls}_del>=5_events'] for L in labels[2:])
    n1=sum(D[L]['mapped_primary_mapq20'] for L in labels[2:])
    k0=D['NC'][f'primary_{cls}_del>=5_events']; n0=D['NC']['mapped_primary_mapq20']
    rr,lo,hi=rr_ci(k1,n1,k0,n0)
    out['ratios_vs_NC'][f'POOLED_KD_{cls}']={'events_kd':k1,'events_nc':k0,'rr':round(rr,3),'ci95':[round(lo,3),round(hi,3)]}
k1=sum(D[L]['mitd1_primary_reads'] for L in labels[2:]); n1=sum(D[L]['mapped_primary_mapq20'] for L in labels[2:])
rr,lo,hi=rr_ci(k1,n1,D['NC']['mitd1_primary_reads'],D['NC']['mapped_primary_mapq20'])
out['ratios_vs_NC']['POOLED_KD_MITD1expr']={'rr':round(rr,3),'ci95':[round(lo,3),round(hi,3)]}

json.dump(out,open(f"{BASE}/results/t24_aggregate.json",'w'),indent=1)
print(json.dumps(out,indent=1))
