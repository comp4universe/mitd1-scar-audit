#!/usr/bin/env python3
"""New figure from public datasets SRP278535 (T24) + GSE214635/SRP400698 (786-O).
Inputs: phase0/results/t24_aggregate.json, phase0/results/*_filtered.tsv,
phase1/results/per_sample_unblinded.tsv, phase1/results/P*_primary_events.tsv.
Outputs: fig_public_data.pdf/png, fig_public_data.tsv, verification printout.
No new downloads; event tables are frozen-detector outputs (see FIGURE_PROVENANCE.md).
"""
import json, csv, pathlib, collections
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = pathlib.Path.home()/"workspace/anthropic-conjectures-astra"
OUT = ROOT/"preprint/math-formal/figures"

# --- per-sample aggregates ---
rows=[]
t24=json.load(open(ROOT/"phase0/results/t24_aggregate.json"))["samples"]
labels={"BLANK":"BLANK (untransfected-labelled)","NC":"NC control siRNA",
"MITD1si1":"MITD1 si1","MITD1si2":"MITD1 si2","MITD1si3":"MITD1 si3"}
for k,v in t24.items():
    rows.append(dict(dataset="T24 (SRP278535)",sample=labels[k],
      group="control" if k in("BLANK","NC") else "siMITD1",
      mitd1_per_million=v["mitd1_per_million_mapped"],
      scar_per_million=v["scar5_per_million"],control_per_million=v["control5_per_million"],
      scar_events=v["scar5_events"],control_events=v["control5_events"],
      mapped=v["mapped_mapq20"]))
with open(ROOT/"phase1/results/per_sample_unblinded.tsv") as f:
    for r in csv.DictReader(f,delimiter="\t"):
        mapped=int(r["mapped_primary_mapq20"])
        rows.append(dict(dataset="786-O (GSE214635)",
          sample=f"{r['condition']} rep.{r['replicate']} ({r['run_accession']})",
          group="siMITD1" if r["condition"]=="siMITD1" else "control",
          mitd1_per_million=int(r["mitd1_reads"])/mapped*1e6,
          scar_per_million=float(r["scar_per_million"]),
          control_per_million=float(r["control_per_million"]),
          scar_events=int(r["scar_events"]),control_events=int(r["control_events"]),
          mapped=mapped))
assert len(rows)==11, len(rows)

# --- event-level deletion lengths (primary events only) ---
lengths=collections.defaultdict(list)  # (dataset,class)->[del_len]
def add_events(path,dataset,primary_only):
    n=0
    with open(path) as f:
        for r in csv.DictReader(f,delimiter="\t"):
            if primary_only and r["primary"]!="1": continue
            if r["class"] in("scar","control"):
                lengths[(dataset,r["class"])].append(int(r["del_len"])); n+=1
    return n
for s in["BLANK","NC","MITD1si1","MITD1si2","MITD1si3"]:
    add_events(ROOT/f"phase0/results/{s}_filtered.tsv","T24",True)
for i in range(1,7):
    add_events(ROOT/f"phase1/results/P{i}_primary_events.tsv","786-O",False)

# verification vs aggregates
checks=[]
for ds,agg_scar,agg_ctrl in[("T24",sum(r["scar_events"] for r in rows if r["dataset"].startswith("T24")),
                             sum(r["control_events"] for r in rows if r["dataset"].startswith("T24"))),
                            ("786-O",sum(r["scar_events"] for r in rows if r["dataset"].startswith("786")),
                             sum(r["control_events"] for r in rows if r["dataset"].startswith("786")))]:
    es,ec=len(lengths[(ds,"scar")]),len(lengths[(ds,"control")])
    checks.append(f"{ds}: event-table scar {es} vs aggregate {agg_scar}; control {ec} vs {agg_ctrl}")
    assert es==agg_scar and ec==agg_ctrl, checks[-1]

with open(OUT/"fig_public_data.tsv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t"); w.writeheader(); w.writerows(rows)

# --- plot ---
plt.rcParams.update({"font.size":9,"axes.titlesize":10})
fig,axes=plt.subplots(1,3,figsize=(10.5,3.4),gridspec_kw={"width_ratios":[1,1,1.15]})
style={("T24 (SRP278535)","control"):dict(color="#2166ac",marker="o"),
       ("T24 (SRP278535)","siMITD1"):dict(color="#b2182b",marker="o"),
       ("786-O (GSE214635)","control"):dict(color="#2166ac",marker="s"),
       ("786-O (GSE214635)","siMITD1"):dict(color="#b2182b",marker="s")}
for ax,key,title in[(axes[0],"scar_per_million","A. Scar-motif rate"),
                    (axes[1],"control_per_million","B. Control-motif rate (exact complement)")]:
    for r in rows:
        ax.scatter(r["mitd1_per_million"],r[key],s=55,edgecolors="k",linewidths=.5,
                   **style[(r["dataset"],r["group"])])
    ax.set_xlabel("MITD1 reads per million mapped reads")
    ax.set_ylabel("events per million mapped reads"); ax.set_title(title); ax.grid(alpha=.25); ax.set_ylim(0,58); ax.set_xlim(0,42)
axes[0].annotate("T24 NC",xy=(38.22,51.10),xytext=(27,53),fontsize=8,
                 arrowprops=dict(arrowstyle="->",lw=.7))
axes[0].annotate("786-O: knockdown\nwithout scar drop",xy=(7,7.5),xytext=(14,16),fontsize=8,
                 arrowprops=dict(arrowstyle="->",lw=.7))
# ECDF panel
import numpy as np
for (ds,cls),col,ls in[(("T24","scar"),"#b2182b","-"),(("T24","control"),"#2166ac","-"),
                        (("786-O","scar"),"#b2182b","--"),(("786-O","control"),"#2166ac","--")]:
    x=np.sort(lengths[(ds,cls)]); y=np.arange(1,len(x)+1)/len(x)
    axes[2].plot(x,y,color=col,ls=ls,lw=1.6,label=f"{ds} {cls} (n={len(x)})")
axes[2].set_xscale("log"); axes[2].set_xlabel("deletion length (nt, log scale)")
axes[2].set_ylabel("empirical CDF"); axes[2].set_title("C. Deletion-length distributions")
axes[2].grid(alpha=.25,which="both"); axes[2].legend(fontsize=7.5,loc="lower right")
handles=[plt.Line2D([],[],marker="o",ls="",color="#2166ac",label="T24 control"),
 plt.Line2D([],[],marker="o",ls="",color="#b2182b",label="T24 siMITD1"),
 plt.Line2D([],[],marker="s",ls="",color="#2166ac",label="786-O control"),
 plt.Line2D([],[],marker="s",ls="",color="#b2182b",label="786-O siMITD1")]
fig.legend(handles=handles,ncol=4,loc="upper center",bbox_to_anchor=(.5,1.06),fontsize=8.5,frameon=False)
fig.tight_layout()
fig.savefig(OUT/"fig_public_data.pdf",bbox_inches="tight")
fig.savefig(OUT/"fig_public_data.png",dpi=300,bbox_inches="tight")
print("\n".join(checks))
for r in rows: print(r)
for k,v in sorted(lengths.items()):
    a=np.array(v); print(k,"n",len(a),"median",np.median(a),"q1",np.percentile(a,25),"q3",np.percentile(a,75))
