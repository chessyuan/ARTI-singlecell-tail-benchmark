"""Generate publication-style descriptive figures from the frozen result tables."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
DATA=ROOT/"results/expanded"
OUT=ROOT/"results/figures"
OUT.mkdir(parents=True,exist_ok=True)

plt.rcParams.update({
 "font.family":"DejaVu Sans","font.size":9,"axes.titlesize":11,"axes.labelsize":9,
 "figure.dpi":160,"savefig.dpi":240,"axes.spines.top":False,"axes.spines.right":False,
 "axes.grid":True,"grid.alpha":0.22,"grid.linewidth":0.6,"axes.axisbelow":True,
 "legend.frameon":False
})
COLORS={"tail95":"#7C3AED","tail90":"#A78BFA","mean_radius":"#0F766E",
 "median_radius":"#14B8A6","pseudobulk_l2":"#2563EB","energy":"#EA580C"}
LABELS={"tail95":"Tail95","tail90":"Tail90","mean_radius":"Mean radius",
 "median_radius":"Median radius","pseudobulk_l2":"Pseudobulk L2","energy":"Energy distance"}

def save(fig,name):
 fig.tight_layout()
 fig.savefig(OUT/(name+".png"),bbox_inches="tight",facecolor="white")
 fig.savefig(OUT/(name+".svg"),bbox_inches="tight",facecolor="white")
 plt.close(fig)

def main():
 s=json.loads((DATA/"summary.json").read_text(encoding="utf-8"))
 # Figure 1: agreement metrics, 40-cell primary comparison.
 fig,axes=plt.subplots(1,2,figsize=(10.2,4.2),sharex=True)
 for ax,name,title in zip(axes,("tahoe","sciplex2"),("Tahoe: plate 6 vs plate 14","SciPlex2: set A vs set B")):
  records={x["metric"]:x for x in s[name]["pair_stats"] if x["size"]==40}
  keys=list(LABELS)
  for y,k in enumerate(keys):
   r=records[k];v=r["pearson"]
   if name=="tahoe":
    lo,hi=r["pearson_cluster_bootstrap_ci95"]
    ax.plot([lo,hi],[y,y],lw=2.5,color=COLORS[k],alpha=.75)
    ax.scatter([v],[y],s=42,color=COLORS[k],zorder=3)
   else:
    lo,hi=r["pearson_leave_one_drug_range"]
    ax.plot([lo,hi],[y,y],lw=2.5,color=COLORS[k],alpha=.75)
    ax.scatter([v],[y],s=42,color=COLORS[k],zorder=3)
  ax.axvline(0,color="#64748B",lw=1,ls="--")
  ax.set_title(title,loc="left",fontweight="bold")
  ax.set_yticks(range(len(keys)),[LABELS[k] for k in keys])
  ax.invert_yaxis();ax.set_xlim(-.3,1.05);ax.set_xlabel("Pearson agreement")
  ax.text(.02,-.17,"Intervals: cell-line cluster bootstrap" if name=="tahoe" else "Intervals: leave-one-drug-out range (4 drugs)",
          transform=ax.transAxes,fontsize=7,color="#64748B")
 fig.suptitle("Cross-set reproducibility of response metrics (40 cells per well)",fontweight="bold",x=.02,ha="left",fontsize=13)
 save(fig,"figure_1_cross_set_agreement")

 # Figure 2: grouped out-of-fold prediction.
 rec=s["tahoe"]["incremental_prediction"]
 fig,axes=plt.subplots(1,2,figsize=(7.5,3.8),sharey=False)
 for ax,r in zip(axes,rec):
  vals=[r["baseline"]["rmse"],r["plus_tail"]["rmse"]]
  bars=ax.bar(["Simple metrics","Simple metrics\n+ Tail95"],vals,color=["#2563EB","#7C3AED"],width=.58)
  ax.set_title(f'{r["size"]} cells per well · {r["cell_lines"]} cell lines',loc="left",fontweight="bold")
  ax.set_ylabel("Grouped OOF RMSE (lower is better)")
  ax.set_ylim(0,max(vals)*1.22)
  for b,v in zip(bars,vals):ax.text(b.get_x()+b.get_width()/2,v+max(vals)*.025,f"{v:.4f}",ha="center",va="bottom",fontsize=8)
 fig.suptitle("Adding Tail95 did not improve held-out prediction",fontweight="bold",x=.02,ha="left",fontsize=13)
 save(fig,"figure_2_incremental_prediction")

 # Figure 3: paired metric values.
 pairs=pd.read_csv(DATA/"tahoe_pairs.csv")
 g=pairs[pairs["size"]==40]
 fig,axes=plt.subplots(1,2,figsize=(9.2,4.2))
 for ax,k in zip(axes,("tail95","pseudobulk_l2")):
  x=g[k+"_first"].to_numpy();y=g[k+"_second"].to_numpy()
  ax.scatter(x,y,s=10,alpha=.22,color=COLORS[k],edgecolors="none")
  lo=min(float(x.min()),float(y.min()));hi=max(float(x.max()),float(y.max()))
  ax.plot([lo,hi],[lo,hi],ls="--",lw=1,color="#64748B")
  r=next(q for q in s["tahoe"]["pair_stats"] if q["size"]==40 and q["metric"]==k)
  ax.set_title(f'{LABELS[k]} · r = {r["pearson"]:.3f}',loc="left",fontweight="bold")
  ax.set_xlabel("Plate 6");ax.set_ylabel("Plate 14")
 fig.suptitle("Matched-dose plate pairs (2,021 groups)",fontweight="bold",x=.02,ha="left",fontsize=13)
 save(fig,"figure_3_tahoe_pair_scatter")

 # Figure 4: descriptive vehicle-control exceedance at fixed 0.1 absolute log-ratio.
 rows=[]
 for name,label in (("tahoe","Tahoe"),("sciplex2","SciPlex2")):
  for r in s[name]["null_diagnostics"]:
   if r["size"]==40 and r["metric"] in ("tail95","mean_radius","median_radius"):
    rows.append({"dataset":label,"metric":r["metric"],"fraction":r["fixed_abs_0_1_test_exceedance"]})
 df=pd.DataFrame(rows)
 fig,ax=plt.subplots(figsize=(7.2,3.8))
 metrics=["tail95","mean_radius","median_radius"]
 x=np.arange(len(metrics));width=.34
 for i,dataset in enumerate(("Tahoe","SciPlex2")):
  v=[float(df[(df.dataset==dataset)&(df.metric==k)].fraction.iloc[0]) for k in metrics]
  b=ax.bar(x+(i-.5)*width,v,width,label=dataset,color=["#2563EB","#EA580C"][i])
  for bar,z in zip(b,v):ax.text(bar.get_x()+bar.get_width()/2,z+.015,f"{z:.0%}",ha="center",fontsize=8)
 ax.set_xticks(x,[LABELS[k] for k in metrics]);ax.set_ylim(0,.7)
 ax.set_ylabel("Vehicle strata exceeding |log ratio| > 0.1")
 ax.legend()
 ax.set_title("Descriptive vehicle-well contrasts (40 cells)",loc="left",fontweight="bold")
 fig.text(.01,.01,"Fixed descriptive threshold only; not a significance rule or calibrated false-positive rate.",fontsize=7,color="#64748B")
 save(fig,"figure_4_vehicle_diagnostics")
 print("Generated figures:",*[p.name for p in sorted(OUT.glob("*.png"))],sep="\n")

if __name__=="__main__":main()
