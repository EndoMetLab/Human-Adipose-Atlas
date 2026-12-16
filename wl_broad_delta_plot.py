from pathlib import Path
import sys
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch
import numpy as np
import pandas as pd

d=Path("./paired_sat_vat_independent_then_integrated_v1/analysis/weightloss_broad_cellchat_v1")
a=pd.read_csv(d/"all_network_edges.csv")
a[["cohort","time"]]=a.condition.str.split("_",expand=True)
t=a.query("sender != receiver").pivot(index=["cohort","sender","receiver"],columns="time",values="weight")
assert t.notna().all().all() and len(t)==7*6+4*3
t["delta"]=t.after-t.before
t.to_csv(d/"paired_weightloss_interclass_deltas.csv")
pal={"Adipocyte":"#E9A638","Stromal/ASC":"#329F8B","Myeloid/DC":"#5480B0","Endothelial":"#6AB7D7","Pericyte/SMC":"#A88669","Lymphoid":"#947CB5","Mast":"#C57586"}
pos={k:(np.cos(v),np.sin(v)) for k,v in zip(pal,np.radians([0,55,125,180,225,270,315]))}
red,blue="#C33E32","#2476B8"
peak=t.delta.abs().max()
lw=lambda v:.35+4*abs(v)/peak
plt.rcParams.update({"font.family":"Arial","svg.fonttype":"path"})
marked="--mark-lr" in sys.argv
right="--right-legend" in sys.argv
fig,axes=plt.subplots(1,2,figsize=(11,5.15 if marked else 4.65))
fig.subplots_adjust(left=.012,right=.988,top=.9,bottom=.29 if marked else .20,wspace=.04)
if right:
    fig.set_size_inches(12,4.6)
    fig.subplots_adjust(left=.003,right=.877,top=.91,bottom=.17,wspace=.01)
badge=dict(boxstyle="circle,pad=.22",fc="#215E78",ec="white",lw=1)
targets={("Stromal/ASC","Adipocyte"):("1",.45,"LAMA2_ITGA7_ITGB1"),
         ("Adipocyte","Endothelial"):("2",.40,"PTPRM_PTPRM"),
         ("Endothelial","Adipocyte"):("2",.54,"PTPRM_PTPRM")}
for ax,(co,g) in zip(axes,t.groupby(level="cohort")):
    g=g.reset_index();included=set(g.sender)
    for e in g.iloc[np.argsort(g.delta.abs())].itertuples():
        if e.delta==0:continue
        ax.add_patch(FancyArrowPatch(pos[e.sender],pos[e.receiver],connectionstyle="arc3,rad=.23",arrowstyle="-|>",shrinkA=11,shrinkB=12,lw=lw(e.delta),mutation_scale=8+4*abs(e.delta)/peak,color=blue if e.delta>0 else red,alpha=.87))
    for k,(x,y) in pos.items():
        ok=k in included
        ax.scatter(x,y,s=285,color=pal[k] if ok else "white",edgecolor="#43535D" if ok else "#BCC3C6",lw=.9,zorder=4)
        ax.text(1.12*x,1.14*y,k,ha="left" if x>.2 else "right" if x<-.2 else "center",va="bottom" if y>.2 else "top" if y<-.2 else "center",fontsize=10,color="#17232D" if ok else "#777F85")
    ax.set(aspect="equal",xlim=(-1.85,1.85),ylim=(-1.27,1.28));ax.axis("off")
    ax.set_title(co+("  |  V3 minus V1" if co=="SCP2849" else "  |  After minus before weight loss"),fontsize=13,weight="bold")
    if marked:
        lr=[pd.read_csv(d/f"{co}_{time}_lr.csv.gz").set_index(["source","target","interaction_name"]) for time in ("before","after")]
        for (s,r),(label,u,interaction) in targets.items():
            key=(s,r,interaction)
            assert lr[0].loc[key,"prob"]>lr[1].loc[key,"prob"] and t.loc[(co,s,r),"delta"]<0
            p,q=np.array(pos[s]),np.array(pos[r]);dx,dy=q-p
            x,y=(1-u)*p+u*q+2*u*(1-u)*.23*np.array([dy,-dx])
            ax.text(x,y,label,bbox=badge,color="white",ha="center",va="center",weight="bold",fontsize=10,zorder=6)
leg=[Line2D([],[],c=red,lw=2.5,label="Weaker"),Line2D([],[],c=blue,lw=2.5,label="Stronger")]
leg += [Line2D([],[],c="#51606B",lw=lw(v),label=f"|Δ| = {v:g}") for v in (.1,.5,1)]
if marked:
    for x,n,mol,cells in [(.18,"1","LAMA2 → (ITGA7 + ITGB1)","Stromal/ASC → Adipocyte"),(.57,"2","PTPRM → PTPRM","Adipocyte ↔ Endothelial")]:
        y=.125 if right else .245
        if right:x-=.065
        fig.text(x,y,n,ha="center",va="center",bbox=badge,weight="bold",color="white",fontsize=11)
        fig.text(x+.021,y,mol,va="center",fontsize=12,weight="bold")
        fig.text(x+.021,y-.05,cells,va="center",fontsize=11)
if right:
    fig.legend(handles=leg,loc="center left",bbox_to_anchor=(.872,.55),frameon=False,fontsize=11,labelspacing=.8)
else:
    fig.legend(handles=leg,ncol=5,loc="lower center",bbox_to_anchor=(.5,.067),frameon=False,fontsize=10)
    fig.text(.5,.04,"Δ = change in aggregate CellChat weight. Hollow nodes: not evaluated. Self-interactions omitted.",ha="center",fontsize=9)
suffix=("_marked_LR" if marked else "")+("_right" if right else "")
for fmt in ("svg","png","pdf"):fig.savefig(d/f"paired_weightloss_broad_delta_network{suffix}.{fmt}",dpi=330)
print(t.loc[(slice(None),"Stromal/ASC","Adipocyte"),:].to_string())
