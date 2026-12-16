"""Compare original Stage 100 macro-F1 with the expanded adipocyte Seurat fold."""
from pathlib import Path
import hashlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parents[2]
original=root/"analysis/76_stage100_adipose_reference_v1/stage100_transfer_summary_v1.csv"
folder=root/"analysis/79_neural_adhesion_mapping_sensitivity_v1"
expanded=folder/"stage100_transfer_summary_v1.csv"
old=pd.read_csv(original)
new=pd.read_csv(expanded)
old=old[old["mode"]=="forced_label"]
new=new[(new["mode"]=="forced_label") & (new.model=="Seurat") & (new.lineage=="Adipocyte")]
assert len(new)==2
models=["Seurat","scANVI","scPoli"]
cohorts=["CAP","GSE176171"]
lineages=["Adipocyte","Stromal_ASC","Myeloid_DC"]
display={"Adipocyte":"Adipocyte","Stromal_ASC":"Stromal/ASC","Myeloid_DC":"Myeloid/DC"}
rows=[]
for model in models:
 for cohort in cohorts:
  for lin in lineages:
   revised=model=="Seurat" and lin=="Adipocyte"
   tab=new if revised else old
   v=tab[(tab.model==model)&(tab.train_cohort==cohort)&(tab.lineage==lin)]
   assert len(v)==1
   rows.append({"model":model,"train_cohort":cohort,"lineage":lin,
                "macro_f1":v.macro_f1_core.item(),"reference":"expanded (5 classes)" if revised else "original"})
d=pd.DataFrame(rows)
mat=d.macro_f1.to_numpy().reshape(3,6)
plt.rcParams.update({"font.family":"Arial","font.size":11,"font.weight":"bold",
 "svg.fonttype":"none","axes.labelweight":"bold","axes.titleweight":"bold"})
fig,ax=plt.subplots(figsize=(9.2,4.4))
im=ax.imshow(mat,vmin=0,vmax=1,cmap="Blues",aspect="auto")
ax.set_yticks(range(3),["Seurat anchors","scANVI","scPoli"])
ax.set_xticks(range(6),[display[v]+(" *" if v=="Adipocyte" else "") for _ in cohorts for v in lineages],fontsize=10)
ax.tick_params(length=0,pad=8)
for i in range(3):
 for j in range(6):
  ax.text(j,i,f"{mat[i,j]:.2f}",ha="center",va="center",
          color="white" if mat[i,j]>.58 else "#17232B",fontsize=12,fontweight="bold")
ax.axvline(2.5,color="white",lw=4)
for x,label in [(1,"Cohort 1 to Cohort 2"),(4,"Cohort 2 to Cohort 1")]:
 ax.text(x,1.08,label,transform=ax.get_xaxis_transform(),ha="center",fontsize=10.5)
for j in (0,3):
 ax.add_patch(plt.Rectangle((j-.48,-.48),.96,.96,fill=False,edgecolor="#DF781C",lw=2))
for spine in ax.spines.values(): spine.set_visible(False)
ax.set_title("Cross-cohort annotation performance",pad=43)
fig.colorbar(im,ax=ax,fraction=.035,pad=.04,label="Macro-F1")
fig.text(.5,.015,"Outlined cells: expanded adipocyte reference (5 states); all other cells: original reference.",
 ha="center",fontsize=9,color="#333333")
fig.subplots_adjust(left=.18,right=.93,top=.73,bottom=.19)
stem=folder/"figure5c_macro_f1_expanded_adipocyte_v1"
fig.savefig(str(stem)+".png",dpi=450,bbox_inches="tight",facecolor="white")
fig.savefig(str(stem)+".svg",bbox_inches="tight",facecolor="white")
plt.close(fig)
d.to_csv(str(stem)+"_source.csv",index=False)
(folder/"figure5c_macro_f1_expanded_adipocyte_v1_record.txt").write_text(
 "Outlined Seurat adipocyte cells use five-state expanded reference; other scores use original references.\n"
 "Different class sets and calibration splits make row comparisons descriptive; other methods were not retrained.\n"+
 "".join(f"{p.name} SHA256 {hashlib.sha256(p.read_bytes()).hexdigest()}\n" for p in (original,expanded,Path(__file__))),encoding="utf-8")
