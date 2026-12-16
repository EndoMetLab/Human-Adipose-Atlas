"""Figure 5d: original representative lineages plus expanded adipocyte model."""
from pathlib import Path
import hashlib
import textwrap
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[2]
out = root / "analysis/79_neural_adhesion_mapping_sensitivity_v1"
base = root / "analysis/76_stage100_adipose_reference_v1/figure5_reference_mapping_cohort_labels_v1/source_data/figure5c_state_selection_source.csv"
extra = out / "stage100_transfer_per_state_v1.csv"
old = pd.read_csv(base)
new = pd.read_csv(extra)
new = new[(new["mode"]=="forced_label") & (new.model=="Seurat") & (new.lineage=="Adipocyte")]
order = [
 ("ATP1B3/CIDEA oxidative adipocyte","ATP1B3/CIDEA oxidative","Adipocyte"),
 ("BTNL9/SLC27A2-EBF2/ALDH1A1 adipocyte","BTNL9/SLC27A2-EBF2/ALDH1A1","Adipocyte"),
 ("NRCAM/TBX15 neural-adhesion adipocyte","NRCAM/TBX15 neural adhesion","Adipocyte"),
 ("EPHA3/NRP1 guidance-associated ASC","EPHA3/NRP1 guidance-associated","Stromal/ASC"),
 ("KIF21A/SOX6-CLDN1/IGFBP2 progenitor ASC","KIF21A/SOX6-CLDN1/IGFBP2","Stromal/ASC"),
 ("PLAC8 monocyte","PLAC8 monocyte","Myeloid/DC"),
 ("Lipid-associated macrophage","Lipid-associated macrophage","Myeloid/DC"),
]
records=[]
for full,short,lin in order:
    if lin=="Adipocyte":
        vals=new[new.state_label==full].set_index("train_cohort")
        assert set(vals.index)=={"CAP","GSE176171"}
        a,b=vals.loc["CAP","f1"],vals.loc["GSE176171","f1"]
        source="expanded adipocyte reference"
    else:
        row=old[old.state_label==full]
        assert len(row)==1
        a,b=row.CAP.item(),row.GSE176171.item()
        source="original lineage reference"
    records.append(dict(state=full,display_name=short,lineage=lin,cohort1_to_2=a,cohort2_to_1=b,model=source))
d=pd.DataFrame(records)
plt.rcParams.update({"font.family":"Arial","svg.fonttype":"none","font.size":11,"font.weight":"bold",
 "axes.labelweight":"bold","axes.titleweight":"bold","axes.spines.top":False,"axes.spines.right":False})
fig,ax=plt.subplots(figsize=(9.2,4.8))
y=np.arange(len(d))
ax.hlines(y,d.cohort1_to_2,d.cohort2_to_1,color="#B6BDC2",lw=1.5,zorder=1)
ax.scatter(d.cohort1_to_2,y,marker="o",s=76,color="#347B9D",edgecolors="white",linewidths=.5,zorder=3,label="Cohort 1 to Cohort 2")
ax.scatter(d.cohort2_to_1,y,marker="s",s=65,color="#9A6793",edgecolors="white",linewidths=.5,zorder=3,label="Cohort 2 to Cohort 1")
ax.set_yticks(y,[textwrap.fill(x,31) for x in d.display_name])
ax.set(xlim=(-.03,1.03),xlabel="State-level F1",ylim=(len(d)-.5,-.5))
ax.set_xticks([0,.25,.5,.75,1])
ax.tick_params(axis="y",length=0,pad=8)
ax.grid(axis="x",color="#E4E8EB",lw=.65)
ax.set_axisbelow(True)
for i in (3,5): ax.axhline(i-.5,color="#BEC6CC",lw=.8)
for lineage in ("Adipocyte","Stromal/ASC","Myeloid/DC"):
    pos=np.flatnonzero(d.lineage==lineage)
    ax.text(1.02,pos.mean(),lineage,transform=ax.get_yaxis_transform(),rotation=90,va="center",ha="left",fontsize=9.5)
ax.spines["left"].set_visible(False)
ax.set_title("Transfer of representative cell states",pad=48)
ax.legend(loc="lower left",bbox_to_anchor=(0,1.02),ncol=1,handletextpad=.5,frameon=False,fontsize=9)
fig.subplots_adjust(left=.43,right=.92,top=.75,bottom=.14)
stem=out/"figure5d_representative_states_expanded_adipocyte_v1"
fig.savefig(str(stem)+".png",dpi=600,bbox_inches="tight",pad_inches=.15,facecolor="white")
fig.savefig(str(stem)+".svg",bbox_inches="tight",pad_inches=.15,facecolor="white")
plt.close(fig)
d.to_csv(str(stem)+"_source.csv",index=False)
(out/"figure5d_representative_states_expanded_adipocyte_v1_record.txt").write_text(
 "Seurat anchors forced-label F1. Three adipocyte rows use expanded five-class reference; other rows original Stage 100 reference.\n"
 "Do not represent as one common model across lineages; test nuclei are not donor-level independent replicates.\n"+
 "".join(f"{p.name} SHA256 {hashlib.sha256(p.read_bytes()).hexdigest()}\n" for p in (base,extra,Path(__file__))),encoding="utf-8")
