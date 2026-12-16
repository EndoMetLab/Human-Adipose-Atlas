from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import pandas as pd

root = Path("figures/weight_loss")
root.mkdir(parents=True, exist_ok=True)
data = pd.read_csv("study/results/fig6_cross_cohort_v1/cross_cohort_state_composition_comparison_v1.csv").set_index("state_id")
labels = {'MYE.012': 'MAMDC2/F13A1 resident Mac', 'MYE.013': 'NR4A-responsive macrophage', 'MYE.011': 'Lipid-associated macrophage', 'ASC.011': 'NTN1/PIEZO2 ECM ASC', 'ASC.005': 'CXCL14/SEMA3A adipogenic ASC', 'ADP.005': 'SAA1/SCD metabolic adipocyte', 'ADP.003': 'BTNL9/SLC27A2 adipocyte', 'ADP.002': 'ATP1B3/CIDEA oxidative adipocyte', 'ADP.006': 'NRCAM/TBX15 neural-adhesion'}
rows = []
for sid, label in labels.items():
    for cohort in ("SCP2849", "SCP3116"):
        v, n, q = [data.loc[sid, cohort + "_acc20_" + key] for key in ("delta_pp", "pairs", "FDR")]
        assert pd.notna(q) and n == int(n)
        rows.append(dict(state_id=sid, display_name=label, cohort=cohort, change_pp=v, paired_donors=int(n), FDR=q))
df = pd.DataFrame(rows)
df.to_csv(root/"Figure6g_source.csv", index=False)
out=root/"Fig6g_split_bars"
out.mkdir(exist_ok=True)
states=df.state_id.drop_duplicates().tolist()
names=df.drop_duplicates("state_id").set_index("state_id").loc[states,"display_name"]
plt.rcParams.update({"font.family":"Arial","svg.fonttype":"path","font.size":10})
fig,axs=plt.subplots(1,2,figsize=(10.7,4.25),sharex=True,sharey=True)
fig.subplots_adjust(left=.258,right=.932,bottom=.25,top=.845,wspace=.35)
red,blue,gray="#BE4941","#246D9D","#919AA1"
for ax,co,title in zip(axs,["SCP2849","SCP3116"],["SCP2849  |  V3 vs V1 (n = 14)","SCP3116  |  After vs before (n = 14–20)"]):
    z=df[df.cohort==co].set_index("state_id").loc[states]
    for j,(_,r) in enumerate(z.iterrows()):
        q=r.FDR
        c=gray if q>=.05 else blue if r.change_pp>0 else red
        ax.barh(j,r.change_pp,left=0,height=.49,color=c,zorder=3)
        ax.text(1.035,j,f"{q:.2g}",transform=ax.get_yaxis_transform(),va="center",
                color="#222D35" if q<.05 else "#6D777E",fontsize=9)
    ax.text(1.035,1.025,"FDR",transform=ax.transAxes,weight="bold",fontsize=9)
    ax.axvline(0,color="#56636C",lw=.9,zorder=2)
    for y in [2.5,4.5]:ax.axhline(y,color="#C4CBD0",lw=.65,ls="--")
    ax.set(xlim=(-51,51),ylim=(8.62,-.62),xticks=[-45,-30,-15,0,15,30,45],yticks=range(9))
    ax.set_title(title,loc="left",fontsize=11.2,weight="bold",pad=13)
    ax.grid(axis="x",color="#E2E8EB",lw=.65);ax.set_axisbelow(True)
    ax.tick_params(axis="y",length=0);ax.tick_params(axis="x",labelsize=9)
    ax.spines[["right","top"]].set_visible(False)
axs[0].set_yticklabels([s.replace("resident Mac","resident macrophage") for s in names],fontsize=9.5)
fig.text(.595,.134,"Mean paired change within mapped lineage nuclei (percentage points)",ha="center",fontsize=10)
fig.legend(handles=[Patch(fc=red,label="Significant decrease"),Patch(fc=blue,label="Significant increase"),Patch(fc=gray,label="Not significant")],loc="lower center",bbox_to_anchor=(.60,.009),ncol=3,frameon=False,fontsize=9.5)
for ext in ("svg","png","pdf"):fig.savefig(out/f"Figure6g_split_bars.{ext}",dpi=360,bbox_inches="tight",pad_inches=.08)
