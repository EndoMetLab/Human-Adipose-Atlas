"""Recompute/display current-reference donor-level state changes by cohort."""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parents[2]/"analysis"
old=root/"78_stage102_scp2849_longitudinal_v1"
new=root/"80_scp2849_expanded_neural_mapping_v1"
cohort=root/"79_stage103_scp3116_paired_validation_v1"
dictionary=root/"76_stage100_adipose_reference_v1/stage100_state_dictionary_v1.csv"
out=root/"81_weightloss_current_state_shifts_v1"
out.mkdir(exist_ok=True)
states=pd.read_csv(dictionary).set_index("state_id")

def bh(p):
 p=np.asarray(p,dtype=float); idx=np.argsort(p); n=len(p)
 vals=np.minimum.accumulate((p[idx]*n/np.arange(1,n+1))[::-1])[::-1]
 q=np.empty(n);q[idx]=np.minimum(vals,1);return q

def exact_p(d):
 d=np.asarray(d);d=d[np.abs(d)>1e-12]
 def sums(x):
  s=np.array([0.])
  for t in x:s=np.r_[s+t,s-t]
  return s
 if not len(d):return 1.
 a=sums(d[:len(d)//2]);b=np.sort(sums(d[len(d)//2:]))
 cut=abs(d.sum())-1e-12
 return ((len(b)-np.searchsorted(b,cut-a,side="left")).sum()+np.searchsorted(b,-cut-a,side="right").sum())/(len(a)*len(b))

o=pd.read_csv(old/"stage102_paired_state_tests_v1.csv")
n=pd.read_csv(new/"stage102_paired_state_tests_v1.csv")
merged=pd.concat([o[(o.threshold==.6)&(o.lineage!="Adipocyte")],n[n.threshold==.6]],ignore_index=True)
assert not merged.duplicated(["state_id","contrast"]).any()
valid=merged.p.notna()
merged["FDR_joint"]=np.nan
merged.loc[valid,"FDR_joint"]=bh(merged.loc[valid,"p"])
merged.to_csv(out/"SCP2849_all_states_paired_tests_v1.csv",index=False)

calls=pd.read_csv(cohort/"stage103_asc_dual_reference_calls_v1.csv.gz")
assert calls.cell_id.is_unique and calls.donor_id.nunique()==25
counts=calls.groupby(["donor_id","condition"]).size().rename("lineage_n").reset_index()
ascstates=states[(states.lineage=="Stromal_ASC") & (states.core_transfer_class.astype(str).str.upper()=="TRUE")].index.tolist()
assert len(ascstates)==7
records=[]
for sid in ascstates:
 c=calls.assign(state_n=calls.call060.eq(sid).astype(int)).groupby(["donor_id","condition"]).state_n.sum().reset_index()
 d=counts.merge(c,on=["donor_id","condition"],validate="one_to_one")
 d=d[d.lineage_n>=20].copy();d["frac"]=d.state_n/d.lineage_n
 p=d.pivot(index="donor_id",columns="condition",values="frac").reindex(columns=["Obese","Weightloss"]).dropna()
 events=d.pivot(index="donor_id",columns="condition",values="state_n").reindex(index=p.index,columns=["Obese","Weightloss"]).sum(axis=1)
 diff=(p.Weightloss-p.Obese).to_numpy()
 testable=len(diff)>=6 and (events>0).sum()>=4 and events.sum()>=10
 records.append(dict(state_id=sid,n_pairs=len(diff),events=int(events.sum()),signal_pairs=int((events>0).sum()),
                     mean_from=p.Obese.mean(),mean_to=p.Weightloss.mean(),mean_delta=diff.mean() if len(diff) else np.nan,
                     testable=testable,p=exact_p(diff) if testable else np.nan))
sc=pd.DataFrame(records);sc["FDR_exploratory"]=np.nan
mask=sc.p.notna();sc.loc[mask,"FDR_exploratory"]=bh(sc.loc[mask,"p"])
sc.to_csv(out/"SCP3116_ASC_exploratory_paired_tests_v1.csv",index=False)

plt.rcParams.update({"font.family":"Arial","svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
colors={"Adipocyte":"#D28E2C","Stromal_ASC":"#3A8F78","Myeloid_DC":"#5B6EA6"}
def label(s):
 return states.loc[s,"unified_state"]
def dotplot102():
 z=merged[merged.contrast.isin(["v2_v1","v3_v1"]) & merged.p.notna() & (merged.state_id!="ADP.006")].copy()
 ordered=sorted(z.state_id.unique(),key=lambda s:(["Adipocyte","Stromal_ASC","Myeloid_DC"].index(states.loc[s,"lineage"]),label(s)))
 fig,axes=plt.subplots(1,2,sharey=True,figsize=(12.5,max(7.8,len(ordered)*.38)))
 for ax,contrast,title in zip(axes,["v2_v1","v3_v1"],["Visit 2 vs visit 1","Visit 3 vs visit 1"]):
  sub=z[z.contrast==contrast].set_index("state_id")
  for i,sid in enumerate(ordered):
   if sid not in sub.index:continue
   r=sub.loc[sid];q=max(r.FDR_joint,1e-12)
   ax.scatter(100*r.mean_delta,i,s=30+55*min(-np.log10(q),4),
    color=("#3976B5" if r.mean_delta>0 else "#C84F45" if r.mean_delta<0 else "#999999"),
    edgecolor="#333333",linewidth=.4,zorder=3)
  ax.axvline(0,color="#888888",ls="--",lw=.8)
  for k in range(1,len(ordered)):
   if states.loc[ordered[k],"lineage"] != states.loc[ordered[k-1],"lineage"]:
    ax.axhline(k-.5,color="#AEB8BF",lw=.8,zorder=1)
  ax.set_title(title,fontweight="bold");ax.grid(axis="x",color="#E5E9EC");ax.set_axisbelow(True)
  ax.set_xlabel("Mean paired change (percentage points)",fontweight="bold")
 axes[0].set_yticks(range(len(ordered)),[label(s) for s in ordered],fontsize=12,fontweight="bold")
 axes[0].invert_yaxis()
 fig.suptitle("SCP2849: longitudinal state fractions",fontweight="bold")
 for q in [.05,.01,.001]:
  axes[1].scatter([],[],s=30+55*min(-np.log10(q),4),color="#AAAAAA",edgecolor="#333",label=f"FDR {q:g}")
 axes[1].legend(title="Dot size",loc="lower right",fontsize=8,frameon=False)
 fig.tight_layout(rect=(0,0,1,.97))
 for ext in ["png","svg"]:fig.savefig(out/f"SCP2849_current_state_shifts_v1.{ext}",dpi=450,bbox_inches="tight")
 plt.close(fig)
def dotplot103():
 z=sc[sc.testable].sort_values("mean_delta")
 fig,ax=plt.subplots(figsize=(9,4.8))
 for i,r in enumerate(z.itertuples()):
  ax.scatter(100*r.mean_delta,i,s=35+55*min(-np.log10(max(r.FDR_exploratory,1e-12)),4),
   color=colors["Stromal_ASC"],edgecolor="#333",linewidth=.4,zorder=3)
  ax.annotate(f"n={r.n_pairs}; FDR={r.FDR_exploratory:.2g}",(100*r.mean_delta,i),xytext=(7,0),
    textcoords="offset points",va="center",fontsize=8)
 ax.axvline(0,color="#888",ls="--",lw=.8);ax.grid(axis="x",color="#E5E9EC");ax.set_axisbelow(True)
 ax.set_yticks(range(len(z)),[label(s) for s in z.state_id],fontsize=9)
 ax.set_xlabel("Mean paired change (percentage points)",fontweight="bold")
 ax.set_title("SCP3116: ASC state fractions",fontweight="bold")
 fig.tight_layout()
 for ext in ["png","svg"]:fig.savefig(out/f"SCP3116_ASC_exploratory_state_shifts_v1.{ext}",dpi=450,bbox_inches="tight")
 plt.close(fig)
dotplot102();dotplot103()
files=[old/"stage102_paired_state_tests_v1.csv",new/"stage102_paired_state_tests_v1.csv",
       cohort/"stage103_asc_dual_reference_calls_v1.csv.gz",dictionary,Path(__file__)]
(out/"reproducibility.txt").write_text(
 "State fractions use all QC lineage nuclei; dual-reference agreement at minimum score >=0.60.\n"
 "SCP2849: original ASC/myeloid models, expanded five-state adipocyte model; exact paired sign-flip tests; BH recomputed across all testable states and 3 contrasts.\n"
 "ADP.006 remains in results and FDR family but is omitted from the figure because mapping coverage and specificity are unstable.\n"
 "SCP3116: seven ASC classes only; exploratory exact paired sign-flip; BH over testable ASC states; requires >=20 nuclei each sample, >=6 donors, >=4 donors with events and >=10 events.\n"
 "SCP3116 ASC.011 was a prespecified endpoint in Stage 103; its original two-endpoint primary FDR is distinct from exploratory seven-state BH.\n"
 "No SCP3116 adipocyte or myeloid state mapping inferred. Points are percentage-point changes, not edgeR logFC.\n"+
 "\n".join(f"{p.name} SHA256 {hashlib.sha256(p.read_bytes()).hexdigest()}" for p in files),encoding="utf-8")
