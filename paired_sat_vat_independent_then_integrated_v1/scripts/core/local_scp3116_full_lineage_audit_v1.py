"""Donor-paired Stage 103 current-label mapping quality and sensitivity audit."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd

project=Path(__file__).resolve().parents[2]
out=project/"analysis/84_scp3116_full_lineage_mapping_v1"
old=project/"analysis/79_stage103_scp3116_paired_validation_v1"
dictionary=pd.read_csv(out/"expanded_state_dictionary.csv")
classes=dictionary[dictionary.core_transfer_class.astype(str).str.upper()=="TRUE"]
assert len(classes)==19
calls=[]
for lineage,path in [("Stromal_ASC",old/"stage103_asc_dual_reference_calls_v1.csv.gz"),
 ("Adipocyte",out/"Adipocyte_dual_reference_calls.csv.gz"),
 ("Myeloid_DC",out/"Myeloid_DC_dual_reference_calls.csv.gz")]:
 d=pd.read_csv(path);d["lineage"]=lineage
 assert d.cell_id.is_unique and d.donor_id.nunique()==25
 calls.append(d)
allcalls=pd.concat(calls,ignore_index=True)
assert not allcalls.cell_id.duplicated().any()

def exact_p(d):
 d=np.asarray(d,dtype=float);d=d[np.abs(d)>1e-12]
 def sums(x):
  s=np.array([0.])
  for a in x:s=np.r_[s+a,s-a]
  return s
 if not len(d):return 1.
 left=sums(d[:len(d)//2]);right=np.sort(sums(d[len(d)//2:]));cut=abs(d.sum())-1e-12
 return float(((len(right)-np.searchsorted(right,cut-left,side="left")).sum()+
   np.searchsorted(right,-cut-left,side="right").sum())/(len(left)*len(right)))
def bh(p):
 p=np.asarray(p);i=np.argsort(p);n=len(p)
 v=np.minimum.accumulate((p[i]*n/np.arange(1,n+1))[::-1])[::-1]
 q=np.empty(n);q[i]=np.minimum(v,1);return q
rows=[]
for threshold,field in [(0.6,"call060"),(.8,"call080")]:
 for lin,g in allcalls.groupby("lineage"):
  states=classes[classes.lineage==lin].state_id.tolist()
  assert set(g[field].unique()) <= set(states)|{"Unassigned"}
  grouped=g.groupby(["donor_id","condition"],observed=True)
  counts=grouped.size().rename("lineage_n").reset_index()
  accepted=g.assign(a=g[field]!="Unassigned").groupby(["donor_id","condition"],observed=True).a.sum().rename("accepted_n").reset_index()
  counts=counts.merge(accepted,on=["donor_id","condition"],validate="one_to_one")
  for state in states:
   tmp=g.assign(s=g[field]==state).groupby(["donor_id","condition"],observed=True).s.sum().rename("state_n").reset_index()
   d=counts.merge(tmp,on=["donor_id","condition"],validate="one_to_one")
   d["threshold"]=threshold;d["lineage"]=lin;d["state_id"]=state
   rows.append(d)
cells=pd.concat(rows,ignore_index=True)
cells["all_fraction"]=cells.state_n/cells.lineage_n
cells["accepted_fraction"]=cells.state_n/cells.accepted_n.replace(0,np.nan)
cells.to_csv(out/"donor_state_counts_v1.csv",index=False)
reports=[]
for (threshold,lin,sid),g in cells.groupby(["threshold","lineage","state_id"]):
 for denom in ["lineage_n","accepted_n"]:
  d=g[g[denom]>=20].copy()
  d["fraction"]=d.state_n/d[denom]
  p=d.pivot(index="donor_id",columns="condition",values="fraction").reindex(columns=["Obese","Weightloss"]).dropna()
  events=d.pivot(index="donor_id",columns="condition",values="state_n").reindex(index=p.index,columns=["Obese","Weightloss"]).sum(axis=1)
  diff=(p.Weightloss-p.Obese).to_numpy()
  eligible=len(diff)>=6 and (events>0).sum()>=4 and events.sum()>=10
  reports.append(dict(threshold=threshold,lineage=lin,state_id=sid,denominator=denom,n_pairs=len(diff),
   signal_pairs=int((events>0).sum()),events=int(events.sum()),mean_before=p.Obese.mean(),mean_after=p.Weightloss.mean(),
   mean_delta=diff.mean() if len(diff) else np.nan,n_up=int((diff>1e-12).sum()),n_down=int((diff< -1e-12).sum()),
   p=exact_p(diff) if eligible else np.nan))
tests=pd.DataFrame(reports);tests["FDR"]=np.nan
for _,ids in tests[tests.p.notna()].groupby(["threshold","denominator"]).groups.items():
 tests.loc[ids,"FDR"]=bh(tests.loc[ids,"p"].to_numpy())
tests=tests.merge(classes[["state_id","unified_state"]],on="state_id",validate="many_to_one")
tests.to_csv(out/"paired_state_tests_all_lineages_v1.csv",index=False)
coverage=cells.drop_duplicates(["threshold","lineage","donor_id","condition"]).copy()
coverage["accepted_fraction"]=coverage.accepted_n/coverage.lineage_n
coverage[["threshold","lineage","donor_id","condition","lineage_n","accepted_n","accepted_fraction"]].to_csv(
 out/"mapping_coverage_by_donor_v1.csv",index=False)
coverage_tests=[]
for (threshold,lin),g in coverage.groupby(["threshold","lineage"]):
 p=g[g.lineage_n>=20].pivot(index="donor_id",columns="condition",values="accepted_fraction").reindex(columns=["Obese","Weightloss"]).dropna()
 diff=(p.Weightloss-p.Obese).to_numpy()
 coverage_tests.append(dict(threshold=threshold,lineage=lin,n_pairs=len(diff),mean_before=p.Obese.mean(),mean_after=p.Weightloss.mean(),
  mean_delta=diff.mean(),p=exact_p(diff)))
cov=pd.DataFrame(coverage_tests);cov["FDR"]=np.nan
for _,ids in cov.groupby("threshold").groups.items():cov.loc[ids,"FDR"]=bh(cov.loc[ids,"p"].to_numpy())
cov.to_csv(out/"mapping_coverage_paired_tests_v1.csv",index=False)
asc_original=pd.read_csv(old/"stage103_paired_tests_v1.csv")
expected=asc_original[(asc_original.endpoint=="ASC.011")&(asc_original.threshold==.6)&(asc_original.denominator=="lineage_n")].iloc[0]
actual=tests[(tests.state_id=="ASC.011")&(tests.threshold==.6)&(tests.denominator=="lineage_n")].iloc[0]
assert expected.n_pairs==actual.n_pairs and np.isclose(expected.p,actual.p)
print("COVERAGE\n",cov.to_string(index=False))
print("STATE TESTS\n",tests[(tests.threshold==.6)&(tests.denominator=="lineage_n")][
 ["lineage","state_id","n_pairs","events","mean_before","mean_after","p","FDR"]].to_string(index=False))
inputs=[old/"stage103_asc_dual_reference_calls_v1.csv.gz",out/"Adipocyte_dual_reference_calls.csv.gz",
 out/"Myeloid_DC_dual_reference_calls.csv.gz",out/"expanded_state_dictionary.csv",Path(__file__)]
(out/"local_audit_manifest.json").write_text(json.dumps({"input_sha256":{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
 "note":"25 paired donors; primary all lineage denominator, sensitivity accepted-only; 0.6/0.8; BH 19 classes per threshold/denominator; post hoc exploratory"},indent=2))
