from pathlib import Path
import numpy as np
import pandas as pd
import h5py
from scipy.sparse import csr_matrix
from scipy.stats import false_discovery_control

base=Path(".")
a=base/"paired_sat_vat_independent_then_integrated_v1/analysis"
out=a/"weightloss_LAMA2_integrins_v1"
genes=["LAMA2","ITGA7","ITGA9","ITGB1"]
metrics=genes+["R7","R9","LR7","LR9"]
def calls(pat,state):
    d=pd.read_csv(next(a.glob(pat))).query("call060==@state").copy()
    assert d.agree.all() and d.min_score.min()>=.6 and d.cell_id.is_unique
    return d.rename(columns={"donor_id":"donor","condition":"visit"})[["cell_id","donor","visit","call060"]]
def getcalls(co):
    pats=["78*/stage102_dual*gz","80*/stage102_dual*gz"] if co=="SCP2849" else ["79*/*asc_dual*gz","84*/Adipocyte_dual*gz"]
    return pd.concat([calls(p,s) for p,s in zip(pats,["ASC.006","ADP.006"])],ignore_index=True)
def scp3116(c):
    with h5py.File(base/"SCP3116/global_miranda_only_scp_lite.h5ad") as f:
        o=f["obs"]; idx=pd.Index(o["_index"].asstr()[:]); ids=idx.get_indexer(c.cell_id)
        assert min(ids)>=0
        for k,g in [("donor_id","donor"),("condition","visit")]:
            v=o[k]["categories"].asstr()[:][o[k]["codes"][:]]
            assert (v[ids]==c[g]).all()
        v=f["raw/var"]; node=v[v.attrs["_index"]]
        names=node["categories"].asstr()[:][node["codes"][:]] if isinstance(node,h5py.Group) else node.asstr()[:]
        gi=pd.Index(names).get_indexer(genes)
        assert min(gi)>=0
        raw=f["raw/X"];ptr=raw["indptr"][:];vals=np.empty((len(ids),5))
        for i in range(0,len(idx),512):
            j=min(len(idx),i+512); sel=np.where((ids>=i)&(ids<j))[0]
            if not len(sel):continue
            lo,hi=ptr[i],ptr[j]
            m=csr_matrix((raw["data"][lo:hi],raw["indices"][lo:hi],ptr[i:j+1]-lo),shape=(j-i,raw.attrs["shape"][1]))[ids[sel]-i]
            assert (m.data>=0).all() and np.array_equal(m.data,np.rint(m.data))
            vals[sel]=np.column_stack([np.asarray(m.sum(1)).ravel(),m[:,gi].toarray()])
        return c.assign(**dict(zip(["lib"]+genes,vals.T)))
def exact(d):
    sums=np.array([0.])
    for v in d:sums=np.r_[sums+v,sums-v]
    return (abs(sums)>=abs(sum(d))-1e-12).mean()
rows=[];don=[]; agg=[]
for cohort,before,after in [("SCP2849","visit1","visit3"),("SCP3116","Obese","Weightloss")]:
    c=getcalls(cohort).query("visit in [@before,@after]").copy()
    if cohort=="SCP2849":
        x=c.merge(pd.read_csv(out/"SCP2849_four_gene_raw.csv"),on=["cell_id","donor","visit"],validate="one_to_one")
    else:x=scp3116(c)
    assert len(x)==len(c) and x.cell_id.is_unique and min(x.lib)>0
    assert (x[genes]>=0).all().all() and np.array_equal(x[genes],np.rint(x[genes]))
    for g in genes:
        x[g+"_det"]=x[g]>0
        x[g]=np.log1p(1e4*x[g]/x.lib)
    z=x.groupby(["donor","visit","call060"])[genes+[g+"_det" for g in genes]].mean()
    z["n"]=x.groupby(["donor","visit","call060"]).size()
    agg.append(z.reset_index().assign(cohort=cohort))
    s=z.xs("ASC.006",level="call060");r=z.xs("ADP.006",level="call060")
    v=s[["LAMA2","n"]].rename(columns={"n":"n_sender"}).join(r[["ITGA7","ITGA9","ITGB1","n"]].rename(columns={"n":"n_receiver"}),how="inner")
    for k in ["7","9"]:
        v["R"+k]=np.sqrt(v["ITGA"+k]*v.ITGB1)
        v["LR"+k]=np.sqrt(v.LAMA2*v["R"+k])
    for threshold in [10,5]:
        elig=v.query("n_sender>=@threshold and n_receiver>=@threshold")
        pre=elig.xs(before,level="visit");post=elig.xs(after,level="visit")
        ix=pre.index.intersection(post.index)
        assert len(ix)=={("SCP2849",10):13,("SCP2849",5):14,("SCP3116",10):4,("SCP3116",5):6}[cohort,threshold]
        for g in metrics:
            y=pre.loc[ix,g];t=post.loc[ix,g];delta=t-y
            don.append(pd.DataFrame(dict(cohort=cohort,threshold=threshold,metric=g,donor=ix,before=y.values,after=t.values,delta=delta.values)))
            rows.append(dict(cohort=cohort,min_n=threshold,metric=g,pairs=len(ix),before=y.mean(),after=t.mean(),delta=delta.mean(),median_delta=delta.median(),up=(delta>1e-12).sum(),down=(delta< -1e-12).sum(),ties=(abs(delta)<=1e-12).sum(),p=exact(delta) if cohort=="SCP2849" else np.nan))
df=pd.DataFrame(rows);df["BH"]=np.nan
for n in (5,10):
    for primary in (True,False):
        ii=(df.cohort=="SCP2849")&(df.min_n==n)&(df.metric.str.startswith("LR")==primary)
        df.loc[ii,"BH"]=false_discovery_control(df.loc[ii,"p"])
df.to_csv(out/"results.csv",index=False)
pd.concat(don).to_csv(out/"donor_changes.csv",index=False)
pd.concat(agg).to_csv(out/"donor_state_expression_and_detection.csv",index=False)
print(df.round(5).to_string(index=False))
