from pathlib import Path
import numpy as np
import pandas as pd
d=Path("./paired_sat_vat_independent_then_integrated_v1/analysis/weightloss_broad_cellchat_v1")
cs=["SCP2849","SCP3116"]
edge=pd.read_csv(d/"paired_weightloss_interclass_deltas.csv").pivot(index=["sender","receiver"],columns="cohort",values="delta").dropna()
edge=edge[(edge<0).all(axis=1)].copy()
edge["common_drop"]=-edge[cs].max(axis=1)
edge=edge.sort_values("common_drop",ascending=False)
edge.to_csv(d/"shared_decreases_directions.csv")
cols=["source","target","interaction_name","interaction_name_2"]
probs={}
for c in cs:
    for t in ["before","after"]:
        key=c+"_"+t
        a=pd.read_csv(d/(key+"_lr.csv.gz"))
        assert not a.duplicated(cols[:3]).any()
        probs[key]=a.set_index(cols).prob
        w=pd.read_csv(d/(key+"_weights.csv"))
        observed=a.groupby(["source","target"]).prob.sum()
        expected=w.iloc[:,2].to_numpy()
        assert np.allclose(observed.reindex(pd.MultiIndex.from_frame(w.iloc[:,:2]),fill_value=0),expected)
p=pd.DataFrame(probs);p["all_four_detected"]=p.notna().all(axis=1)
for c in cs:
    p[c+"_delta"]=p[c+"_after"].fillna(0)-p[c+"_before"].fillna(0)
dc=[c+"_delta" for c in cs]
p=p[(p[dc]<0).all(axis=1)].copy()
p["common_drop"]=-p[dc].max(axis=1)
p=p.reset_index().merge(edge.reset_index()[["sender","receiver"]],left_on=["source","target"],right_on=["sender","receiver"]).drop(columns=["sender","receiver"])
p=p.sort_values(["source","target","common_drop"],ascending=[True,True,False])
p.to_csv(d/"shared_decreases_LR_contributions.csv",index=False)
for s,t in edge.index:
    g=p[(p.source==s)&(p.target==t)]
    print(s,'>',t)
    print(g[["interaction_name_2",*dc,"all_four_detected"]].head(3).round(3).to_string(index=False,header=False))
    print("persistent:",g[g.all_four_detected].interaction_name_2.head(2).tolist())
