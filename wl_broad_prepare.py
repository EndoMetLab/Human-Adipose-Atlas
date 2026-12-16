from pathlib import Path
import gzip
import numpy as np
import pandas as pd
import h5py
from scipy.sparse import csr_matrix, vstack
from scipy.io import mmwrite

base=Path(".")
out=base/"paired_sat_vat_independent_then_integrated_v1/analysis/weightloss_broad_cellchat_v1"
out.mkdir(exist_ok=True)
def select(d,co):
    assert not d.isna().any().any() and d.cell.is_unique
    n=d.groupby(["donor","group","time"]).size().unstack(fill_value=0)
    n["n_take"]=n.min(axis=1).clip(upper=75)
    n["paired_ok"]=n.n_take>=20
    ok=n.paired_ok.groupby("group").sum()>=np.ceil(d.donor.nunique()/2)
    n["keep"]=n.paired_ok & n.index.get_level_values("group").map(ok)
    n.to_csv(out/f"{co}_support.csv")
    rng=np.random.default_rng(9101)
    sizes=n[n.keep].n_take.to_dict()
    parts=[g.iloc[rng.choice(len(g),sizes[(don,gr)],replace=False)] for (don,gr,t),g in d.groupby(["donor","group","time"]) if (don,gr) in sizes]
    m=pd.concat(parts).sort_index()
    m.to_csv(out/f"{co}_meta.csv",index=False)
    print(co,m.groupby(["group","time"]).size().unstack(),flush=True)
    return m
a=pd.read_csv(base/"SCP2849/ATLAS_metadata.tsv",sep="\t",skiprows=[1])
ma={"Adipocytes":"Adipocyte","ASPCs":"Stromal/ASC","ECs":"Endothelial","Myeloid immune cells":"Myeloid/DC","Pericytes":"Pericyte/SMC","SMCs":"Pericyte/SMC","Lymphoid immune cells":"Lymphoid","Mast cells":"Mast","Lymphatic ECs":"Lymphatic endothelial"}
a=a[a.visit.isin(["visit1","visit3"])]
select(pd.DataFrame(dict(cell=a.NAME,group=a.labels_major.map(ma),donor=a.donor_id,time=a.visit.map({"visit1":"before","visit3":"after"}))),"SCP2849")
with h5py.File(base/"SCP3116/global_miranda_only_scp_lite.h5ad") as f:
    def decode(node):
        if isinstance(node,h5py.Dataset):return node.asstr()[:]
        codes=node["codes"][:];assert min(codes)>=0
        return node["categories"].asstr()[:][codes]
    o=f["obs"];mb={"Adipocytes":"Adipocyte","APC":"Stromal/ASC","Endothelial":"Endothelial","Lymphatic":"Lymphatic endothelial","Lymphoid":"Lymphoid","Mast":"Mast","Mural":"Pericyte/SMC","Myeloid":"Myeloid/DC"}
    d=pd.DataFrame(dict(cell=decode(o["_index"]),donor=decode(o["donor_id"]),group=pd.Series(decode(o["cell_type_level1"])).map(mb),time=pd.Series(decode(o["condition"])).map({"Obese":"before","Weightloss":"after"}))).dropna(subset=["time"])
    m=select(d,"SCP3116");ids=m.index.to_numpy();raw=f["raw/X"];ptr=raw["indptr"][:];blocks=[]
    for i in range(0,len(ptr)-1,512):
        j=min(i+512,len(ptr)-1);ix=ids[(ids>=i)&(ids<j)]
        if not len(ix):continue
        lo,hi=ptr[i],ptr[j]
        blocks.append(csr_matrix((raw["data"][lo:hi],raw["indices"][lo:hi],ptr[i:j+1]-lo),shape=(j-i,raw.attrs["shape"][1]))[ix-i])
    mat=vstack(blocks);assert mat.shape[0]==len(m) and (mat.data==np.rint(mat.data)).all()
    with gzip.open(out/"SCP3116_counts.mtx.gz","wb",compresslevel=2) as g:mmwrite(g,mat.T,field="integer")
    v=f["raw/var"];genes=decode(v[v.attrs["_index"]]);assert len(set(genes))==mat.shape[1]
    (out/"SCP3116_genes.txt").write_text("\n".join(genes)+"\n",encoding="utf8")
