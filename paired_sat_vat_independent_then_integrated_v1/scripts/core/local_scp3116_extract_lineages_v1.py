"""Extract raw UMI adipocyte and myeloid queries for paired SCP3116 mapping."""
from pathlib import Path
import gzip,hashlib,json,sys
import h5py,numpy as np,pandas as pd
from scipy import sparse
from scipy.io import mmwrite
from anndata.io import read_elem

project=Path(__file__).resolve().parents[2]
source=project.parent/"SCP3116/global_miranda_only_scp_lite.h5ad"
out=project/"analysis/84_scp3116_full_lineage_mapping_v1"
ref=project/"analysis/76_stage100_adipose_reference_v1"
targets={"Adipocyte":"Adipocytes","Myeloid_DC":"Myeloid"}
foldgenes={}
for lin in targets:
 for cohort in ("CAP","GSE176171"):
  p=(out/f"{cohort}__Adipocyte_genes.txt" if lin=="Adipocyte"
     else ref/f"stage100_{cohort}__Myeloid_DC_features.txt")
  genes=p.read_text().splitlines()
  assert len(genes)==len(set(genes))
  foldgenes[cohort,lin]=genes
with h5py.File(source,"r") as h:
 obs=read_elem(h["obs"]);var=read_elem(h["raw/var"]);raw=h["raw/X"]
 assert raw.attrs["encoding-type"]=="csr_matrix" and tuple(raw.attrs["shape"])==(len(obs),len(var))
 assert obs.index.is_unique and var.index.is_unique and set(obs.dataset)=={"Miranda_et_al_2025"}
 pair=obs[obs.condition.isin(["Obese","Weightloss"])][["donor_id","condition","biosample_id"]].drop_duplicates()
 p=pair.pivot(index="donor_id",columns="condition",values="biosample_id")
 assert len(p)==25 and not p.isna().any().any()
 features={}
 for lin in targets:
  requested={x.replace("_","-") for cohort in ("CAP","GSE176171") for x in foldgenes[cohort,lin]}
  features[lin]=var.index[var.index.isin(requested)].tolist()
  for cohort in ("CAP","GSE176171"):
   assert len(set(features[lin])&{x.replace("_","-") for x in foldgenes[cohort,lin]})>=750
 ptr=raw["indptr"][:];nf=np.diff(ptr)
 chunks={k:[] for k in targets}; rows={k:[] for k in targets}
 cond=obs.condition.isin(["Obese","Weightloss"]).to_numpy()
 for start in range(0,len(obs),384):
  stop=min(start+384,len(obs))
  masks={lin:np.flatnonzero(cond[start:stop] & obs.cell_type_level1.iloc[start:stop].eq(name).to_numpy()) for lin,name in targets.items()}
  if not any(len(v) for v in masks.values()):continue
  a,b=ptr[start],ptr[stop];v=raw["data"][a:b]
  assert (np.isfinite(v)&(v>0)&(v==np.rint(v))).all()
  m=sparse.csr_matrix((v.astype(np.int32),raw["indices"][a:b],ptr[start:stop+1]-a),shape=(stop-start,len(var)))
  m.sort_indices();assert m.has_canonical_format
  umi=np.asarray(m.sum(axis=1)).ravel()
  for lin,idx in masks.items():
   idx=idx[(umi[idx]>=500)&(nf[start:stop][idx]>=200)]
   if len(idx):
    chunks[lin].append(m[idx,:][:,var.index.get_indexer(features[lin])])
    rows[lin].extend(start+idx)
for lin in targets:
 meta=obs.iloc[rows[lin]][["donor_id","condition","biosample_id","cell_type_level1"]].copy()
 meta.index.name="cell_id"
 assert meta.index.is_unique and meta.donor_id.nunique()==25
 mat=sparse.vstack(chunks[lin],format="csr")
 assert mat.shape==(len(meta),len(features[lin]))
 meta.to_csv(out/f"{lin}_query_metadata.csv")
 (out/f"{lin}_query_features.txt").write_text("\n".join(features[lin])+"\n",encoding="utf-8")
 with gzip.open(out/f"{lin}_query_counts.mtx.gz","wb",compresslevel=3) as f:
  mmwrite(f,mat.T,field="integer",symmetry="general")
 print(lin,len(meta),len(features[lin]),flush=True)
manifest={"input":str(source),"bytes":source.stat().st_size,"qc":"nUMI>=500, nFeature>=200",
 "labels":targets,"script_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
(out/"query_extraction_audit.json").write_text(json.dumps(manifest,indent=2),encoding="utf-8")
