import numpy as np,pandas as pd,h5py
from pathlib import Path
from scipy.sparse import csr_matrix
rng=np.random.default_rng(1213)
h=h5py.File('../../../SCP3116/global_miranda_only_scp_lite.h5ad')
def read(k):
 x=h[k];c=x['codes'][:];assert c.min()>=0
 return x['categories'].asstr()[:][c]
g1=pd.Index(Path('genes.txt').read_text().splitlines())
g2=pd.Index(read('raw/var/feature3'))
assert g1.is_unique and g2.is_unique
shared=set(g1)&set(g2)
sets={r.term:r.genes.split(';') for r in pd.read_csv('../depot_continuous_v1/sets.csv').itertuples()}
lins=['Adipocyte','Stromal_ASC','Myeloid_DC']
coverage=[]
for key,v in sets.items():
 sets[key]=sorted(set(v)&shared)
 coverage.append([key,len(v),len(sets[key]),';'.join(sets[key])])
pd.DataFrame(coverage,columns=['term','original','used','genes']).to_csv('coverage.csv',index=False)
print([r[:3] for r in coverage],flush=True)
markers='NTN1 PIEZO2 NRCAM TBX15 SAA1 SCD'.split()
def score(co,g,m,ptr,ind,dat):
 ii=[];jj=[]
 for k,v in enumerate(sets.values()):
  ii.extend(g.get_indexer(v));jj.extend([k]*len(v))
 mat=csr_matrix((np.ones(len(ii)),(ii,jj)),shape=(len(g),len(sets)))
 mat=(mat@csr_matrix(np.diag(1/mat.sum(0).A1))).tocsr()
 mk=g.get_indexer(markers);assert min(mk)>=0
 out=[]
 for start in range(0,len(m),512):
  stop=min(len(m),start+512)
  a,b=ptr[start],ptr[stop]
  ix=np.flatnonzero(m.lineage.iloc[start:stop].notna()&m.visit.iloc[start:stop].isin([1,3]))
  if not len(ix):continue
  v=dat[a:b];assert (v==np.rint(v)).all() and v.min()>0
  x=csr_matrix((v.astype(int),ind[a:b],ptr[start:stop+1]-a),shape=(stop-start,len(g)))[ix]
  x.sort_indices();assert x.has_canonical_format
  u=x.sum(1).A1;nf=np.diff(x.indptr)
  ok=(u>=500)&(nf>=200)
  if not ok.any():continue
  x=x[ok];u=u[ok]
  t=m.iloc[start+ix[ok]].copy()
  t['umi']=u;t['nf']=nf[ok];t['mt']=x[:,g.str.startswith('MT-')].sum(1).A1/u
  t[markers]=np.log1p(x[:,mk].toarray()*1e4/u[:,None])
  w=np.zeros(x.nnz);z=np.zeros(x.nnz)
  for i,(a,b) in enumerate(zip(x.indptr[:-1],x.indptr[1:])):
   val=x.data[a:b]
   hist=np.bincount(val)
   r=b-a-np.cumsum(hist)+(hist+1)*.5
   w[a:b]=np.maximum(0,1-r[val]/1500)
   j,c=np.unique(np.searchsorted(val.cumsum(),rng.choice(u[i],500,replace=False),side='right'),return_counts=True)
   hist=np.bincount(c)
   z[a+j]=1-(len(j)-np.cumsum(hist)+(hist+1)*.5)[c]/1500
  for prefix,data in [('',w),('depth_',z)]:
   x.data=data
   t[[prefix+k for k in sets]]=(x@mat).toarray()
  out.append(t)
 df=pd.concat(out,ignore_index=True)
 print(co,df.groupby(['lineage','visit']).size(),flush=True)
 df.to_pickle(co+'.pkl')
m=pd.read_csv('meta.csv').rename(columns={'labels_major':'lineage'})
m.lineage=m.lineage.map(dict(zip(['Adipocytes','ASPCs','Myeloid immune cells'],lins)))
m.visit=m.visit.str[-1].astype(int)
score('SCP2849',g1,m,np.fromfile('raw.p','i4'),np.memmap('raw.i','i4','r'),np.memmap('raw.x','f8','r'))
m=pd.DataFrame(dict(donor=read('obs/donor_id'),lineage=read('obs/cell_type_level1'),visit=read('obs/condition')))
m.visit=m.visit.map({'Obese':1,'Weightloss':3})
m.lineage=m.lineage.map(dict(zip(['Adipocytes','APC','Myeloid'],lins)))
x=h['raw/X']
score('SCP3116',g2,m,x['indptr'][:],x['indices'],x['data'])
