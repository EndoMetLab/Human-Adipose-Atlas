from pathlib import Path
import sys,glob,numpy as np,pandas as pd
from scipy.sparse import csr_matrix
from scipy.stats import rankdata
root=Path('../depot_split_v1')
c=sys.argv[1]
co={'C1':'CAP','C2':'GSE176171'}[c]
def genes(c):return pd.Index((root/(c+'.genes')).read_text().splitlines())
g=genes(c)
ban=set('NRCAM TBX15 GRIA4 ABLIM3 SAA1 SCD IGF1 PCK1 ITGA11 NTN1 PIEZO2'.split())
shared=(set(genes('C1'))&set(genes('C2')))-ban
wanted=Path('pathways.txt').read_text().splitlines()
sets={}
for f in sorted(Path('..').glob('82_stage*/*.gmt')):
 for line in open(f, encoding='utf-8'):
  t,_,*a=line.strip().split('\t')
  if t in wanted: sets[t]=sorted(set(a)&shared)
sets={t:sets[t] for t in wanted}
assert len(sets)==19 and all(set(a)<=shared for a in sets.values())
ii=[];jj=[]
for j,a in enumerate(sets.values()):
 ii.extend(g.get_indexer(a));jj.extend([j]*len(a))
mat=csr_matrix((np.ones(len(ii)),(ii,jj)),shape=(len(g),len(sets)))
mat=mat.multiply(1/np.asarray(mat.sum(0))).tocsr()
if c=='C1':pd.DataFrame([[k,len(v),';'.join(v)] for k,v in sets.items()],columns=['term','size','genes']).to_csv('sets.csv',index=False)
def load(prefix,n,ng):
 def a(k):return np.memmap(str(prefix)+'.'+k,dtype=np.int32,mode='r')
 return csr_matrix((a('x'),a('i'),a('p')),shape=(n,ng))
def asc():
 m=pd.read_csv(glob.glob('../66*/*Stromal*gz')[0]).query('dataset==@co').reset_index(drop=True)
 feat=pd.read_csv('../../../GSE176171/GSE176171_Hs10X.counts.features.tsv.gz',sep='\t',header=None)
 feat[0]=feat[0].str.split('.').str[0]
 if c=='C1':
  a=pd.read_csv(root/'cap.genes',header=None)[0].str.split('.').str[0]
  names=a.map(feat.drop_duplicates(0).set_index(0)[1]).fillna(a)
  x=load('asc',len(m),len(names))
 else:
  i,j,v=np.memmap('asc2.bin',mode='r',dtype='int32').reshape(-1,3).T
  names=feat[1]
  x=csr_matrix((v,(i,j)),shape=(len(m),len(names)))
 ind=g.get_indexer(names)
 assert min(ind)>=0
 x=x@csr_matrix((np.ones(len(ind),np.int32),(np.arange(len(ind)),ind)),shape=(len(ind),len(g)))
 pair=m.groupby('donor_id').depot.transform('nunique')==2
 assert pair.sum()==(40256 if c=='C1' else 24768)
 return m[pair].reset_index(drop=True),x[pair.to_numpy()]
out=[];audit=[]
def score(m,x,markers):
 assert m.cell_id.is_unique and x.data.min()>0
 umi=x.sum(1).A1
 nf=np.diff(x.indptr)
 mt=x[:,g.str.startswith('MT-')].sum(1).A1/umi
 if 'umi' in m:assert np.all(m.umi==umi)
 s=np.zeros((len(m),2*len(sets)))
 for start in range(0,len(m),800):
  sl=slice(start,start+800)
  z=x[sl].astype(float)
  w=np.empty(z.nnz,np.float32)
  for a,b in zip(z.indptr[:-1],z.indptr[1:]):
   val=z.data[a:b].astype(int)
   hist=np.bincount(val)
   r=b-a-np.cumsum(hist)+(hist+1)*.5
   w[a:b]=np.maximum(0,1-r[val]/1500)
  z.data=np.log1p(z.data*np.repeat(1e4/umi[sl],np.diff(z.indptr)))
  s[sl,len(sets):]=(z@mat).toarray()
  z.data=w
  s[sl,:len(sets)]=(z@mat).toarray()
 for prog in markers:
  h=x[:,g.get_indexer(prog.split('/'))].toarray()
  val=np.log1p(1e4*h/umi[:,None])
  pair=val.mean(1)
  for (dep,d),i in m.groupby(['depot','donor_id']).indices.items():
   pos=(pair[i]>0).sum()
   first,second=(h[i]>0).sum(0)
   eligible=len(i)>=50 and pos>=20
   audit.append([c,d,dep,prog,len(i),pos,first,second,(h[i].min(1)>0).sum(),eligible])
   if len(i)<20 or pos<5:continue
   y=rankdata(np.c_[pair[i],val[i],s[i]],axis=0)
   a=np.c_[np.ones(len(i)),rankdata(np.c_[umi[i],nf[i],mt[i]],axis=0)]
   with np.errstate(invalid='ignore'):
    raw=np.corrcoef(y.T)
    r=np.corrcoef((y-a@np.linalg.lstsq(a,y,rcond=None)[0]).T)
   for j,t in enumerate(sets,3):
    if np.ptp(y[:,j])==0:continue
    out.append([c,d,dep,prog,t,len(i),pos,eligible,r[0,j],raw[0,j],r[0,j+len(sets)],r[1,j] if first>=10 else np.nan,r[2,j] if second>=10 else np.nan])
 print(c,markers,len(m),flush=True)
for dep in ['SAT','VAT']:
 tag=c+dep
 m=pd.read_csv(root/(tag+'_adjusted.csv.gz'))
 score(m,load(root/tag,len(m),len(g)),['NRCAM/TBX15','SAA1/SCD'])
m,x=asc()
score(m,x,['NTN1/PIEZO2'])
pd.DataFrame(audit,columns='cohort donor depot program nuclei positive gene1 gene2 both eligible'.split()).to_csv(c+'_audit.csv',index=False)
pd.DataFrame(out,columns='cohort donor depot program term nuclei positive eligible rho raw logmean gene1 gene2'.split()).to_csv(c+'_donors.csv',index=False)
