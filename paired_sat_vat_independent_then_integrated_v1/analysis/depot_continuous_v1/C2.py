import pandas as pd,numpy as np,gzip,glob
m=pd.read_csv(glob.glob('../66*/*Stromal*gz')[0]).query('dataset=="GSE176171"')
prefix='../../../GSE176171/GSE176171_Hs10X.counts.'
idx=pd.Index(pd.read_csv(prefix+'barcodes.tsv.gz',header=None)[0])
k=idx.get_indexer(m.cell_id)
assert min(k)>=0 and m.cell_id.is_unique
lookup=np.full(len(idx),-1,np.int32)
lookup[k]=np.arange(len(k))
with gzip.open(prefix+'mtx.gz') as f,open('asc2.bin','wb') as b:
 f.readline()
 r,c,n=map(int,f.readline().split())
 assert r==29093 and c==len(idx)
 for a in pd.read_csv(f,sep=' ',header=None,dtype=np.int32,chunksize=900000):
  n-=len(a)
  x=a.to_numpy()
  col=lookup[x[:,1]-1]
  sel=col>=0
  np.column_stack((col[sel],x[sel,0]-1,x[sel,2])).tofile(b)
 assert n==0
print(len(k))
