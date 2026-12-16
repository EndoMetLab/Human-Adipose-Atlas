import pandas as pd,numpy as np,glob,gzip
from pathlib import Path
stem='../../../GSE176171/GSE176171_Hs10X.counts.'
cells=pd.read_csv(glob.glob('../66*/*Adipocyte*gz')[0]).query('dataset=="GSE176171"')
bc=pd.Index(pd.read_csv(stem+'barcodes.tsv.gz',header=None)[0])
k=bc.get_indexer(cells.cell_id)
assert min(k)>=0 and bc.is_unique
lookup=np.full(len(bc),-1,np.int32)
lookup[k]=np.arange(len(k))
with gzip.open(stem+'mtx.gz') as f,open('c2.bin','wb') as out:
 f.readline();nr,nc,n=map(int,f.readline().split())
 for a in pd.read_csv(f,sep=' ',header=None,dtype=np.int32,chunksize=1000000):
  n-=len(a)
  x=a.to_numpy()
  col=lookup[x[:,1]-1]
  s=col>=0
  np.column_stack([col[s],x[s,0]-1,x[s,2]]).tofile(out)
 assert n==0
print('GSE done')
