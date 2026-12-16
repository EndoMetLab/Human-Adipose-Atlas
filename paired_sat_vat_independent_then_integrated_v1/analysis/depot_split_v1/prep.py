import pandas as pd,numpy as np,glob,sys,scipy.sparse as sp,scipy.io as io
c=sys.argv[1]
co={'C1':'CAP','C2':'GSE176171'}[c]
m=pd.read_csv(glob.glob('../66*/*Adipocyte*gz')[0]).query('dataset==@co').reset_index(drop=True)
g=pd.read_csv('../../../GSE176171/GSE176171_Hs10X.counts.features.tsv.gz',sep='\t',header=None)
g[0]=g[0].str.split('.').str[0]
if c=='C1':
 a=pd.read_csv('cap.genes',header=None)[0].str.split('.').str[0]
 genes=a.map(g.drop_duplicates(0).set_index(0)[1]).fillna(a)
 x=io.mmread('cap.mtx').T.tocsr().astype('int32')
else:
 i,j,v=np.memmap('c2.bin',dtype='int32',mode='r').reshape(-1,3).T
 x=sp.csr_matrix((v,(i,j)),shape=(len(m),len(g)))
 genes=g[1]
assert len(m)==x.shape[0] and x.shape[1]==len(genes)
idx,names=pd.factorize(genes)
x=x@sp.csr_matrix((np.ones(len(idx),np.int32),(np.arange(len(idx)),idx)))
paired=m.groupby('donor_id').depot.transform('nunique')==2
md=pd.read_csv(glob.glob('../68*/stage90*csv')[0])
m=m.merge(md[['dataset','lineage','independent_state','unified_state']],how='left',validate='many_to_one')
assert m.unified_state.notna().all()
pd.Series(names).to_csv(c+'.genes',index=False,header=False)
for dep in ['SAT','VAT']:
 tag=c+dep
 sel=(paired & (m.depot==dep)).to_numpy()
 y=x[sel].tocsr()
 assert y.shape[0]=={'C1SAT':8905,'C1VAT':36298,'C2SAT':11417,'C2VAT':11001}[tag]
 y.sort_indices()
 for k,v in [('i',y.indices),('p',y.indptr),('x',y.data)]:v.astype('int32').tofile(tag+'.'+k)
 m.loc[sel].to_csv(tag+'.csv',index=False)
 print(tag,y.shape,y.nnz,flush=True)
