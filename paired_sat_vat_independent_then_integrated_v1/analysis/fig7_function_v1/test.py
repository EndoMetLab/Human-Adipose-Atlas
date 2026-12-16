import pandas as pd,numpy as np
from scipy.stats import rankdata,false_discovery_control
terms=pd.read_csv('coverage.csv').term.tolist()[:19]
don=[];qc=[]
for co in ['SCP2849','SCP3116']:
 df=pd.read_pickle(co+'.pkl')
 for (lin,d,v),x in df.groupby(['lineage','donor','visit']):
  def store(panel,unit,term,method,value):
   don.append([co,panel,unit,term,method,d,v,value])
  for prefix in ['','depth_']:
   method='primary' if not prefix else '500UMI'
   if len(x)>=20:
    for t in terms:store('f',lin,t,method,x[prefix+t].mean())
def exact(z):
 z=z[z!=0]
 if not len(z):return 1.
 ranks=np.rint(2*rankdata(abs(z))).astype(int)
 dp=np.array([1],dtype=np.int64)
 for r in ranks:dp=np.pad(dp,(r,0))+np.pad(dp,(0,r))
 return min(1.,2*dp[:min(ranks[z>0].sum(),ranks[z<0].sum())+1].sum()/2**len(z))
keys=['cohort','panel','unit','term','method']
df=pd.DataFrame(don,columns=keys+['donor','visit','value'])
z=df.pivot(index=keys+['donor'],columns='visit',values='value').reindex(columns=[1,3]).dropna().reset_index()
z['delta']=z[3]-z[1]
z.rename(columns={1:'before',3:'after'}).to_csv('paired_values.csv',index=False)
rows=[]
for k,y in z.groupby(keys):
 a=y.delta.to_numpy()
 rows.append([*k,len(y),int(sum(a>0)),int(sum(a<0)),y[1].mean(),y[3].mean(),a.mean(),np.median(a),exact(a) if len(a)>=5 else np.nan])
r=pd.DataFrame(rows,columns=keys+'n up down before after mean_delta median_delta p'.split())
def bh(s):
 family=57
 return pd.Series(false_discovery_control(np.r_[s.fillna(1),np.ones(family-len(s))])[:len(s)],index=s.index).where(s.notna())
r['FDR']=r.groupby(['cohort','panel','method']).p.transform(bh)
r.to_csv('tests.csv',index=False)
print(r.groupby(['cohort','panel','unit','method']).n.max().unstack())
m=r.pivot(index=['panel','unit','term'],columns=['cohort','method'],values=['n','median_delta','FDR'])
m.columns=['_'.join(x) for x in m.columns]
m.to_csv('compare.csv')
for method in ['primary','500UMI']:
 s=r[(r.method==method)&(r.FDR<.05)]
 print(method,len(s))
 b=s.merge(s,on=['panel','unit','term'])
 print(b[(b.cohort_x<b.cohort_y)&(b.median_delta_x*b.median_delta_y>0)][['panel','unit','term','median_delta_x','median_delta_y','FDR_x','FDR_y']].to_string(index=False))
