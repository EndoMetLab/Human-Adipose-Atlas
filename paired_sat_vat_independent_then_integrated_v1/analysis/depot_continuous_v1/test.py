import numpy as np,pandas as pd
from scipy.stats import wilcoxon,false_discovery_control
def read(k):return pd.concat([pd.read_csv(c+'_'+k+'.csv') for c in ['C1','C2']],ignore_index=True)
a=read('audit')
a['rate']=a.positive/a.nuclei
a.to_csv('audit.csv',index=False)
print(a.groupby(['program','cohort','depot']).agg(n=('eligible','sum'),nuclei=('nuclei','sum'),positive=('positive','sum'),min_rate=('rate','min')))
d=read('donors')
d['donor']=d.donor.astype(str)
out=[]
for method,mask in [('rho',d.eligible),('loose',d.positive>=5),('strict',(d.nuclei>=100)&(d.positive>=50)&(d.positive/d.nuclei>=.05)),('raw',d.eligible),('logmean',d.eligible),('gene1',d.eligible),('gene2',d.eligible)]:
 k=method if method in d else 'rho'
 frame=d[mask].dropna(subset=[k])
 for co in ['C1','C2','Joint']:
  f=frame if co=='Joint' else frame[frame.cohort==co]
  for (pr,t),s in f.groupby(['program','term']):
   z=s.pivot(index=['cohort','donor'],columns='depot',values=k).reindex(columns=['SAT','VAT'])
   z['VAT-SAT']=z.VAT-z.SAT
   for dep in z:
    x=z[dep].dropna().to_numpy()
    if not len(x):continue
    pv=wilcoxon(x,method='exact').pvalue if len(x)>=5 else np.nan
    out.append([method,co,pr,t,dep,len(x),sum(x>0),np.median(x),pv])
r=pd.DataFrame(out,columns='method cohort program term depot n up median p'.split())
def bh(x):
 v=x.dropna()
 return pd.Series(false_discovery_control(v) if len(v) else [],index=v.index,dtype=float)
r['family']=np.where(r.depot=='VAT-SAT','difference','association')
r['q']=r.groupby(['method','cohort','program','depot']).p.transform(bh)
r['q_global']=r.groupby(['method','cohort','family']).p.transform(bh)
r.to_csv('tests.csv',index=False)
for typ in ['association','difference']:
 s=r[(r.method=='rho')&(r.family==typ)]
 y=s.pivot(index=['program','depot','term'],columns='cohort',values=['n','up','median','p','q','q_global'])
 y.columns=['_'.join(v) for v in y.columns]
 y['replicated']=(y.q_C1<.05)&(y.q_C2<.05)&(y.median_C1*y.median_C2>0)
 y.to_csv(typ+'.csv')
 y=y.reset_index()
 print(typ,len(y),y.replicated.sum())
 print(y[(y.q_global_Joint<.05)|y.replicated][['program','depot','term','median_C1','median_C2','median_Joint','q_global_Joint','replicated']].round(4).to_string(index=False))
