import pandas as pd
x=pd.read_csv('compare.csv')
for k in ['f']:
 d=x[x.panel==k].dropna(axis=1,how='all').copy()
 for m in (['primary'] if k=='h' else ['primary','500UMI']):
  a,b=['median_delta_'+c+'_'+m for c in ('SCP2849','SCP3116')]
  p,q=[s.replace('median_delta','FDR') for s in (a,b)]
  ok=(d[p]<.05)&(d[q]<.05)
  d[m]='not significant in both'
  d.loc[d[p].isna()|d[q].isna(),m]='insufficient pairs'
  d.loc[ok&(d[a]*d[b]<0),m]='opposite'
  for sign,label in [(1,'both increased'),(-1,'both decreased')]:
   d.loc[ok&(d[a]*sign>0)&(d[b]*sign>0),m]=label
 print(k,d.primary.value_counts())
 if k=='f':print(d[d.primary=='both decreased']['500UMI'].value_counts())
 d.to_csv('Fig7'+k+'.csv',index=False,encoding='utf-8-sig')
