from pathlib import Path
base=Path(__file__).resolve().parents[2]
import os
os.chdir(Path(__file__).resolve().parent)
import pandas as pd,numpy as np
import matplotlib.pyplot as plt
a=base.parent/'paired_sat_vat_independent_then_integrated_v1/analysis'
d=pd.read_csv(next(a.glob('67*/*umap*gz')),usecols=['cell_key','donor_id','depot','dataset','broad_cell_type'],dtype=str)
assert d.cell_key.is_unique and list(d.groupby('dataset').size())==[217328,130511]
cross=pd.read_csv(next(a.glob('19*/source*/*crosswalk*csv')),dtype=str)
ids=dict(zip(cross.original_donor_id,cross.pair_id_display))
t=d.groupby(['dataset','donor_id','depot']).size().unstack().fillna(0).astype(int).reset_index()
t['pair']=t.donor_id.map(ids).fillna('Unpaired')
assert (t.VAT>0).sum()==17 and (t.pair=='Unpaired').sum()==3
t.sort_values(['dataset','pair']).to_csv('donors.csv',index=False)
labs='Adipocyte|Stromal/ASC|Myeloid/DC|Endothelial|Lymphatic endothelial|Mesothelial|Mesothelial/stromal|Pericyte/SMC|Lymphoid|Mast|Neural-like'.split('|')
colors='#E69F45 #31A696 #4C78A8 #76B7D2 #C6A34A #CC6E91 #A96D88 #9C755F #8064A2 #E15759 #7A9E63'.split()
plt.rcParams.update({'font.family':'Arial','font.size':10,'svg.fonttype':'path'})
fig=plt.figure(figsize=(10.5,7))
for i,key in enumerate(['CAP','GSE176171']):
 ax=fig.add_axes([.08,.551-i*.483,.716,.353])
 donors=cross[cross.cohort==key].sort_values('pair_order',key=lambda s:s.astype(int)).original_donor_id
 v=pd.crosstab([d.donor_id,d.depot],d.broad_cell_type).loc[pd.MultiIndex.from_product([donors,['SAT','VAT']]),labs]
 v.to_csv(key+'_counts.csv')
 f=v.div(v.sum(axis=1),axis=0)
 x=np.array([3*j+k for j in range(len(donors))for k in (0,1.2)])
 b=np.zeros(len(x))
 for name,col in zip(labs,colors):
  ax.bar(x,f[name],bottom=b,width=1,color=col,label=name)
  b+=f[name].values
 assert np.allclose(b,1)
 for j,donor in enumerate(donors):ax.text(3*j+.6,1.025,ids[donor],ha='center',weight='bold')
 ax.set_xticks(x,['SAT','VAT']*len(donors),fontsize=8.8,weight='bold')
 ax.set_yticks(np.arange(6)/5,[str(n)+'%' for n in range(0,101,20)])
 ax.set(xlim=(-.72,x[-1]+.72),ylim=(0,1))
 ax.set_ylabel('Fraction of nuclei',weight='bold')
 ax.set_title('Cohort '+str(i+1),loc='left',pad=21,weight='bold')
 ax.tick_params(axis='x',length=0);ax.spines[['right','top']].set_visible(False)
 if not i:ax.legend(bbox_to_anchor=(1.01,-.3),loc='lower left',frameon=False,title='Broad cell type',title_fontproperties={'weight':'bold'},fontsize=9.4,handlelength=1.1,handletextpad=.4,labelspacing=.55)
fig.savefig('composition.svg')
