from pathlib import Path
import numpy as np,pandas as pd,matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch,Circle,Patch
b=Path('.');root=next(b.glob('paired*/analysis'));src=next(root.glob('69_stage91*'));net=next(root.glob('70_stage92*'))
out=b/'figures/Fig4c_broad_LR';out.mkdir(exist_ok=True)
keys=['source','target','interaction_name'];data=None
for cohort in ['CAP','GSE176171']:
 for depot in ['SAT','VAT']:
    z=pd.read_csv(src/f'stage91_{cohort}_{depot}_significant_lr_v1.csv.gz')
    z=z[(z.pval<.05)&(z.prob>0)][keys+['prob','pval','interaction_name_2']]
    z=z.rename(columns={'prob':f'{cohort}_{depot}','pval':f'p_{cohort}_{depot}','interaction_name_2':f'label_{cohort}_{depot}'})
    data=z if data is None else data.merge(z,on=keys,validate='one_to_one')
edges=pd.read_csv(net/'stage92c_consensus_vat_sat_rewiring_plotted_edges_v1.csv')
data=data.merge(edges,left_on=['source','target'],right_on=['sender','receiver'])
data['delta_1']=data.CAP_VAT-data.CAP_SAT;data['delta_2']=data.GSE176171_VAT-data.GSE176171_SAT
data['conservative_delta']=data[['delta_1','delta_2']].abs().min(axis=1)
selected=[]
for direction,sign in [('SAT',-1),('VAT',1)]:
    d=data[(data.consistent_direction==direction+' higher')&(sign*data.delta_1>0)&(sign*data.delta_2>0)].sort_values(['conservative_delta']+keys,ascending=[False,True,True,True]).head(3).copy()
    assert len(d)==3;selected.append(d)
top=pd.concat(selected,ignore_index=True);top.insert(0,'rank',range(1,7));top.to_csv(out/'Figure4c_LR_source_data.csv',index=False)
pos={k:np.array(v) for k,v in {'Myeloid/DC':(-.95,1),'Stromal/ASC':(.95,1),'Adipocyte':(1.58,0),'Mast':(1.18,-1.2),'Lymphoid':(0,-1.7),'Pericyte/SMC':(-1.25,-1.2),'Endothelial':(-1.68,0)}.items()}
colors=dict(zip(pos,['#5286BA','#21A67B','#EDA521','#E38435','#9071A6','#A78944','#66B9DE']))
plt.rcParams.update({'font.family':'Arial','svg.fonttype':'path'})
f,ax=plt.subplots(figsize=(10,11));ax.set(xlim=(-2.65,2.65),ylim=(-4.65,2.47),aspect='equal');ax.axis('off')
ax.text(0,2.32,'Consistent VAT–SAT communication rewiring',weight='bold',size=15,ha='center')
sel={}
for r in top.itertuples():sel.setdefault((r.source,r.target),[]).append(r.rank)
mx=edges.consensus_log2fc.abs().max()
for r in edges.itertuples():
    s,t=r.sender,r.receiver;p,q=pos[s],pos[t];color='#c4473a' if r.consistent_direction=='VAT higher' else '#347bb0';strong=(s,t) in sel
    arrow=FancyArrowPatch(p,q,connectionstyle='arc3,rad=.18',arrowstyle='-|>',mutation_scale=11,shrinkA=20,shrinkB=20,lw=.7+4*abs(r.consensus_log2fc)/mx,color=color,alpha=1 if strong else .72,zorder=2)
    ax.add_patch(arrow)
    if strong:
        delta=q-p;mid=(p+q)/2+np.array([delta[1],-delta[0]])*.099
        ax.text(*mid,','.join(map(str,sel[s,t])),ha='center',va='center',size=9.5,weight='bold',color='white',zorder=7,bbox=dict(boxstyle='round,pad=.22',facecolor=color,edgecolor='white'))
for n,p in pos.items():
    ax.add_patch(Circle(p,.235,color=colors[n],zorder=4));ax.text(*p,n.replace('/','/\n'),ha='center',va='center',size=9,weight='bold',zorder=5)
for i,r in enumerate(top.itertuples()):
    xx=-2.35+2.55*(i//3);yy=-2.75-(i%3)*.48;col='#c4473a' if i>=3 else '#347bb0'
    lab=r.label_CAP_SAT.replace(' - ',' → ').replace('+',' + ')
    ax.text(xx,yy,str(r.rank),ha='center',va='center',size=11,weight='bold',color='white',bbox=dict(boxstyle='circle,pad=.22',facecolor=col,edgecolor='white'))
    ax.text(xx+.16,yy,f'{lab}\n{r.source} → {r.target}',va='center',size=11.5,linespacing=1.2)
for ext in ['png','svg']:f.savefig(out/f'Figure4c_rewiring_top6.{ext}',dpi=250,bbox_inches='tight',facecolor='white')
