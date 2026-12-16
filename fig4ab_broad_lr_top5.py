from pathlib import Path
import numpy as np,pandas as pd,matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch,Circle

b=Path('.');root=next(b.glob('paired*/analysis'))
src=next(root.glob('69_stage91*'));net=next(root.glob('70_stage92*'))
out=b/'figures/Fig4ab_broad_LR_top5';out.mkdir(exist_ok=True)
pos={k:np.array(v) for k,v in {'Myeloid/DC':(-.95,1),'Stromal/ASC':(.95,1),'Adipocyte':(1.58,0),'Mast':(1.18,-1.2),'Lymphoid':(0,-1.7),'Pericyte/SMC':(-1.25,-1.2),'Endothelial':(-1.68,0)}.items()}
co=dict(zip(pos,['#5286BA','#21A67B','#EDA521','#E38435','#9071A6','#A78944','#66B9DE']))
plt.rcParams.update({'font.family':'Arial','svg.fonttype':'path'})
for panel,t in [('a','SAT'),('b','VAT')]:
    a=pd.read_csv(src/f'stage91_CAP_{t}_significant_lr_v1.csv.gz')
    b2=pd.read_csv(src/f'stage91_GSE176171_{t}_significant_lr_v1.csv.gz')
    x=a.merge(b2,on=['source','target','interaction_name'],suffixes=('_1','_2'))
    x=x[(x.source!=x.target)&(x.pval_1<.05)&(x.pval_2<.05)&(x.prob_1>0)&(x.prob_2>0)].copy()
    e=pd.read_csv(next(net.glob(f'stage92{panel}_*plotted_edges.csv')))
    x=x.merge(e[['sender','receiver']],left_on=['source','target'],right_on=['sender','receiver'])
    x['score']=x[['prob_1','prob_2']].min(axis=1)
    x=x.sort_values(['score','source','target','interaction_name'],ascending=[False,True,True,True]).head(6).reset_index(drop=True)
    x.insert(0,'rank',range(1,7));x.to_csv(out/f'{t}_top6_source_data.csv',index=False)
    f,ax=plt.subplots(figsize=(10,11));ax.set(xlim=(-2.65,2.65),ylim=(-4.65,2.47),aspect='equal');ax.axis('off')
    ax.text(0,2.32,f'{t} | Cross-cohort consensus communication',weight='bold',size=15,ha='center')
    mx=max(e.edge_value); selected={(r.source,r.target):[] for r in x.itertuples()}
    for r in x.itertuples():selected[(r.source,r.target)].append(r.rank)
    for r in e.itertuples():
        s,tg=r.sender,r.receiver;p,q=pos[s],pos[tg];strong=(s,tg) in selected
        if s==tg:
            u=p/np.linalg.norm(p);c=p+u*.30;ax.add_patch(Circle(c,.31,fill=False,lw=.5+3*r.edge_value/mx,edgecolor='#9ca3a7',alpha=.55));continue
        rad=.18
        ar=FancyArrowPatch(p,q,connectionstyle=f'arc3,rad={rad}',arrowstyle='-|>',mutation_scale=11,shrinkA=20,shrinkB=20,lw=(1+4*r.edge_value/mx)*(.8 if strong else .65),color='#226483' if strong else '#8d969a',alpha=1 if strong else .48,zorder=2 if strong else 1)
        ax.add_patch(ar)
        if strong:
            d=q-p;mid=(p+q)/2+np.array([d[1],-d[0]])*rad*.55
            if s=='Lymphoid':mid+=np.array([-.12,-.05])
            ax.text(*mid,','.join(map(str,selected[s,tg])),ha='center',va='center',fontsize=9.5,weight='bold',color='white',zorder=7,bbox=dict(boxstyle='circle,pad=.22',facecolor='#226483',edgecolor='white'))
    for name,p in pos.items():
        ax.add_patch(Circle(p,.235,color=co[name],zorder=4));ax.text(*p,name.replace('/','/\n'),ha='center',va='center',size=9,weight='bold',zorder=5)
    for i,r in enumerate(x.itertuples()):
        lab=r.interaction_name_2_1.replace(' - ',' → ').replace('+',' + ')
        col=i//3;row=i%3
        xx=-2.35+2.55*col;yy=-2.75-row*.48
        ax.text(xx,yy,str(r.rank),ha='center',va='center',fontsize=11,weight='bold',color='white',bbox=dict(boxstyle='circle,pad=.22',facecolor='#226483',edgecolor='white'))
        ax.text(xx+.16,yy,f'{lab}\n{r.source} → {r.target}',va='center',size=11.5,linespacing=1.2)
    for ext in ['png','svg']:f.savefig(out/f'Figure4{panel}_{t}_broad_top6_bottom_legend.{ext}',dpi=250,bbox_inches='tight',facecolor='white')
    plt.close(f)
