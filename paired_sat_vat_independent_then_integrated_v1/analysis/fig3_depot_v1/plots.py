import numpy as np,pandas as pd,matplotlib.pyplot as plt
from pathlib import Path
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
plt.rcParams.update({'font.family':'Arial','font.size':10,'svg.fonttype':'path','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
base=Path('summary')
dest=Path('figures')
dest.mkdir(exist_ok=True)
def save(fig,k):
    for ext in ['png','svg','pdf']:
        fig.savefig(dest/(k+'.'+ext),dpi=400,bbox_inches='tight',pad_inches=.07,facecolor='white')
    fig.savefig(dest/(k+'_preview.png'),dpi=95,bbox_inches='tight')
    plt.close(fig)
names=['Adipocyte','Stromal_ASC','Myeloid_DC']
titles=['Adipocyte','Stromal/ASC','Myeloid/DC']
blue='#2268a0'
red='#c43831'
fig,axes=plt.subplots(1,3,figsize=(10.4,3.55),layout='constrained')
for i,(l,ax) in enumerate(zip(names,axes)):
    a,b=[pd.read_csv(base/(d+'_'+l+'_de.csv.gz')).set_index('gene') for d in ['CAP','GSE176171']]
    x=a.join(b,rsuffix='2',how='inner')
    idx=(x.FDR<.05)&(x.FDR2<.05)&(x.logFC*x.logFC2>0)
    lim=np.ceil(x[['logFC','logFC2']].abs().max().max()*1.08)
    for j,(sel,col) in enumerate([(~idx,'#ced5db'),(idx&(x.logFC<0),blue),(idx&(x.logFC>0),red)]):
        a=x[sel]
        ax.scatter(a.logFC,a.logFC2,s=5 if j else 2,alpha=.82 if j else .55,c=col,lw=0)
    ax.axline((0,0),slope=1,lw=.7,color='#90979d',ls=':',zorder=0)
    ax.axhline(0,c='#82909a',lw=.6,zorder=0)
    ax.axvline(0,c='#82909a',lw=.6,zorder=0)
    ax.set(xlim=(-lim,lim),ylim=(-lim,lim),aspect='equal')
    ax.set_title(titles[i],weight='bold')
    ax.text(.035,.95,'Spearman ρ = %.2f'%x.logFC.corr(x.logFC2,method='spearman'),transform=ax.transAxes,va='top')
    ax.text(.97,.15,'SAT higher: %d'%sum(idx&(x.logFC<0)),color=blue,ha='right',transform=ax.transAxes,weight='bold')
    ax.text(.97,.06,'VAT higher: %d'%sum(idx&(x.logFC>0)),color=red,ha='right',transform=ax.transAxes,weight='bold')
    if not i:ax.set_ylabel('Cohort 2 log$_2$FC (VAT vs SAT)')
fig.supxlabel('Cohort 1 log$_2$FC (VAT vs SAT)',fontsize=11)
save(fig,'Fig3f_paired_DE')
sets=[r.split('\t')[0] for r in Path('programs.gmt').read_text().splitlines()]
labels=['Adaptive thermogenesis','Oxidative phosphorylation','Adipogenesis','Fatty acid metabolism','Insulin receptor signalling','ECM organisation','Integrin surface interactions','Inflammatory response']
def heat(v,stars,rows,heads,sub,bar,file):
    fig,ax=plt.subplots(figsize=(5.2,max(3.6,.32*len(rows)+1.35)))
    vmax=max(.001,np.nanmax(abs(v)))
    cmap=plt.get_cmap('RdBu_r').copy()
    cmap.set_bad('#e5e8ed')
    im=ax.imshow(v,aspect='auto',vmin=-vmax,vmax=vmax,cmap=cmap)
    ax.set_xticks(np.arange(6),sub)
    ax.set_yticks(np.arange(len(rows)),rows)
    ax.tick_params(length=0,pad=5)
    ax.xaxis.tick_top()
    for k,t in enumerate(heads):
        ax.text((k+.5)/3,1+.38/(.32*len(rows)+.7),t,ha='center',va='bottom',transform=ax.transAxes,weight='bold')
    for s in ax.spines.values(): s.set_visible(False)
    for k in range(1,6):ax.axvline(k-.5,c='white',lw=3 if k%2==0 else .8)
    for k in range(1,len(rows)):ax.axhline(k-.5,c='white',lw=.8)
    for i,j in np.ndindex(v.shape):
        if np.isnan(v[i,j]):ax.text(j,i,'NA',color='#565e68',ha='center',va='center',fontsize=9)
        elif stars[i,j]:ax.text(j,i+.08,'*',color='white' if abs(v[i,j])>.55*vmax else 'black',ha='center',va='center',fontsize=16)
    cb=fig.colorbar(im,ax=ax,orientation='horizontal',fraction=.06,pad=.07,aspect=28)
    cb.set_label(bar)
    cb.outline.set_visible(False)
    save(fig,file)
if all((base/(l+'_pathways.csv')).exists() for l in names):
    tabs=[pd.read_csv(base/(l+'_pathways.csv'),index_col=0) for l in names]
    keys=sets+sorted(set.union(*[set(a.index[a.replicated]) for a in tabs])-set(sets))
    rows=labels+[k.replace('HALLMARK_','').replace('_',' ').capitalize() for k in keys[8:]]
    def vals(col):return np.column_stack([a.reindex(keys)[col+'_'+str(i)] for a in tabs for i in (1,2)])
    heat(vals('NES'),vals('FDR q-val')<.05,rows,titles,['Cohort 1','Cohort 2']*3,'NES (VAT vs SAT)     * FDR < 0.05','Fig3g_GSEA')
if (base/'score_tests.csv').exists():
    a=pd.read_csv(base/'score_tests.csv')
    a=a[a.primary & (a.minimum==10)].set_index(['state','cohort']).sort_index()
    targets=['NRCAM/TBX15','SAA1/SCD','NTN1/PIEZO2']
    cols=[a.loc[(s,c)].set_index('program').reindex(sets) for s in targets for c in (1,2)]
    v=np.column_stack([x['median'].where(x.n>=5) for x in cols])
    stars=np.column_stack([x.fdr<.05 for x in cols])
    heat(v,stars,labels,[s+'\n'+d for s,d in zip(targets,['SAT','VAT','SAT'])],['C%d (n=%d)'%(j%2+1,x.n.iloc[0]) for j,x in enumerate(cols)],'Median paired UCell difference     * FDR < 0.05','Fig3h_state_programs')
