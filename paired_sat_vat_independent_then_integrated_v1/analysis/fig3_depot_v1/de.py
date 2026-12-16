from pathlib import Path
import numpy as np, pandas as pd, gseapy as gp
from scipy.stats import spearmanr
out=Path('summary')
rows=[]
for lineage in ['Adipocyte','Stromal_ASC','Myeloid_DC']:
    de=[];gs=[]
    for cohort,ds in enumerate(['CAP','GSE176171'],1):
        tag=ds+'_'+lineage
        t=pd.read_csv(out/(tag+'_de.csv.gz')).set_index('gene')
        assert t.index.is_unique
        de.append(t)
        assert t.F.min()>-1e-5
        dest=out/(tag+'_prerank.csv')
        if not dest.exists():
            ranks=(np.sign(t.logFC)*np.sqrt(t.F.clip(lower=0))).sort_values(ascending=False)
            g=gp.prerank(rnk=ranks.rename('rank').reset_index(),gene_sets='enrichment.gmt',outdir=None,
                         min_size=15,max_size=500,permutation_num=2000,seed=20261212,threads=4, no_plot=True)
            g.res2d.to_csv(dest,index=False)
        gs.append(pd.read_csv(dest).set_index('Term'))
    if len(de)!=2: continue
    def compare(frames,effect,fdr):
        a=frames[0].add_suffix('_1').join(frames[1].add_suffix('_2'),how='inner')
        a['replicated']=(a[effect+'_1']*a[effect+'_2']>0)&(a[fdr+'_1']<.05)&(a[fdr+'_2']<.05)
        return a
    a=compare(de,'logFC','FDR')
    b=compare(gs,'NES','FDR q-val')
    a.to_csv(out/(lineage+'_genes.csv.gz'))
    b.to_csv(out/(lineage+'_pathways.csv'))
    rows.append(dict(lineage=lineage,tested=len(a),rho=spearmanr(a.logFC_1,a.logFC_2).statistic,
        VAT=sum(a.replicated & (a.logFC_1>0)),SAT=sum(a.replicated & (a.logFC_1<0)),pathways=sum(b.replicated)))
    print(rows[-1],flush=True)
    print(b.loc[b.replicated,['NES_1','NES_2']].round(2),flush=True)
pd.DataFrame(rows).to_csv(out/'replication.csv',index=False)
