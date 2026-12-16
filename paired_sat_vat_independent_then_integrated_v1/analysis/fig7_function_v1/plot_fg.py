import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,Normalize
from matplotlib.ticker import MaxNLocator,FormatStrFormatter
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
plt.rcParams.update({'font.family':'Arial','font.size':12,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'path','pdf.fonttype':42,'text.color':'#101923'})
def data(name):
 d=pd.read_csv(name+'.csv')
 return d[(d.method=='primary')&(d.panel=='f')]
t=data('tests')
v=data('paired_values')
keys=['cohort','unit','term']
for co,g in t.groupby('cohort'):
 assert len(g)==57 and np.allclose(false_discovery_control(g.p),g.FDR)
t=t.set_index(keys)
assert not v.duplicated(keys+['donor']).any()
for k,g in v.groupby(keys):
 r=t.loc[k]
 assert len(g)==r.n and np.isclose((g.after-g.before).median(),r.median_delta)
# Explicit identifiers keep rows stable across file versions.
rows=[
('LAMININ_INTERACTIONS','Laminin interactions'),
('INTEGRIN_CELL_SURFACE_INTERACTIONS','Integrin cell surface interactions'),
('NCAM1_INTERACTIONS','NCAM1 interactions'),
('EXTRACELLULAR_MATRIX_ORGANIZATION','Extracellular matrix organization'),
('CELL_CELL_ADHESION','Cell–cell adhesion'),
('NEURON_CELL_CELL_ADHESION','Neuron cell–cell adhesion'),
('REGULATION_OF_AXON_GUIDANCE','Regulation of axon guidance'),
('INFLAMMATORY_RESPONSE','Inflammatory response'),
('TNFA_SIGNALING_VIA_NFKB','TNFα signalling via NF-κB'),
('HYPOXIA','Hypoxia'),('P53_PATHWAY','p53 pathway'),
('ADAPTIVE_THERMOGENESIS','Adaptive thermogenesis'),
('OXIDATIVE_PHOSPHORYLATION','Oxidative phosphorylation'),
('ADIPOGENESIS','Adipogenesis'),('FAT_CELL_DIFFERENTIATION','Fat cell differentiation'),
('FATTY_ACID_METABOLISM','Fatty acid metabolism'),('FATTY_ACID_BIOSYNTHETIC_PROCESS','Fatty acid biosynthesis'),
('LIPID_CATABOLIC_PROCESS','Lipid catabolism'),('INSULIN_RECEPTOR_SIGNALING_PATHWAY','Insulin receptor signalling')]
terms={s.split('_',1)[1]:s for s in v.term.unique()}
assert set(terms)==set(dict(rows))
cohorts=['SCP2849','SCP3116']
def save(fig,name):
 for ext,dpi in [('preview.png',115),('png',420),('svg',300),('pdf',300)]:
  fig.savefig(name+'.'+ext,dpi=dpi,facecolor='white')
 plt.close(fig)
fig=plt.figure(figsize=(10.1,8.65))
fig.text(.015,.954,'f',weight='bold',size=20)
cmap=LinearSegmentedColormap.from_list('change',['#ad302b','#ec806a','#fbe3dd','#fafafa','#dcecf7','#6cadd9','#1664a1'],N=501)
norm=Normalize(-.015,.015)
for j,(unit,title) in enumerate(zip(['Adipocyte','Stromal_ASC','Myeloid_DC'],['Adipocyte','Stromal/ASC','Myeloid/DC'])):
 ax=fig.add_axes([.372+.207*j,.127,.196,.764])
 ax.set(xlim=(0,2),ylim=(19,0))
 ax.axis('off')
 ax.text(1,-1.72,title,ha='center',va='center',weight='bold',size=14)
 for k,co in enumerate(cohorts):
  ax.text(k+.5,-.56,co,ha='center',va='center',size=11)
  for i,(term,label) in enumerate(rows):
   r=t.loc[co,unit,terms[term]]
   z=r.median_delta
   ax.add_patch(plt.Rectangle((k,i),1,1,fc=cmap(norm(z)),ec='white',lw=1.3))
   if not j and not k:ax.text(-.08,i+.5,label,va='center',ha='right',size=12.5)
   if r.FDR<.05:ax.text(k+.5,i+.64,'*',ha='center',va='center',size=19,weight='bold',color='white' if abs(z)>.009 else '#131c25')
 for y in [7,11]:ax.axhline(y,color='white',lw=3.8)
cb=fig.colorbar(plt.cm.ScalarMappable(norm,cmap),cax=fig.add_axes([.415,.064,.51,.019]),orientation='horizontal',extend='min',ticks=np.arange(-.015,.016,.005))
cb.outline.set_visible(False)
cb.ax.tick_params(labelsize=10,length=3)
fig.text(.67,.025,'Median paired change in pathway score',ha='center',va='center',size=12,weight='bold')
save(fig,'Fig7f_pathways')
