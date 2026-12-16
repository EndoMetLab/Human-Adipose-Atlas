import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter
from scipy.stats import gaussian_kde
plt.rcParams.update({'font.family':'Arial','font.size':12,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'path','pdf.fonttype':42,'text.color':'#152538','axes.labelcolor':'#152538'})
v=pd.read_csv('paired_values.csv')
t=pd.read_csv('tests.csv')
terms=['REACTOME_LAMININ_INTERACTIONS','REACTOME_INTEGRIN_CELL_SURFACE_INTERACTIONS','REACTOME_NCAM1_INTERACTIONS']
names=['Laminin interactions','Integrin cell surface interactions','NCAM1 interactions']
co=['SCP2849','SCP3116']
colors=['#24578b','#b44f25']
marks=['o','s']
rng=np.random.default_rng(1213)
def sub(df):
 return df[(df.panel=='f')&(df.unit=='Adipocyte')&(df.method=='primary')&df.term.isin(terms)]
v=sub(v)
t=sub(t).set_index(['term','cohort'])
def save(fig,k):
 for ext,dpi in [('preview.png',110),('png',400),('svg',300),('pdf',300)]:
  fig.savefig('Fig7g_'+k+'.'+ext,dpi=dpi,facecolor='white')
def legend(f):
 f.legend(handles=[Line2D([],[],marker=m,color=c,ms=8,ls='none',label=f'{z} (n = {n})') for z,n,c,m in zip(co,[14,25],colors,marks)],ncol=2,loc='upper center',bbox_to_anchor=(.5,1),frameon=False,handletextpad=.15)
 f.text(.017,.938,'g',fontsize=18,weight='bold')
f=plt.figure(figsize=(10.5,4.3))
a=f.add_axes([.284,.18,.555,.642])
legend(f)
a.set(xlim=(-.05,.01),ylim=(-.52,2.52),yticks=[2,1,0],yticklabels=[names[0],'Integrin cell surface\ninteractions',names[2]],xlabel='Mean paired change in adipocyte pathway score (95% CI)')
a.set_xticks(np.arange(-5,2)/100)
a.tick_params(axis='y',length=0,pad=12)
a.spines['left'].set_visible(False)
a.grid(axis='x',color='#e3e9ef',lw=.8)
a.axvline(0,color='#576475',ls='--',lw=1.2)
a.xaxis.labelpad=9
a.text(1.137,1.025,'Donors with\na decrease',transform=a.transAxes,ha='center',weight='bold',fontsize=11)
for y in [.5,1.5]:a.axhline(y,xmin=-.45,xmax=1.25,clip_on=False,color='#d7dfe7',lw=.8)
res=[]
for i,k in enumerate(terms):
 for j,c in enumerate(co):
  d=v[(v.cohort==c)&(v.term==k)].sort_values('donor')
  x=d.delta.to_numpy()
  r=t.loc[k,c]
  assert d.donor.nunique()==len(x)==r.n and np.allclose(x,d.after-d.before) and np.isclose(x.mean(),r.mean_delta) and (x<0).sum()==r.down
  lo,hi=np.quantile(rng.choice(x,(50000,len(x))).mean(1),[.025,.975])
  res.append([k,c,len(x),int(r.down),x.mean(),lo,hi,r.FDR])
  y=2-i+.185*(1-2*j)
  a.errorbar(x.mean(),y,xerr=[[x.mean()-lo],[hi-x.mean()]],fmt=marks[j],color=colors[j],lw=2.2,ms=8,capsize=4,capthick=1.55)
  a.text(1.137,y,f'{int(r.down)}/{len(x)}',transform=a.get_yaxis_transform(),ha='center',va='center',color=colors[j],weight='bold')
pd.DataFrame(res,columns='term cohort n decreased mean_delta lower95 upper95 FDR'.split()).to_csv('Fig7g_options.csv',index=False)
save(f,'forest')
