from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from itertools import combinations,product
a=Path(__file__).resolve().parent/'inputs'
out=a.parent/'results'
out.mkdir(exist_ok=True)
def read(p):return pd.read_table(a/p)
def save(x,f):x.to_csv(out/(f+'.tsv'),sep='\t',index=False)
g=read('ints10_genotype_conditional_libraries.tsv').query('pseudo==0.5 and group!="Nova1"').copy()
r=[]
for grp,x in g.groupby('group'):
 k=x.genotype.str.contains('KO')
 for h in [0,.25,.5,1]:
    A=(x.XY+h)/(x.XY+x.XC+2*h);B=(x.DY+h)/(x.DY+x.DC+2*h)
    diff=lambda v:v[k].mean()-v[~k].mean()
    logodds=np.log((x.XY+h)*(x.DC+h)/((x.XC+h)*(x.DY+h))) if h else None
    get=lambda v: [100*(v[k].drop(i).mean()-v[~k].drop(j).mean()) for i,j in product(x[k].index,x[~k].index)]
    if h:assert np.isclose(diff(logodds),read('ints10_genotype_conditional_interactions.tsv').query('group==@grp and pseudo==@h and measurement=="log_interaction"').difference.iloc[0])
    r.append([grp,h,100*diff(A),100*diff(B),diff(logodds) if h else np.nan,min(get(A)),max(get(A)),min(get(B)),max(get(B))])
z=pd.DataFrame(r,columns='group pseudo withX withoutX interaction minX maxX minOther maxOther'.split())
save(z,'03_nova');print(z[z.pseudo.isin([0,.5])].round(2).to_string(index=False))

from itertools import product
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
teal='#00756F';coral='#B34B21';navy='#16324A';gray='#627484';light='#DDE6EB';plum='#75478A'
mpl.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'none','font.family':'Arial','font.size':8.6,'text.color':navy,'xtick.color':navy,'ytick.color':navy,'axes.labelcolor':navy,'axes.edgecolor':gray,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'xtick.major.size':2,'ytick.major.size':2,'lines.linewidth':1.45,'legend.frameon':False,'legend.fontsize':8,'legend.handlelength':1.35,'legend.handletextpad':.45,'legend.columnspacing':1.2})
figs=out
def file(s):return read(out/(s+'.tsv'))
def start(titles,rects=None):
 global fig,axes
 fig=plt.figure(figsize=(7.1,3.16))
 rects=rects or [[.085,.2,.37,.57],[.59,.2,.37,.57]]
 axes=[fig.add_axes(r) for r in rects]
 for j,(ax,t) in enumerate(zip(axes,titles)):
    x=.012 if not j else rects[j-1][0]+rects[j-1][2]+.042
    fig.text(x,.923,chr(j+97),weight='bold',size=12,color=teal)
    fig.text(x+.031,.923,t,weight='bold',size=9.6)
    ax.set_axisbelow(True);ax.grid(axis='y',color=light,lw=.5)
 return axes
def sub(ax,label,**kw):
 ax.text(0,1.103,label,size=8.1,transform=ax.transAxes,color=gray,**kw)
def end(i):
 for ext in ['pdf','svg']:fig.savefig(figs/(str(i).zfill(2)+'.'+ext))
 fig.savefig(out/(str(i)+'.png'),dpi=122);plt.close(fig)
def horiz(ax):
 ax.grid(False);ax.grid(axis='x',color=light,lw=.5);ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
def dots(ax,x,y,c=teal,**kw):ax.scatter(x,y,c=c,edgecolors='white',linewidths=.55,zorder=4,**kw)
def band(ax,vals,y,col):
 ax.plot([min(vals),max(vals)],[y,y],color=col,lw=1)
 dots(ax,vals,np.repeat(y,len(vals)),col,s=15)
a1,a2=start(['Downstream inclusion after NOVA2 loss','Sensitivity of the pairing estimate'],[[.115,.2,.34,.57],[.59,.2,.375,.57]])
v=file('03_nova');horiz(a1)
sub(a1,'No pseudocount  •  3 vs 3 libraries per group')
sub(a2,'Change in log odds ratio for X and Y')
for i,(k,l,c,sym) in enumerate(zip(['Emx1','Gad2','Nova2'],['Emx1','Gad2','Cortex'],[teal,coral,plum],['o','s','^'])):
 g=v[v.group==k];q=g.iloc[0]
 for j,(val,lo,hi,col) in enumerate([(q.withX,q.minX,q.maxX,teal),(q.withoutX,q.minOther,q.maxOther,plum)]):
    y=2-i+.12-.24*j
    a1.plot([lo,hi],[y,y],lw=1.5,color=col)
    dots(a1,val,y,col,marker=['o','s'][j],s=28,label=['With X','Without X'][j] if i==0 else None)
 a2.plot(g.pseudo[1:],g.interaction[1:],color=c,marker=sym,ms=5,label=l)
a1.set(xlim=(-96,3),xticks=[-90,-60,-30,0],ylim=(-.47,2.77),yticks=[0,1,2],yticklabels=['Cortex','Gad2','Emx1'],xlabel='Change in Y use (percentage points)')
a1.legend(ncol=2,loc='upper left',borderaxespad=.1);a1.axvline(0,c=gray,lw=.7)
a2.axhline(0,c=gray,lw=.8,ls='--');a2.set(xticks=[.25,.5,1],xlabel='Pseudocount per junction',ylim=(-1.32,2.03),yticks=[-1,-.5,0,.5,1,1.5]);a2.legend(loc='upper left',ncol=3,borderaxespad=.15)
end(3)
