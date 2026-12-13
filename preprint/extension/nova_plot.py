from style_shared import *
g=read('contrasts.tsv');x=read('libraries.tsv');s=read('offsets.tsv')
z=make(5.15)
title(.012,.947,'a','Donor-specific change in Y inclusion','Knockout minus control, percentage points')
title(.52,.947,'b','Sensitivity of pairing to zero counts','Change in the log odds ratio for X and Y')
a=axis([.115,.58,.35,.29]);b=axis([.607,.58,.355,.29],'y')
labels=['Emx1','Gad2','Nova2','Nova1']
for i,(k,c,sym) in enumerate(zip(labels,[teal,rust,plum,muted],['o','s','^','D'])):
 for j,(end,color) in enumerate([('X',teal),('common',plum)]):
    q=g[(g.group==k)&(g.end==end)].iloc[0];y=3-i+.135-j*.27
    a.plot([q.min_omit,q.max_omit],[y,y],color=color,lw=1.5)
    dot(a,q.delta,y,color,['o','s'][j],5.5)
 f=s[s.group==k]
 b.plot(f.offset,f.interaction,color=c,marker=sym,mec='white',mew=.45,ms=5,label=k)
a.axvline(0,color=muted,ls='--',lw=.8)
a.set(xlim=(-98,13),xticks=[-90,-60,-30,0],ylim=(-.52,3.98),yticks=range(4),yticklabels=labels[::-1])
a.legend(handles=[Line2D([],[],marker=k,color=c,label=l,ms=4.5) for k,c,l in [('o',teal,'X donor'),('s',plum,'Common donor')]],ncol=2,loc='upper left',borderaxespad=.03)
b.set(xticks=[.25,.5,1],xlabel='Pseudocount per edge',ylim=(-1.45,2),yticks=[-1,-.5,0,.5,1,1.5])
b.axhline(0,color=muted,lw=.75,ls='--')
for k,c,level in zip(labels,[teal,rust,plum,muted],[.13,1.32,.68,-.46]):
 b.text(1.05,level,k,va='center',color=c,weight='bold',size=8)
b.set_xlim(.2,1.28)
title(.012,.421,'c','Cortical knockout comparisons with separate wild types','Each point is one library. Short bars mark means. Numbers below each pair give changes in percentage points.')
for j,(end,lab) in enumerate([('X','From X'),('common','From the common donor'),('terminal','From Y to the final exon')]):
 ax=axis([.083+j*.32,.123,.255,.19],'y')
 ax.set_title(lab,fontsize=8.8,fontweight='bold',pad=5)
 ax.axvspan(2,5,color='#F0F5F7',zorder=-5)
 for i,k in enumerate(['Nova2','Nova1']):
    for t,col in enumerate([muted,rust if not i else teal]):
        v=100*x[(x.group==k)&(x.ko==bool(t))][end].values
        mid=i*3+t
        ax.hlines(v.mean(),mid-.4,mid+.4,color=ink,lw=1.3,zorder=3)
        dot(ax,mid+np.array([-.235,0,.235]),np.sort(v),col,ms=5.1)
    y=g[(g.group==k)&(g.end==end)].delta.iloc[0]
    ax.text(i*3+.5,-32,f'{y:+.1f}',color=rust if not i else teal,ha='center',va='center',weight='bold',clip_on=False)
 ax.set(ylim=(-5,106),xlim=(-.64,4.64),xticks=[0,1,3,4],xticklabels=['WT','N2 loss','WT','N1 loss'],yticks=[0,50,100])
 ax.tick_params(axis='x',labelsize=7.65)
 if j==0:ax.set_ylabel('Junction share (%)')
save('nova')

