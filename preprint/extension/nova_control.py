"""Recompute donor and terminal junction contrasts by library."""
from pathlib import Path
from itertools import combinations, product
import numpy as np
import pandas as pd
p=Path(__file__).resolve().parent
def read(n):return pd.read_table(p/n)
v=read('SRP059295_ints10_two_cassette_counts.tsv').query('tissue=="cortex"').rename(columns={'factor':'group'})
w=read('SRP124501_ints10_two_cassette_counts.tsv').rename(columns={'cell':'group'})
z=pd.concat([v,w],ignore_index=True)
assert len(z)==z.gsm.nunique()==24
z['ko']=~z.genotype.isin(['WT','Control'])
z['X']=z.XY/(z.XY+z.XC)
z['common']=z.DY/(z.DY+z.DC)
z['terminal']=z.YC/(z.YC+z.DC+z.XC)
z['incoming']=(z.DY+z.XY)/(z.DY+z.XY+z.DC+z.XC)
assert z[['X','common','terminal','incoming']].notna().all().all()
comparisons=[];sensitivity=[];omissions={}
for k,t in z.groupby('group'):
 ko=t.ko.to_numpy()
 assert len(t)==6 and ko.sum()==3
 for label in ('X','common','terminal','incoming'):
    y=t[label].values*100
    a,b=y[ko],y[~ko];diff=a.mean()-b.mean()
    null=[]
    for perm in combinations(range(6),3):
        m=np.isin(np.arange(6),perm)
        null.append(y[m].mean()-y[~m].mean())
    loo=[np.delete(a,i).mean()-np.delete(b,j).mean() for i,j in product(range(3),repeat=2)]
    omissions[k,label]=loo
    comparisons.append([k,label,b.mean(),a.mean(),diff,min(loo),max(loo),sum(abs(n)>=abs(diff)-1e-8 for n in null),len(null)])
 for h in [.25,.5,1.]:
    q=np.log((t.XY+h)*(t.DC+h)/((t.XC+h)*(t.DY+h)))
    sensitivity.append([k,h,q[ko].mean()-q[~ko].mean()])
summary=pd.DataFrame(comparisons,columns='group end control loss delta min_omit max_omit extreme assignments'.split())
summary.to_csv(p/'contrasts.tsv',sep='\t',index=False)
print(summary.round(2).to_string(index=False))
z[['group','gsm','genotype','ko','X','common','terminal','incoming','DC','DY','XY','XC','YC']].to_csv(p/'libraries.tsv',sep='\t',index=False)
s=pd.DataFrame(sensitivity,columns=['group','offset','interaction'])
s.to_csv(p/'offsets.tsv',sep='\t',index=False)
rows=[]
for label in ['X','common','terminal','incoming']:
 d=summary[summary.end.eq(label)].set_index('group').delta
 vals=[a-b for a,b in product(omissions['Nova2',label],omissions['Nova1',label])]
 rows.append([label,d.Nova2-d.Nova1,min(vals),max(vals),sum(v<0 for v in vals),len(vals)])
q=pd.DataFrame(rows,columns='end Nova2_minus_Nova1 min_omit max_omit below_zero n'.split())
print(q.round(2))
q.to_csv(p/'paralogue_sensitivity.tsv',sep='\t',index=False)

