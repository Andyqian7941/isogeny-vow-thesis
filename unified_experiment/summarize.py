"""Aggregate ratios and stratified version-level normal intervals.
Intervals condition on the sampled maps; curve ranges are descriptive, not population CIs.
"""
import sys,math
from pathlib import Path
import numpy as np
import pandas as pd
files=sys.argv[1:] or ['observations.csv']
x=pd.concat([pd.read_csv(f).assign(sweep=Path(f).stem) for f in files],ignore_index=True)
keys=['sweep','p','X','b','memory_den','map','dp']
def summarize(g):
 out={k:g[k].iloc[0] for k in ['N','w']};out.update(versions=len(g),curves=g.curve.nunique(),golden_min=g.golden_pairs.min(),golden_max=g.golden_pairs.max(),success=g.usable.mean(),fibre_second_min=g.fibre_second_moment.min(),fibre_second_max=g.fibre_second_moment.max())
 for ph in ['', '_gen','_replay','_verify']:
  q=g['Q'+ph];z=g['Z'+ph]/g.mean_C;den=q.sum();r=z.sum()/den if den else float('nan');resid=z-r*q;v=0;cr=[]
  for _,h in g.assign(q=q,z=z,resid=resid).groupby('curve'):
   if len(h)>1:v+=len(h)*h.resid.var(ddof=1)
   if h.q.sum():cr.append(h.z.sum()/h.q.sum())
  se=math.sqrt(v)/den if den else float('nan')
  out.update({('R'+ph):r,('lo'+ph):r-1.96*se,('hi'+ph):r+1.96*se,('curve_min'+ph):min(cr,default=float('nan')),('curve_max'+ph):max(cr,default=float('nan'))})
 return out
rows=[];curve_rows=[]
for k,g in x.groupby(keys):
 rows.append(dict(zip(keys,k),**summarize(g)))
 for c,h in g.groupby('curve'):
  curve_rows.append(dict(zip(keys,k),curve=c,start_j=h.start_j.iloc[0],**summarize(h)))
pd.DataFrame(rows).to_csv('summary.csv',index=False);pd.DataFrame(curve_rows).to_csv('by_curve.csv',index=False)
