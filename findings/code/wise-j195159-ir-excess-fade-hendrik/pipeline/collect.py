import pickle, glob, numpy as np, pandas as pd, sys
rows=[]
for f in sorted(glob.glob('res/*.pkl')):
    n=f.split('/')[-1][:-4]
    if n=='test': continue
    r=pickle.load(open(f,'rb'))
    for _,c in r['sc'].iterrows():
        i=int(c.i); p=r['pos'].iloc[i]
        d=dict(field=n,i=i,ra=p.ra,dec=p.dec,**{k:c[k] for k in ['w1','w2','mode','sign','nF','run1','run2','amp1','amp2','jit1','jit2']})
        rows.append(d)
    for _,c in r['ap'].iterrows():
        i=int(c.i); p=r['pos'].iloc[i]
        rows.append(dict(field=n,i=i,ra=p.ra,dec=p.dec,w1=c.w1,w2=c.w2,mode=c.kind))
c=pd.DataFrame(rows); c.to_csv('cands_raw.csv',index=False)
pd.set_option('display.width',250); print(c.round(3).to_string())
