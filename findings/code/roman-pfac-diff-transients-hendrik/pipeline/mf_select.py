"""Candidate selection after mf_group: n_missing==0, >=2 pixel positions, rmax<200, |S/N|>=8, Gaia bright-star cut (starcut.py),
then 'new/vanished' = the other state (reference for new, target for vanished) < 0.3 x amplitude.
usage: mf_select.py grpdir gaia.csv prefix out.json [nmax] [B]   (B: tier B = one pixel position but >=2 filters; sample = top nmax/2*... see below)  -> mf_lc input list (name, ra, dec, day, filts, sn, sign)"""
import sys, json, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__)); from starcut import flag
G, GA, PF, OUT = sys.argv[1:5]; NMAX = int(sys.argv[5]) if len(sys.argv) > 5 else 10**9; TB = len(sys.argv) > 6 and sys.argv[6] == 'B'
res = {}
for kind, fn in (('sci', 'clusters'), ('ctl', 'control_clusters')):
    C = pd.read_parquet(f'{G}/{fn}.parquet'); n0 = len(C)
    C = C[(C.n_missing == 0) & ((C.npix == 1) & (C.nfilt >= 2) if TB else (C.npix >= 2)) & (C.rmax < 200) & (C.snmax >= 8)].reset_index(drop=True); n1 = len(C)
    C = C[flag(C, GA)].reset_index(drop=True); n2 = len(C)
    amp = (C.fI - C.fR).abs(); other = np.where(C.sign > 0, C.fR, C.fI)
    C = C[np.abs(other) < 0.3 * amp].reset_index(drop=True)
    res[kind] = dict(n_all=n0, n_basic=n1, n_starcut=n2, n_newvan=len(C)); res[kind + '_df'] = C
print(json.dumps({k: v for k, v in res.items() if not k.endswith('_df')}))
C = res['sci_df'].sort_values('snmax', ascending=False)
if TB and len(C) > NMAX:   # tier B sample: top 2/3 by S/N + random 1/3 of the rest (seed 1)
    nt = 2 * NMAX // 3; C = pd.concat([C.head(nt), C.iloc[nt:].sample(NMAX - nt, random_state=1)])
else: C = C.head(NMAX)
L = [dict(name=f'{PF}{i:05d}', ra=float(r.ra), dec=float(r.dec), day=str(r.day)[5:10] if len(str(r.day)) > 5 else str(r.day),
          filts=r.filts, sn=float(r.snmax), sign=int(r.sign)) for i, r in C.iterrows()]
json.dump(L, open(OUT, 'w'))
json.dump({k: v for k, v in res.items() if not k.endswith('_df')}, open(OUT.replace('.json', '_counts.json'), 'w'))
