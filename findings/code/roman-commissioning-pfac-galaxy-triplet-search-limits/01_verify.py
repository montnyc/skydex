import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import numpy as np, pandas as pd, json, hashlib
def md5(p):
    h=hashlib.md5()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1<<20),b''): h.update(b)
    return h.hexdigest()
rows=[]
S=pd.read_parquet('work/muse_photoz/sample.parquet')
P=pd.read_parquet('work/muse_photoz/sample_photoz.parquet')
rows.append(dict(check='sample_rows',value=len(S),expected=54088,ok=len(S)==54088))
rows.append(dict(check='photoz_rows',value=len(P),expected=54088,ok=len(P)==54088))
rows.append(dict(check='sid_set_equal',value=int(set(S.sid)==set(P.sid)),expected=1,ok=set(S.sid)==set(P.sid)))
rows.append(dict(check='z_finite',value=int(np.isfinite(P.z_phot).sum()),expected=len(P),ok=bool(np.isfinite(P.z_phot).all())))
rows.append(dict(check='z_min',value=float(P.z_phot.min()),expected='~0.067',ok=0.06<float(P.z_phot.min())<0.07))
rows.append(dict(check='z_max',value=float(P.z_phot.max()),expected='~0.463',ok=0.46<float(P.z_phot.max())<0.47))
met=pd.read_csv('work/muse_photoz/metrics.csv')
t=met[met.label=='test_heldout'].iloc[0]
rows.append(dict(check='test_NMAD',value=float(t.nmad),expected=0.086,ok=abs(float(t.nmad)-0.086)<0.002))
rows.append(dict(check='test_n',value=int(t.n),expected=61,ok=int(t.n)==61))
rows.append(dict(check='test_m21_n',value=int(met[met.label=='test_m_le21'].iloc[0].n),expected=49,ok=int(met[met.label=='test_m_le21'].iloc[0].n)==49))
fs=json.load(open('work/muse_photoz/fit_summary.json'))
rows.append(dict(check='D_out',value=float(fs['D_out']),expected=0.923,ok=abs(float(fs['D_out'])-0.923)<0.002))
def sep_as(ra1,dec1,ra2,dec2): return 3600*np.hypot((ra1-ra2)*np.cos(np.radians(dec2)),dec1-dec2)
rows.append(dict(check='sep_unit_ra',value=float(sep_as(0,73,0.01,73)),expected=10.525,ok=abs(float(sep_as(0,73,0.01,73))-10.525)<0.01))
rows.append(dict(check='sep_unit_dec',value=float(sep_as(0,73,0,73.01)),expected=36.0,ok=abs(float(sep_as(0,73,0,73.01))-36.0)<1e-6))
for name,m in [('P21',(P.z_phot>=0.06)&(P.z_phot<=0.49)&(P.m_f158<=21)&(P.ncol>=3)&(~P.is_outlier.fillna(True))),
               ('P22',(P.z_phot>=0.06)&(P.z_phot<=0.49)&(P.m_f158<=22)&(P.ncol>=3)&(~P.is_outlier.fillna(True))),
               ('m21_all',(P.m_f158<=21)),('S_validz',(P.z_phot>=0.06)&(P.z_phot<=0.49))]:
    rows.append(dict(check='tier_'+name,value=int(m.sum()),expected='',ok=True))
out=pd.DataFrame(rows); out.to_csv('work/muse_triplets/verify.csv',index=False)
print(out.to_string(index=False))
print('files md5 sample_photoz',md5('work/muse_photoz/sample_photoz.parquet'),'sample',md5('work/muse_photoz/sample.parquet'))
assert out.ok.all(), 'VERIFICATION FAILED'
print('VERIFY OK')
