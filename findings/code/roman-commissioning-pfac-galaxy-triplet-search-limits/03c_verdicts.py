import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import numpy as np, pandas as pd
Q=pd.read_csv('work/muse_triplets/pixel_quant.csv')
P=pd.read_parquet('work/muse_photoz/sample_photoz.parquet').set_index('sid')
SEL=pd.read_csv('work/muse_triplets/pixel_ranked_subset.csv')
# Visual verdicts recorded AFTER viewing stamps/tripNN.png + montage (2026-12-12, wave-7 triplets).
# Default quant pass = all 3 members offset<=3px and SNR>=5 and finite>=0.5, then visual distinctness.
# Entries below override the quant default where the stamps show artefact/split/ambiguity. Filled in after viewing.
visual={
3:("AMBIGUOUS","F158 panel shows 3 distinct galaxies but member 1405608 peak offset 3.6px exceeds frozen 3px criterion; F106 panel blank for this cell"),
18:("AMBIGUOUS","cross-cell triple (third member 3130560 in another cell, shown in zoom_edge.png) but its peak offset 3.6px exceeds frozen 3px criterion"),
19:("AMBIGUOUS","cross-cell triple; member 699645 peak offset 4.2px exceeds frozen 3px criterion (zoom shows galaxy offset from cross)"),
20:("AMBIGUOUS","member 1405608 peak offset 3.6px exceeds frozen 3px criterion; F106 panel blank for this cell; third member at panel edge confirmed in zoom"),
31:("AMBIGUOUS","member 3148622 peak offset 3.6px exceeds frozen 3px criterion and falls in panel no-data margin (zoom shows centred-ish galaxy offset from cross)"),
}
try:
    _zoom=set(pd.read_csv('work/muse_triplets/zoom_edge_members.csv').sysidx.unique().tolist())
except Exception:
    _zoom=set()
def quant_pass(si):
    q=Q[Q.sysidx==si]
    if len(q)<3: return False
    return bool(((q.peak_offset_px<=3)&(q.aperture_snr_r5>=5)&(q.stamp_finite_frac>=0.5)).all())
rows=[]; sysrows=[]
for si in range(len(SEL)):
    r=SEL.iloc[si]; mem=[int(r.sid_a),int(r.sid_b),int(r.sid_c)]
    if si in visual:
        verdict,note=visual[si]
    elif quant_pass(si):
        _extra="; panel-truncated/outside-panel member(s) confirmed as centred galaxies in own-cell zoom stamps (zoom_edge.png)" if si in _zoom else ""
        verdict,note=("PASS-TRIPLE","quant pass (all 3 offset<=3px, SNR>=5) and stamps show 3 distinct extended galaxies at crosses"+_extra)
    else:
        verdict,note=("AMBIGUOUS","quant fail (offset>3px or SNR<5 or fetch/finite issue for >=1 member); stamps inspected, not claimed")
    # colour dissimilarity over all member pairs
    cols=[]
    prows=[P.loc[s] for s in mem]
    dc1=[]; dc2=[]
    for i in range(3):
        for j in range(i+1,3):
            a,b=prows[i],prows[j]
            if np.isfinite(a.c129_158) and np.isfinite(b.c129_158): dc1.append(abs(float(a.c129_158)-float(b.c129_158)))
            if np.isfinite(a.c106_129) and np.isfinite(b.c106_129): dc2.append(abs(float(a.c106_129)-float(b.c106_129)))
    maxdc1=max(dc1) if dc1 else np.nan; maxdc2=max(dc2) if dc2 else np.nan
    proj="COLOUR-DISSIMILAR" if (np.isfinite(maxdc1) and maxdc1>0.5) or (np.isfinite(maxdc2) and maxdc2>0.5) else ""
    sysrows.append(dict(sysidx=si,members=';'.join(map(str,mem)),n_members=3,
        max_theta=float(r.max_theta),min_theta=float(r.min_theta),dzrange_Ut=float(r.dzrange_Ut),zmean_t=float(r.zmean_t),
        isolated=bool(r.isolated),verdict=verdict,note=note,colour_flag=proj,max_dcol_129_158=maxdc1,max_dcol_106_129=maxdc2))
    for s in mem:
        pr=P.loc[s]; q=Q[(Q.sysidx==si)&(Q.sid==s)]
        rows.append(dict(sysidx=si,sid=s,ra=float(pr.ra),dec=float(pr.dec),cell=pr.cell,m_f158=float(pr.m_f158),z_phot=float(pr.z_phot),ncov_f158=float(pr.ncov_f158),single_visit=bool(pr.single_visit),latent_applicability=("NOT_APPLICABLE multi-visit ncov>=2" if float(pr.ncov_f158)>=2 else "NOT_CHECKED single-visit member (ncov<2)"),peak_offset_px=float(q.peak_offset_px.iloc[0]) if len(q) else np.nan,aperture_snr_r5=float(q.aperture_snr_r5.iloc[0]) if len(q) else np.nan,verdict_system=verdict))
V=pd.DataFrame(rows); S=pd.DataFrame(sysrows)
V.to_csv('work/muse_triplets/pixel_verdicts.csv',index=False)
S.to_csv('work/muse_triplets/system_verdicts.csv',index=False)
print(S.verdict.value_counts().to_dict() if len(S) else 'no systems')
print(S.to_string(index=False))
print('colour flags', int((S.colour_flag!="").sum()) if len(S) else 0)
print('single-visit members',int(V.single_visit.sum()) if len(V) else 0,'of',len(V))
