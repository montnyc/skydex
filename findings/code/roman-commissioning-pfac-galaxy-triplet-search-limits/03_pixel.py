import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import sys, glob, numpy as np, pandas as pd
sys.path.insert(0,"code/muse_triplets"); import photlib
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
os.makedirs("work/muse_triplets/stamps",exist_ok=True)
P=pd.read_parquet('work/muse_photoz/sample_photoz.parquet')
mask=(P.z_phot>=0.06)&(P.z_phot<=0.49)&(P.m_f158<=21)&(P.ncol>=3)&(~P.is_outlier.fillna(False))
T=P[mask].reset_index(drop=True); tp=T.set_index('sid')
df=pd.read_parquet('work/muse_triplets/triples_P21.parquet')
prim=df[df.primary].copy().sort_values(['max_theta','dzrange_Ut','sid_a','sid_b','sid_c'],kind='mergesort').reset_index(drop=True)
print('primary triples P21 deduped',len(prim))
CAP=40
SELlist=prim.head(CAP)
print('SEL n',len(SELlist),'max_theta max in SEL',float(SELlist.max_theta.max()) if len(SELlist) else None)
SELlist.to_csv('work/muse_triplets/pixel_ranked_subset.csv',index=False)
metafiles=[f for f in glob.glob('work/highz/cat/1084/meta_*.csv') if '1088' not in f]
meta=pd.concat([pd.read_csv(f,dtype={'visit':str}) for f in metafiles],ignore_index=True)
meta['mjd']=pd.to_datetime(meta.t_mean).map(lambda t:t.to_julian_date()-2400000.5)
def l3key(cell,filt,t0):
    m=meta[(meta.cell==cell)&(meta.filt==filt)]
    if not len(m): return None,None
    i=int(np.argmin(np.abs(m.mjd.values-t0))) if np.isfinite(t0) else int(np.argmax(m.exptime.values))
    row=m.iloc[i]; key=row.key.replace('/L4/','/L3/').replace('_cat.parquet','_coadd.asdf')
    return key,row.visit
def ap_snr(stamp,cy,cx):
    yy,xx=np.mgrid[0:stamp.shape[0],0:stamp.shape[1]]; rr=np.hypot(yy-cy,xx-cx)
    ann=(rr>10)&(rr<=25)
    if ann.sum()<20 or not np.isfinite(stamp[ann]).any(): return np.nan,np.nan
    bg=float(np.nanmedian(stamp[ann])); noise=float(1.4826*np.nanmedian(np.abs(stamp[ann]-bg)))
    apmask=rr<=5; ap=float(np.nansum(stamp[apmask]))
    snr=(ap-bg*apmask.sum())/(noise*np.sqrt(apmask.sum())) if noise>0 else np.nan
    sub=stamp[max(cy-3,0):cy+4,max(cx-3,0):cx+4]
    if np.isfinite(sub).any():
        iy,ix=np.unravel_index(np.nanargmax(sub),sub.shape); off=float(np.hypot(iy+max(cy-3,0)-cy,ix+max(cx-3,0)-cx))
    else: off=np.nan
    return off,snr
rows=[]; panels=[]
SEL=[(int(r.sid_a),int(r.sid_b),int(r.sid_c)) for r in SELlist.itertuples()]
for si,mem in enumerate(SEL):
    mrows=[tp.loc[s] for s in mem]
    cells=[r.cell for r in mrows]
    print(si,mem,'cells',cells,flush=True)
    for r in mrows:
        key,visit=l3key(r.cell,'f158',float(r.t0_f158))
        rec=dict(sysidx=si,sid=int(r.name),ra=float(r.ra),dec=float(r.dec),cell=r.cell,x=float(r.x),y=float(r.y),m_f158=float(r.m_f158),z_phot=float(r.z_phot),l3key=key,visit=visit)
        if key:
            try:
                cut,x0,y0=photlib.cutout(key,float(r.x),float(r.y),30)
                cy,cx=cut.shape[0]//2,cut.shape[1]//2
                off,snr=ap_snr(cut,cy,cx); rec.update(peak_offset_px=off,aperture_snr_r5=snr,stamp_finite_frac=float(np.isfinite(cut).mean()))
            except Exception as e:
                rec.update(note=f'fetch fail {e}')
        rows.append(rec)
    fig,axes=plt.subplots(1,2,figsize=(8,4))
    for ax,filt in zip(axes,['f158','f106']):
        r0=mrows[0]; key,visit=l3key(r0.cell,filt,float(r0.t0_f158))
        if key is None: ax.set_title(f'{filt} no key'); ax.axis('off'); continue
        try:
            same=[r for r in mrows if r.cell==r0.cell]
            xs=np.array([r.x for r in same]); ys=np.array([r.y for r in same])
            half=int(np.clip(max(xs.max()-xs.min(),ys.max()-ys.min())/2+25,45,150))
            cxm=float(xs.mean()); cym=float(ys.mean())
            cut,x0,y0=photlib.cutout(key,cxm,cym,half)
            v=np.nanpercentile(cut,[1,99.5]); ax.imshow(cut,vmin=v[0],vmax=v[1],cmap='viridis',origin='lower')
            for r in same:
                ax.plot([float(r.x)-x0],[float(r.y)-y0],'r+',ms=11)
                ax.annotate(str(int(r.name)),(float(r.x)-x0,float(r.y)-y0),color='yellow',fontsize=6)
            ax.set_title(f'{filt} cell {r0.cell} half{half}px',fontsize=8); ax.set_xticks([]); ax.set_yticks([])
        except Exception as e:
            ax.set_title(f'{filt} FAIL {e}'); ax.axis('off')
    rrow=SELlist.iloc[si]
    fig.suptitle(f"trip{si} sids {mem} maxth {float(rrow.max_theta):.2f}as cells {cells}",fontsize=8)
    fig.tight_layout(); fn=f'work/muse_triplets/stamps/trip{si:02d}.png'; fig.savefig(fn,dpi=110); plt.close(fig)
    panels.append(fn)
Q=pd.DataFrame(rows); Q.to_csv('work/muse_triplets/pixel_quant.csv',index=False)
print(Q.to_string(index=False)); print('panels',panels)
if panels:
    n=len(panels); ncols=8; nrows=int(np.ceil(n/ncols))
    fig,axes=plt.subplots(nrows,ncols,figsize=(20,2.8*nrows)); axes=np.array(axes).ravel()
    for ax,fn in zip(axes,panels):
        import matplotlib.image as mpimg
        ax.imshow(mpimg.imread(fn)); ax.set_xticks([]); ax.set_yticks([]); ax.set_title(fn.split('/')[-1],fontsize=8)
    for ax in axes[len(panels):]: ax.axis('off')
    fig.tight_layout(); fig.savefig('work/muse_triplets/pixel_montage.png',dpi=100); plt.close(fig)
print('montage saved')
