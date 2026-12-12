import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import numpy as np, pandas as pd, json
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from PIL import Image
os.makedirs('work/muse_triplets/figs',exist_ok=True)
def towebp(png,webp,q=85):
    im=Image.open(png).convert('RGB'); im.save(webp,quality=q,method=6)
res=json.load(open('work/muse_triplets/triplet_summary.json'))
G=pd.read_csv('work/muse_triplets/grid_vs_C1.csv')
# Fig1 real vs C1 by max_theta bin, dzrange<=2Ut, P21
fig,axes=plt.subplots(1,2,figsize=(10,4))
p21=G[G.tier=='P21']
for ax,dzs,label in [(axes[0],['0-1Ut'],'dzrange 0-1Ut'),(axes[1],['0-1Ut','1-2Ut'],'dzrange<=2Ut')]:
    s=p21[p21.dz.isin(dzs)].groupby('max_theta',sort=False)[['real','C1_mean']].sum()
    order=['1.5-5','5-10','10-20','20-40']; s=s.reindex(order).fillna(0)
    x=np.arange(len(order)); w=0.35
    ax.bar(x-w/2,s.real,w,label='real'); ax.bar(x+w/2,s.C1_mean,w,label='randomised-z mean')
    ax.set_xticks(x,order); ax.set_xlabel('max pairwise theta bin (arcsec)'); ax.set_title(label); ax.legend(fontsize=8)
axes[0].set_ylabel('triangles (P21)')
fig.suptitle('Real vs randomised-z control (C1, 200 permutations) by max separation')
fig.tight_layout(); fig.savefig('work/muse_triplets/figs/fig_real_vs_C1.png',dpi=150); plt.close(fig); towebp('work/muse_triplets/figs/fig_real_vs_C1.png','work/muse_triplets/figs/fig_real_vs_C1.webp')
# Fig2 max_theta vs dzrange_Ut scatter primary box
df=pd.read_parquet('work/muse_triplets/triples_P21.parquet')
fig,ax=plt.subplots(figsize=(7,5))
sub=df[df.min_theta>=1.5]
sc=ax.scatter(sub.max_theta,sub.dzrange_Ut,c=sub.primary.astype(int),s=10,cmap='viridis',vmin=0,vmax=1)
ax.axhline(2,color='r',ls='--',label='primary dzrange<=2Ut (per-edge criteria also required)')
ax.axvline(20,color='r',ls='--',label='primary max_theta<=20as')
ax.set_xlim(0,40); ax.set_ylim(0,4); ax.set_xlabel('max pairwise theta (arcsec)'); ax.set_ylabel('dz range / Ut, Ut=0.086(1+z_tmean)')
ax.set_title('P21 deduped triangles: primary triples highlighted'); ax.legend(fontsize=8)
fig.colorbar(sc,label='primary (1=yes)')
fig.tight_layout(); fig.savefig('work/muse_triplets/figs/fig_theta_dz.png',dpi=150); plt.close(fig); towebp('work/muse_triplets/figs/fig_theta_dz.png','work/muse_triplets/figs/fig_theta_dz.webp')
# montage webp from pixel montage png if present
try:
    towebp('work/muse_triplets/pixel_montage.png','work/muse_triplets/figs/montage40.webp',q=80)
except Exception as e:
    print('montage webp fail',e)
try:
    towebp('work/muse_triplets/stamps/zoom_edge.png','work/muse_triplets/figs/zoom_edge.webp',q=80)
except Exception as e:
    print('zoom webp fail',e)
for f in ['fig_theta_dz.webp','fig_real_vs_C1.webp','montage40.webp','zoom_edge.webp']:
    p=f'work/muse_triplets/figs/{f}'
    print(f, os.path.getsize(p) if os.path.exists(p) else 'missing')
