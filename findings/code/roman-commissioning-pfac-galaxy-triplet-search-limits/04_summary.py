import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import numpy as np, pandas as pd, json
res=json.load(open('work/muse_triplets/triplet_summary.json'))
rows=[]
for tier in ['P21','P22']:
    G=pd.concat([pd.read_csv(f'work/muse_triplets/grid_real_{tier}.csv')]).reset_index(drop=True)
    C=np.load(f'work/muse_triplets/C1_{tier}.npz'); grid=C['grid']
    for k,r in G.iterrows():
        arr=grid[:,k]; sd=float(arr.std(ddof=1)); mean=float(arr.mean())
        sig=(float(r['count'])-mean)/sd if sd>0 else 0.0
        rows.append(dict(tier=tier,max_theta=r.max_theta_bin,dz=r.dz_bin,z=r.z_bin,real=int(r['count']),C1_mean=mean,C1_sd=sd,sigma_C1=sig))
R=pd.DataFrame(rows); R.to_csv('work/muse_triplets/grid_vs_C1.csv',index=False)
print(R.sort_values('sigma_C1',ascending=False).head(15).to_string(index=False))
for tier in ['P21','P22']:
    d=res[tier]
    print(tier,'real primary triples',d['primary_triples'],'C1 mean/sd',d['C1_primary_mean'],d['C1_primary_sd'],
          'sigma',(d['primary_triples']-d['C1_primary_mean'])/d['C1_primary_sd'] if d['C1_primary_sd'] else None,
          'C2a mean/max',d['C2a_primary_mean'],d['C2a_primary_max'],'isolated real/C1',d['primary_triples_isolated'],d['C1_isolated_mean'])
p=res['P21']; excess=p['primary_triples']-p['C1_primary_mean']
ul95=max(0.0,excess)+1.645*np.sqrt(max(p['primary_triples'],1)+p['C1_primary_sd']**2)
print('P21 excess',excess,'approx95UL',ul95)
with open('work/muse_triplets/summary.txt','w') as f:
    f.write(f"P21 rawN={p['Nraw']} dedupN={p['Ndedup']} dupgroups>1={p['dup_groups_gt1']} spatialpairs<40dedup={p['spatial_pairs_lt40_dedup']} primarypairsdedup={p['primary_pairs_dedup']}\n")
    f.write(f"P21 triangles<40dedup={p['triangles_lt40']} diag_min0.5-1.5={p['diag_min05_15']} primary_triples(real)={p['primary_triples']} isolated(real)={p['primary_triples_isolated']} components>=3_with_triangle={p['components_ge3_with_triangle']}\n")
    f.write(f"C1 randomised-z x200 mean={p['C1_primary_mean']:.2f} sd={p['C1_primary_sd']:.2f} max={p['C1_primary_max']} excess={excess:.2f} sigma={(excess/p['C1_primary_sd'] if p['C1_primary_sd'] else 0):.2f} isolated_C1mean={p['C1_isolated_mean']:.2f} sd={p['C1_isolated_sd']:.2f}\n")
    f.write(f"C2a displaced300as x20 mean={p['C2a_primary_mean']:.2f} sd={p['C2a_primary_sd']:.2f} max={p['C2a_primary_max']} values={p['C2a_values']} triangles_mean={p['C2a_triangles_mean']:.1f}\n")
    f.write(f"C3 sigma0.086 mean={p['C3_sigma0.086_mean']:.2f} sd={p['C3_sigma0.086_sd']:.2f}; sigma0.093 mean={p['C3_sigma0.093_mean']:.2f} sd={p['C3_sigma0.093_sd']:.2f}\n")
    f.write(f"Approx 95% upper bound on excess over randomised-z (max(0,excess)+1.645*sqrt(real+C1sd^2)) = {ul95:.2f} triples\n")
    q=res['P22']
    f.write(f"P22 rawN={q['Nraw']} dedupN={q['Ndedup']} triangles<40={q['triangles_lt40']} primary(real)={q['primary_triples']} C1mean={q['C1_primary_mean']:.2f} C1sd={q['C1_primary_sd']:.2f} C1max={q['C1_primary_max']} C2a_mean={q['C2a_primary_mean']:.2f} C2a_max={q['C2a_primary_max']} isolated_real={q['primary_triples_isolated']} C1isolatedmean={q['C1_isolated_mean']:.2f}\n")
    f.write("Interpretation: C1 preserves positions/clustering and destroys z correlation; C2a destroys clustering too. Real~C1 means no detectable photo-z-consistent triplet excess beyond chance assembly from clustered pairs given NMAD=0.086 and concentrated z_phot. Real>>C2a reflects ordinary clustering, not physical triplets.\n")
print(open('work/muse_triplets/summary.txt').read())
