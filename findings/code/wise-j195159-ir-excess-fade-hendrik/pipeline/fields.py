import numpy as np, json
from astropy.coordinates import SkyCoord; import astropy.units as u
rng=np.random.default_rng(20261211)
SFR=[(209,-19,9),(172,-15,8),(353,17,7),(80,1,5),(287.5,-0.6,3),(28,3,5),(159,-20,5),(340,15,6),(300,-16,5),
     (265,0,5),(110,3,4),(224,-2,4),(351,0.5,2),(0,0,4),(134,1,3),(15,0,3),(206,-2,2),(280.5,-32.9,6),(302.8,-44.3,3),(121,-22,1),(78,-8,3)]
def ok(l,b):
    c=SkyCoord(l*u.deg,b*u.deg,frame='galactic')
    return all(c.separation(SkyCoord(L*u.deg,B*u.deg,frame='galactic')).deg>r for L,B,r in SFR)
out=[]
def draw(n,bmin,bmax,rad,tag):
    k=0
    while k<n:
        l=rng.uniform(0,360); sb=rng.uniform(np.sin(np.radians(bmin)),np.sin(np.radians(bmax)))*rng.choice([-1,1])
        b=np.degrees(np.arcsin(sb))
        if not ok(l,b): continue
        c=SkyCoord(l*u.deg,b*u.deg,frame='galactic').icrs
        out.append(dict(name=f"{tag}{k:02d}",ra=round(c.ra.deg,5),dec=round(c.dec.deg,5),l=round(l,3),b=round(b,3),rad=rad,typ=tag)); k+=1
draw(40,10,90,0.25,"H")   # zufällige hohe Breite
draw(8,4,10,0.15,"M")     # mittlere Breite
draw(12,0,4,0.07,"D")     # dichte Felder
json.dump(out,open("fields.json","w"),indent=0)
for f in out: print(f["name"],f["ra"],f["dec"],f["rad"])
