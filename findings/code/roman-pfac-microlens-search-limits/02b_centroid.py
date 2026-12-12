"""Per-exposure centroid-vs-catalogue offsets from vet_pixel.csv (no downloads).
Absolute pixel centroid differences across exposures/detectors are not a sky
offset (dither steps move the pixel position); the per-exposure offset of the
aperture centroid from the catalogue x/y is the meaningful whole-PSF check."""
import os
for _k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[_k]="1"
import numpy as np, pandas as pd
pix=pd.read_csv("./work/muse_microlens/results/vet_pixel.csv")
pix["cent_off_px"]=np.hypot(pix.cx-pix.x_psf,pix.cy-pix.y_psf); pix["cent_off_arcsec"]=pix.cent_off_px*0.11
pix.to_csv("./work/muse_microlens/results/vet_pixel_centroid.csv",index=False)
print(pix[["rid","phase","exp","filt","cent_off_px","cent_off_arcsec","aper_nJy","cat_fluxc"]].to_string(index=False))
