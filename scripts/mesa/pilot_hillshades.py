"""Pilot quick-look: MESA hillshades and profiles of 1-2 km craters at catalog positions."""
import math, numpy as np, pandas as pd, rasterio, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from rasterio.windows import Window
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from pilot_depths import URL, ENV, R, W0, H0
o=pd.read_csv('pilot_depths3.csv'); s=o[(o.D_km<2)].sort_values('d_recenter').iloc[[0,15,30,45,60,79]]
fig,axs=plt.subplots(2,6,figsize=(18,6.4))
for k,row in enumerate(s.itertuples()):
    lat,lon,D=row.lat,((row.lon+180)%360)-180,row.D_km*1000
    H=H0; W=W0; py=math.pi*R/H; px=py*math.cos(math.radians(lat))
    cx=(lon+180)/360*W; cy=(90-lat)/180*H; hx,hy=1.5*D/px,1.5*D/py
    win=Window(int(cx-hx),int(cy-hy),int(2*hx),int(2*hy))
    with rasterio.Env(**ENV):
        with rasterio.open(URL) as src: a=src.read(1,window=win).astype(float)
    a[a<-9000]=np.nan
    gy,gx=np.gradient(a,py,px); hs=np.clip(( -gx*0.7 + gy*0.7 + 1)/np.sqrt(gx**2+gy**2+1),0,1)
    axs[0,k].imshow(hs,cmap='gray'); axs[0,k].set_title(f"D={row.D_km:.2f} km d/D={row.d_recenter/row.D_km:.3f}",fontsize=8)
    c=a.shape[0]//2; axs[1,k].plot((np.arange(a.shape[1])-a.shape[1]/2)*px/1000, a[c,:]-np.nanmin(a[c,:])); axs[1,k].set_xlabel('km'); axs[1,k].set_ylabel('m')
    for ax in axs[:,k]: ax.tick_params(labelsize=7)
fig.tight_layout(); fig.savefig('small_craters.png',dpi=80)
