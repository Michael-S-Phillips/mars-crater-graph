"""Pilot (Cowork, Dec 15, 2026): depths with a grid search for the crater center.
The unconstrained search wanders for large craters (shifts of 5-15 km); constrain it before production use.
"""
import math, numpy as np, pandas as pd, rasterio
from rasterio.windows import Window
from concurrent.futures import ThreadPoolExecutor
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from pilot_depths import URL, ENV, R, W0, H0
def score(a, ok, xx, yy, cx, cy, px, py, r):
    dx=(xx+0.5-cx)*px; dy=(yy+0.5-cy)*py; d=np.hypot(dx,dy)/r
    rs=ok&(d>0.8)&(d<1.25); fl=ok&(d<0.5)
    if rs.sum()<40 or fl.sum()<5: return -1e9, np.nan, np.nan
    th=np.arctan2(dy[rs],dx[rs]); bins=np.floor((th+np.pi)/(2*np.pi)*36).astype(int)
    rim=np.median(pd.Series(a[rs]).groupby(bins).max().values)
    floor=np.percentile(a[fl],5)
    return rim-floor, rim, floor
def run(row):
    lat, lon, D = row.lat, ((row.lon+180)%360)-180, row.D_km*1000; r=D/2
    L=int(np.clip(np.floor(np.log2(max(D/(60*18.0),1))),0,8))
    W,H=W0/2**L,H0/2**L; py=math.pi*R/H; px=py*math.cos(math.radians(lat))
    cx=(lon+180)/360*W; cy=(90-lat)/180*H; hx,hy=2.2*r/px,2.2*r/py
    win=Window(int(cx-hx),int(cy-hy),int(2*hx)+2,int(2*hy)+2)
    with rasterio.Env(**ENV):
        with rasterio.open(URL, overview_level=(L-1) if L>0 else None) as s:
            a=s.read(1,window=win,boundless=True,fill_value=-9999).astype(float)
    a[a<=-9000]=np.nan; ok=np.isfinite(a)
    yy,xx=np.mgrid[0:a.shape[0],0:a.shape[1]]
    c0x,c0y=cx-win.col_off,cy-win.row_off
    d0,_,_=score(a,ok,xx,yy,c0x,c0y,px,py,r)
    best=(d0,0,0)
    for fx in np.arange(-0.7,0.71,0.1):
        for fy in np.arange(-0.7,0.71,0.1):
            sc,_,_=score(a,ok,xx,yy,c0x+fx*r/px,c0y+fy*r/py,px,py,r)
            if sc>best[0]: best=(sc,fx,fy)
    # refine
    b=best
    for fx in np.arange(b[1]-0.08,b[1]+0.081,0.04):
        for fy in np.arange(b[2]-0.08,b[2]+0.081,0.04):
            sc,_,_=score(a,ok,xx,yy,c0x+fx*r/px,c0y+fy*r/py,px,py,r)
            if sc>best[0]: best=(sc,fx,fy)
    return dict(node=row.node,d_cat=d0/1000,d_fit=best[0]/1000,shift_e_km=best[1]*r/1000,shift_n_km=-best[2]*r/1000)
o=pd.read_csv('pilot_depths.csv')
with ThreadPoolExecutor(16) as ex: res=list(ex.map(run,[r for r in o.itertuples()]))
o=o.merge(pd.DataFrame(res),on='node'); o.to_csv('pilot_depths3.csv',index=False)
o['shift_km']=np.hypot(o.shift_e_km,o.shift_n_km)
s=o[o.D_km<5].copy(); s['bin']=pd.cut(s.D_km,[1,2,3,5]); s['dD_cat']=s.d_cat/s.D_km; s['dD_fit']=s.d_fit/s.D_km
print(s.groupby('bin',observed=True)[['dD_cat','dD_fit','shift_km']].median().round(3))
b=o[o.D_km>=5].dropna(subset=['depth_km']).copy(); b['bin']=pd.cut(b.D_km,[5,10,20,50,150]); b['ratio_fit']=b.d_fit/b.depth_km; b['ratio_cat']=b.d_cat/b.depth_km
print(b.groupby('bin',observed=True)[['ratio_cat','ratio_fit','shift_km']].median().round(3))
print('median shift E,N (km), all:', o.shift_e_km.median().round(3), o.shift_n_km.median().round(3))
print('log-corr fit vs MOLA by bin:', b.groupby('bin',observed=True).apply(lambda x: np.corrcoef(np.log(x.depth_km.clip(.01)),np.log(x.d_fit.clip(.01)))[0,1]).round(3).to_dict())
