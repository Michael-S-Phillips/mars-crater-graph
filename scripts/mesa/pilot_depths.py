"""Pilot (Cowork, Dec 15, 2026): MESA rim-to-floor depths for a stratified crater sample vs. Robbins MOLA depths.

Run from the repo root: python scripts/mesa/pilot_depths.py  (writes pilot_depths.csv in the current directory)
"""

import os, math, time, numpy as np, pandas as pd, rasterio
from rasterio.windows import Window
from concurrent.futures import ThreadPoolExecutor
# The CA bundle is only needed behind the Cowork proxy; on a normal network leave it out.
CA=os.path.expanduser("~/.ccr/ca-bundle.crt")
URL="/vsicurl/https://planetarydems.s3.us-west-2.amazonaws.com/mars/mesa/v1/dem/mesa_mars_dem_18m_v1.tif"
ENV=dict(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_HTTP_MULTIRANGE="YES", GDAL_HTTP_MERGE_CONSECUTIVE_RANGES="YES",
         GDAL_CACHEMAX=256)
if os.path.exists(CA):
    ENV.update(GDAL_CURL_CA_BUNDLE=CA, CURL_CA_BUNDLE=CA)
R=3396190.0; W0,H0=1185494,592747
def depth(row):
    lat, lon, D = row.lat, ((row.lon+180)%360)-180, row.D_km*1000
    L=int(np.clip(np.floor(np.log2(max(D/(100*18.0),1))),0,8))
    W,H=W0/2**L,H0/2**L; py=math.pi*R/H; px=py*math.cos(math.radians(lat))
    cx=(lon+180)/360*W; cy=(90-lat)/180*H; r=D/2; half=1.5*r
    hx=half/px; hy=half/py
    win=Window(int(cx-hx),int(cy-hy),int(2*hx)+2,int(2*hy)+2)
    try:
        with rasterio.Env(**ENV):
            with rasterio.open(URL, overview_level=(L-1) if L>0 else None) as s:
                a=s.read(1,window=win,boundless=True,fill_value=-9999).astype(float)
    except Exception as e:
        return dict(node=row.node, L=L, err=str(e)[:60])
    a[a<=-9000]=np.nan
    yy,xx=np.mgrid[0:a.shape[0],0:a.shape[1]]
    dx=(xx+win.col_off+0.5-cx)*px; dy=(yy+win.row_off+0.5-cy)*py
    d=np.hypot(dx,dy)/r; th=np.arctan2(dy,dx)
    ok=np.isfinite(a)
    rim_sel=ok&(d>0.8)&(d<1.2)
    if rim_sel.sum()<50 or (ok&(d<0.6)).sum()<10: return dict(node=row.node,L=L,err="few px")
    bins=np.floor((th[rim_sel]+np.pi)/(2*np.pi)*72).astype(int)
    rmax=pd.Series(a[rim_sel]).groupby(bins).max()
    rim=float(np.median(rmax))
    floor=float(np.nanpercentile(a[ok&(d<0.6)],1))
    outside=float(np.nanmedian(a[ok&(d>1.3)&(d<1.5)])) if (ok&(d>1.3)).sum()>20 else np.nan
    return dict(node=row.node,L=L,mesa_depth_km=(rim-floor)/1000,mesa_rim_km=(rim-outside)/1000,nan_frac=1-ok.mean())
if __name__=="__main__":
    n=pd.read_csv('outputs/nodes.csv.gz',low_memory=False,usecols=['node','lat','lon','D_km','DEG_RIM','unit_period'])
    dep=pd.read_parquet('outputs/crater_depths_matched.parquet')[['node','depth_km','rim_km']]
    rng=np.random.default_rng(1)
    big=n.merge(dep,on='node')
    samp=[]
    for lo,hi,k in [(5,10,80),(10,20,80),(20,50,80),(50,150,60)]:
        s=big[(big.D_km>=lo)&(big.D_km<hi)]; samp.append(s.sample(min(k,len(s)),random_state=1))
    sc=pd.read_csv('work/crater_state_1_100km_1027.csv.gz',usecols=['crater_id','deg_rim_score'])
    nn=pd.read_csv('outputs/nodes.csv.gz',low_memory=False,usecols=['node','CRATER_ID']).merge(sc,left_on='CRATER_ID',right_on='crater_id')
    fresh=n.merge(nn[['node','deg_rim_score']],on='node')
    for lo,hi,k in [(1,2,80),(2,5,80)]:
        s=fresh[(fresh.D_km>=lo)&(fresh.D_km<hi)&(fresh.deg_rim_score>=0.9)]; samp.append(s.sample(min(k,len(s)),random_state=1))
    S=pd.concat(samp).drop_duplicates('node')
    t=time.time()
    with ThreadPoolExecutor(16) as ex: res=list(ex.map(depth,[r for r in S.itertuples()]))
    out=S.merge(pd.DataFrame(res),on='node',how='left')
    out.to_csv('pilot_depths.csv',index=False)
    print(f"{len(S)} craters in {time.time()-t:.0f} s; errors: {out.get('err',pd.Series(dtype=str)).notna().sum()}")
