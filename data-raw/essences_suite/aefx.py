# Lit les blocs internes (1024 px) des tuiles AlphaEarth et échantillonne des pixels L93 (plus proche voisin)
import os,sys,time,numpy as np,pandas as pd,geopandas as gpd
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_MULTIPLEX="YES",GDAL_HTTP_VERSION="2",GDAL_HTTP_MERGE_CONSECUTIVE_RANGES="YES",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tiff",GDAL_HTTP_MAX_RETRY="5",GDAL_HTTP_RETRY_DELAY="2",GDAL_NUM_THREADS="2",GDAL_CACHEMAX="256")
import rasterio
from rasterio.windows import Window
from pyproj import Transformer
from concurrent.futures import ThreadPoolExecutor,as_completed
def assign(x,y,year):
    ix=gpd.read_file('ix.gpkg',bbox=(-5.5,41,10,51.5),where=f"year={year}",ignore_geometry=True)
    n=len(x); T=np.full(n,-1); C=np.zeros(n,int); R=np.zeros(n,int); lon,_=Transformer.from_crs(2154,4326,always_xy=True).transform(x,y)
    zone=np.floor((lon+180)/6).astype(int)+1
    for crs,g in ix.groupby('crs'):
        u,v=Transformer.from_crs(2154,crs,always_xy=True).transform(x,y)
        own=zone==int(crs[-2:])
        for t in g.itertuples():
            m=(T<0)&own&(u>=t.utm_west)&(u<t.utm_east)&(v>t.utm_south)&(v<=t.utm_north)
            T[m]=t.Index;C[m]=((u[m]-t.utm_west)/10).astype(int);R[m]=((t.utm_north-v[m])/10).astype(int)
    print('pixels sans tuile',int((T<0).sum()))
    return ix,T,C,R
def sample(x,y,year,workers=10,cache=None):
    """matrice int8 n x 64 (brut)"""
    ix,T,C,R=assign(x,y,year); out=np.full((len(x),64),-128,np.int8)
    key=pd.DataFrame(dict(t=T,i=C//1024,j=R//1024)); G=[(k,v.index.values) for k,v in key[key.t>=0].groupby(['t','i','j'])]
    print(len(G),'blocs',flush=True); t0=time.time()
    def job(a):
        (t,i,j),idx=a
        f=f"{cache}/{year}_{t}_{i}_{j}.npy" if cache else None
        if f and os.path.exists(f): 
            o=np.load(f)
            if len(o)==len(idx): return idx,o
        url="/vsicurl/https://storage.googleapis.com/alphaearth_foundations/"+ix.path[t][len("gs://alphaearth_foundations/"):]
        for k in range(4):
            try:
                with rasterio.open(url) as s:
                    # sens des lignes : certaines tuiles sont stockées sud->nord
                    H=s.height; c=C[idx]; r=R[idx]
                    if s.transform.e>0: r=H-1-r
                    r0,c0=r.min(),c.min()
                    a=s.read(window=Window(c0,r0,c.max()-c0+1,r.max()-r0+1))
                    o=a[:,r-r0,c-c0].T
                if f: np.save(f,o)
                return idx,o
            except Exception as e: err=e; time.sleep(3)
        print('ECHEC',t,i,j,err,flush=True); return idx,None
    done=0
    with ThreadPoolExecutor(workers) as ex:
        for fu in as_completed([ex.submit(job,a) for a in G]):
            idx,o=fu.result(); done+=1
            if o is not None: out[idx]=o
            if done%20==0: print(done,round(time.time()-t0),'s',flush=True)
    return out
def deq(b):
    b=b.astype(np.float32); return np.sign(b)*(b/127.5)**2
