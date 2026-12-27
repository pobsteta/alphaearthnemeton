# Point 4 : Sentinel-2 L2A (Earth Search, COG sur AWS) aux points v3, année 2022.
# Par zone : scènes de mars à mi-novembre, nuages < 70 % ; masque SCL (4 végétation, 5 sol nu) ;
# par saison (mars-mai, juin-août, sept.-nov.), les 3 scènes où le plus de points sont clairs ;
# 10 bandes lues au point (plus proche voisin). Sortie : s2/obs_<zone>.npz (date, bandes, valide).
import os,sys,time,numpy as np,pandas as pd
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_MULTIPLEX="YES",GDAL_HTTP_VERSION="2",
                  CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif",GDAL_HTTP_MAX_RETRY="5",GDAL_HTTP_RETRY_DELAY="2",AWS_NO_SIGN_REQUEST="YES")
import rasterio
from rasterio.windows import from_bounds
from pyproj import Transformer
from pystac_client import Client
from concurrent.futures import ThreadPoolExecutor
B=['blue','green','red','rededge1','rededge2','rededge3','nir','nir08','swir16','swir22']
v=pd.read_csv('Vmeta.csv',usecols=['x','y','zone'])
cat=Client.open('https://earth-search.aws.element84.com/v1')
os.makedirs('s2',exist_ok=True)
def lire(href,crs_pts,xs,ys):
    with rasterio.open(href) as s:
        w=from_bounds(xs.min()-30,ys.min()-30,xs.max()+30,ys.max()+30,s.transform).round_offsets().round_lengths()
        a=s.read(1,window=w,boundless=True,fill_value=0); t=s.window_transform(w)
        c=((xs-t.c)/t.a).astype(int); r=((ys-t.f)/t.e).astype(int)
        c=np.clip(c,0,a.shape[1]-1); r=np.clip(r,0,a.shape[0]-1); return a[r,c]
def proj(it,x,y):
    crs=it.properties.get('proj:epsg') or int(str(it.properties.get('proj:code')).split(':')[-1])
    xs,ys=Transformer.from_crs(2154,crs,always_xy=True).transform(x,y); return crs,np.asarray(xs),np.asarray(ys)
def essai(f):
    for k in range(3):
        try: return f()
        except Exception as e: err=e; time.sleep(3)
    print('échec',err,flush=True); return None
def masque(it,x,y):
    crs,xs,ys=proj(it,x,y); scl=essai(lambda:lire(it.assets['scl'].href,crs,xs,ys))
    return None if scl is None else np.isin(scl,(4,5))
def bandes(it,x,y):
    crs,xs,ys=proj(it,x,y); return essai(lambda:np.stack([lire(it.assets[b].href,crs,xs,ys) for b in B],1).astype(np.uint16))
SAISONS=[(3,5),(6,8),(9,11)]; PAR_SAISON=3
def choisir(mois,clair):
    """les PAR_SAISON scènes les plus claires de chaque saison (au moins 30 % de points clairs)"""
    k=[]
    for a,b in SAISONS:
        i=[j for j in range(len(mois)) if a<=mois[j]<=b and clair[j]>=.3]; k+=sorted(i,key=lambda j:-clair[j])[:PAR_SAISON]
    return sorted(k)
def zone(zq):
    z,q=zq
    f=f's2/obs_{z}.npz'
    if os.path.exists(f): return
    t=time.time(); x=q.x.values; y=q.y.values
    lon,lat=Transformer.from_crs(2154,4326,always_xy=True).transform([x.min(),x.max()],[y.min(),y.max()])
    its=list(cat.search(collections=['sentinel-2-l2a'],bbox=[lon[0],lat[0],lon[1],lat[1]],datetime='2022-03-01/2022-11-15',
                        query={'eo:cloud_cover':{'lt':70}}).items())
    with ThreadPoolExecutor(10) as ex: M=list(ex.map(lambda it:masque(it,x,y),its))
    its=[it for it,m in zip(its,M) if m is not None]; M=[m for m in M if m is not None]
    k=choisir([int(it.properties['datetime'][5:7]) for it in its],[m.mean() for m in M])
    with ThreadPoolExecutor(10) as ex: XB=list(ex.map(lambda j:bandes(its[j],x,y),k))
    R=[(its[j].properties['datetime'][:10],X,M[j]) for j,X in zip(k,XB) if X is not None]
    if not R: print('zone',z,'aucune scène',flush=True); np.savez(f,idx=q.index.values,d=np.array([]),X=np.zeros((0,len(q),10)),ok=np.zeros((0,len(q)),bool)); return
    np.savez(f,idx=q.index.values,d=np.array([r[0] for r in R]),X=np.stack([r[1] for r in R]),ok=np.stack([r[2] for r in R]))
    print('zone',z,len(its),'scènes,',len(R),'gardées',round(time.time()-t),'s',flush=True)
with ThreadPoolExecutor(4) as ex: list(ex.map(zone,v.groupby('zone')))
print('FIN',flush=True)
