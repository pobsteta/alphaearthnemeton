from wms import *
import geopandas as gpd,shapely,threading,time
from shapely.geometry import shape
from concurrent.futures import ThreadPoolExecutor
z=json.load(open('zones.json')); 
def zone(k):
    x0,y0,x1,y1=[v for v in z[k][:4]]; x0-=100;y0-=100;x1+=100;y1+=100
    W=int((x1-x0)/5);H=int((y1-y0)/5)
    if W>2040 or H>2040: raise SystemExit('grand')
    a=getmap((x0,y0,x1,y1),W,H)[...,3]>0
    left=nd.binary_erosion(a,iterations=2); F={}; n=0; t0=time.time()
    from rasterio.features import rasterize
    from rasterio.transform import from_origin
    tr=from_origin(x0,y1,5,5); H,W=a.shape
    rng=np.random.default_rng(k)
    while n<900:
        # priorité au plus grand reste : tirage uniforme parmi les pixels non couverts
        ii=np.flatnonzero(left)
        if len(ii)<400: break      # < 1 ha restant
        i=ii[rng.integers(len(ii))]; r,c=divmod(i,W); X=x0+c*5+2.5;Y=y1-r*5-2.5
        try: fs=info(X,Y,n=20,d=50).json()['features']
        except Exception: time.sleep(1); n+=1; continue
        n+=1; new=[f for f in fs if f['id'] not in F]
        for f in new: F[f['id']]=dict(f['properties'],id=f['id'],zone=k,geometry=shape(f['geometry']))
        if new: left&=~(rasterize([(F[f['id']]['geometry'],1) for f in new],out_shape=(H,W),transform=tr,all_touched=True)>0)
        left[max(0,r-1):r+2,max(0,c-1):c+2]=False
    print(k,len(F),n,'reste ha',round(left.sum()*25/1e4,1),round(time.time()-t0),'s',flush=True)
    return list(F.values())
with ThreadPoolExecutor(8) as ex: R=[f for l in ex.map(zone,range(len(z))) for f in l]
g=gpd.GeoDataFrame(R,crs=2154).drop_duplicates('id'); g['geometry']=g.geometry.make_valid(); g['ha']=g.area/1e4; g.to_file('v3b.gpkg'); print('FIN',len(g),g.ha.sum())
