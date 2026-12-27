from aefx import *
import shapely
g=gpd.read_file('v3b.gpkg')
M={'01':'Chenes decidus','06':'Chenes sempervirents','09':'Hetre','10':'Chataignier','14':'Robinier','19':'Peuplier','51':'Pin maritime','52':'Pin sylvestre','53':'Pin laricio/noir','57':'Pin d Alep','58':'Pin a crochets/cembro','61':'Sapin-epicea','62':'Sapin-epicea','61-62':'Sapin-epicea','63':'Meleze','64':'Douglas'}
print(g.groupby(['code_essence','libelle_essence']).ha.agg(['count','sum']).sort_values('sum',ascending=False).round(0).to_string())
print('pur',g[g.code_essence.isin(M)].ha.sum()/g.ha.sum())
P=[]
c=g.copy(); c['geometry']=c.geometry.buffer(-20); c=c[~c.is_empty]
for r in c.itertuples():
    x0,y0,x1,y1=r.geometry.bounds
    gx,gy=np.meshgrid(np.arange(np.floor(x0/40)*40+5,x1,40),np.arange(np.floor(y0/40)*40+5,y1,40)); gx=gx.ravel();gy=gy.ravel()
    m=shapely.contains_xy(r.geometry,gx,gy)
    if m.any(): P.append(pd.DataFrame(dict(x=gx[m],y=gy[m],poly=r.id,zone=r.zone,code=r.code_essence,tff=r.code_tff,mill=r.millesime)))
p=pd.concat(P,ignore_index=True); p['v3']=p.code.map(M); print(len(p),p.v3.notna().sum())
o=sample(p.x.values,p.y.values,2022,workers=12,cache='blk'); d=deq(o); ok=(o!=-128).all(1); print('ok',ok.mean())
# BD Forêt V2 par zone
import requests
from shapely.geometry import shape
L=[]
for k,q in p.groupby('zone'):
    s=0
    while True:
        r=requests.get("https://data.geopf.fr/wfs/ows",params=dict(SERVICE="WFS",VERSION="2.0.0",REQUEST="GetFeature",TYPENAMES="LANDCOVER.FORESTINVENTORY.V2:formation_vegetale",OUTPUTFORMAT="application/json",SRSNAME="EPSG:2154",COUNT=1000,STARTINDEX=s,SORTBY="id",BBOX=f"{q.x.min()},{q.y.min()},{q.x.max()},{q.y.max()},EPSG:2154"),timeout=120).json()['features']
        L+=[dict(tfv_code=f['properties']['code_tfv'],tfv=f['properties']['tfv'],essence=f['properties'].get('essence'),geometry=shape(f['geometry'])) for f in r]; s+=1000
        if len(r)<1000: break
v=gpd.GeoDataFrame(L,crs=2154); v.to_file('v2zones.gpkg'); print('v2',len(v))
j=gpd.sjoin(gpd.GeoDataFrame(p[[]],geometry=gpd.points_from_xy(p.x,p.y),crs=2154),v,how='left',predicate='within'); j=j[~j.index.duplicated()]
p['v2code']=j.tfv_code; 
for i in range(64): p[f"A{i:02d}"]=d[:,i]
p[ok].to_csv('v3pts.csv',index=False); print('FIN',p.v2code.notna().mean())
