import requests,numpy as np,io,json
from PIL import Image
from scipy import ndimage as nd
U="https://data.geopf.fr/wms-v/ows"; L="BETA-IGN_BDFORETV3_TEST"
S=requests.Session()
def getmap(b,w,h):
    r=S.get(U,params=dict(SERVICE="WMS",VERSION="1.3.0",REQUEST="GetMap",LAYERS=L,STYLES="",CRS="EPSG:2154",BBOX=",".join(map(str,b)),WIDTH=w,HEIGHT=h,FORMAT="image/png",TRANSPARENT="true"),timeout=90)
    return np.array(Image.open(io.BytesIO(r.content)).convert("RGBA"))
def info(x,y,n=5,d=5,fmt="application/json"):
    r=S.get(U,params=dict(SERVICE="WMS",VERSION="1.3.0",REQUEST="GetFeatureInfo",LAYERS=L,QUERY_LAYERS=L,STYLES="",CRS="EPSG:2154",BBOX=f"{x-d},{y-d},{x+d},{y+d}",WIDTH=101,HEIGHT=101,I=50,J=50,INFO_FORMAT=fmt,FEATURE_COUNT=n,FORMAT="image/png"),timeout=90)
    return r
if __name__=="__main__":
    out=[]; 
    for x0 in range(100000,1250000,230000):
        for y0 in range(6040000,7120000,216000):
            a=getmap((x0,y0,x0+230000,y0+216000),2300,2160)[...,3]>0
            l,n=nd.label(nd.binary_dilation(a,iterations=6))
            for s in nd.find_objects(l):
                sub=a[s]; ii=np.argwhere(sub)
                y,x=ii[len(ii)//2]; y+=s[0].start;x+=s[1].start
                out.append((x0+s[1].start*100,y0+216000-s[0].stop*100,x0+s[1].stop*100,y0+216000-s[0].start*100,int(sub.sum()),x0+x*100+50,y0+216000-y*100-50))
    print(len(out)); [print(o) for o in out[:80]]
    json.dump([[float(v) for v in o] for o in out],open("zones.json","w"))
    for o in out[:3]:
        r=info(o[5],o[6],d=200); print(r.status_code,r.text[:900])
