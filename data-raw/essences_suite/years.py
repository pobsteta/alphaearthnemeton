from aefx import *
a=pd.read_csv('nat_emb_u.csv',usecols=['x','y']);b=pd.read_csv('v3pts.csv',usecols=['x','y']); x=np.r_[a.x,b.x];y=np.r_[a.y,b.y]
os.makedirs('blky',exist_ok=True)
for yr in (2023,2021,2024,2020):
    if os.path.exists(f'c_{yr}.npy'): continue
    t=time.time(); o=sample(x,y,yr,workers=20,cache='blky'); np.save(f'c_{yr}.npy',o); print('OK',yr,'manquants',int((o==-128).any(1).sum()),round(time.time()-t),flush=True)
print('TOUT')
