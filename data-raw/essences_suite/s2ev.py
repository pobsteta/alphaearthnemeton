# Point 4 : apport de Sentinel-2 (2022) aux embeddings AlphaEarth, sur les points v3 seuls.
# Scènes : les 3 plus claires par saison et par zone (voir s2.py).
# Variables S2 par point : médianes de saison (printemps mars-mai, été juin-août, automne sept.-nov.)
# des 10 bandes et du NDVI, pixels SCL 4/5 seulement ; manquants remplacés par la médiane de la zone.
# Apprentissage sur les points v3 purs (16 classes : 14 + bouleau, saule) des autres plis, mêmes plis
# que le point 1 ; réseaux (2) + forêt aléatoire. Variantes : AlphaEarth 5 ans, S2 seul, AlphaEarth + S2.
from base import *
from sklearn.ensemble import RandomForestClassifier
import glob
n,XN,v,XV=load(); fo=folds(v)
NOM={**PUR,'12':'Bouleau','25':'Saule'}; lab=v.code.map(NOM)
S=np.full((len(v),33),np.nan,np.float32); nobs=np.zeros((len(v),3),int)
for f in glob.glob('s2/obs_*.npz'):
    o=np.load(f); idx=o['idx']
    if len(o['d'])==0: continue
    m=pd.to_datetime(o['d']).month.values; X=o['X'].astype(np.float32); ok=o['ok']
    # même règle que s2.py pour les zones extraites avant elle : 3 scènes les plus claires par saison
    k=[]
    for a,b in [(3,5),(6,8),(9,11)]:
        i=[j for j in range(len(m)) if a<=m[j]<=b and ok[j].mean()>=.3]; k+=sorted(i,key=lambda j:-ok[j].mean())[:3]
    k=sorted(k); m,X,ok=m[k],X[k],ok[k]
    nd=(X[...,6]-X[...,2])/(X[...,6]+X[...,2]+1e-6); X=np.concatenate([X,nd[...,None]],2)
    for s,(a,b) in enumerate([(3,5),(6,8),(9,11)]):
        sel=(m>=a)&(m<=b)
        if not sel.any(): continue
        Y=np.where(ok[sel][...,None],X[sel],np.nan); S[idx,s*11:(s+1)*11]=np.nanmedian(Y,0); nobs[idx,s]=ok[sel].sum(0)
print('points avec S2',np.isfinite(S).all(1).mean().round(3),'| obs claires par saison (médiane)',np.median(nobs,0))
for z,q in v.groupby('zone'):
    i=q.index.values; med=np.nanmedian(S[i],0); S[i]=np.where(np.isnan(S[i]),med,S[i])
S=np.where(np.isnan(S),np.nanmedian(S,0),S)
def fit_rf(X,y,g,n_=60000,s=0):
    w=wts(y,g); i=np.random.default_rng(100+s).choice(len(y),n_,p=w)
    return RandomForestClassifier(300,max_features='sqrt',min_samples_leaf=2,n_jobs=8,random_state=s).fit(X[i],y[i])
VAR={'AlphaEarth':XV,'Sentinel-2':S,'AlphaEarth + Sentinel-2':np.hstack([XV,S])}
ok=lab.notna().values; R={}
for nm,X in VAR.items():
    T=np.empty(len(v),object); t=time.time()
    for f in range(5):
        tr=(fo!=f)&ok; te=fo==f; y=lab[tr].values.astype(str); g=v.grp[tr].astype(str).values
        pm,cl=pred(fit(X[tr],y,g,n=60000),X[te]); rf=fit_rf(X[tr],y,g); P=(pm+rf.predict_proba(X[te]))/2; T[te]=cl[P.argmax(1)]
    R[nm]=T; print(nm,round(time.time()-t),'s',flush=True)
pd.to_pickle(R,'s2_pred.pkl')
y=lab.values; grp=v.grp.values; G=np.unique(grp); gi={g:np.where((grp==g)&ok)[0] for g in G}
P14=sorted(set(PUR.values()))
def sc(t,idx):
    q=t[idx]==y[idx]; s=pd.Series(q).groupby(y[idx]).mean(); i14=np.isin(y[idx],P14)
    out=[q[i14].mean(),s[s.index.isin(P14)].mean(),s.mean()]
    for c in ('Bouleau','Saule'):
        T=y[idx]==c; Pd=t[idx]==c; out+=[(T&Pd).sum()/max(T.sum(),1),(T&Pd).sum()/max(Pd.sum(),1)]
    return np.array(out)
cols=['accord14','équilibré14','équilibré16','r_Bouleau','p_Bouleau','r_Saule','p_Saule']
rng=np.random.default_rng(0); IDX=[np.concatenate([gi[g] for g in rng.choice(G,len(G))]) for _ in range(1000)]
base_=R['AlphaEarth']; L=[]
for nm,t in R.items():
    v0=sc(t,np.where(ok)[0]); D=np.array([sc(t,i)-sc(base_,i) for i in IDX]); d0=v0-sc(base_,np.where(ok)[0])
    L.append({'variante':nm,**{c:round(x,3) for c,x in zip(cols,v0)},
              **{'Δ '+c:f"{d0[k]:+.3f} [{np.quantile(D[:,k],.025):+.3f};{np.quantile(D[:,k],.975):+.3f}]" for k,c in enumerate(cols[:3])}})
pd.set_option('display.width',250); print(pd.DataFrame(L).to_string(index=False))
print(pd.DataFrame({nm:pd.Series(t[ok]==y[ok]).groupby(y[ok]).mean() for nm,t in R.items()}).round(3).to_string())
print('FIN')
