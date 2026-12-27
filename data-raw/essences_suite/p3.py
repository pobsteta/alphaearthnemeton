# Point 3 : nettoyage des étiquettes v2 par les sauts d'embeddings 2020 -> 2024.
# Score d'un point national : max sur les 4 paires d'années consécutives de (1 - cos) centré-réduit
# (médiane, écart absolu médian), comme aef_disturbances(). Retrait si z > 5 ou z > 3 ;
# témoin : retrait au hasard du même nombre de points que z > 5.
# Test : points v3 purs, 14 essences. Réglage A : national seul ; B : + points v3 purs des autres plis
# (mêmes plis que le point 1). Modèle : réseaux (2) + forêt aléatoire, moyenne.
from base import *
from sklearn.ensemble import RandomForestClassifier
n,XN,v,XV=load(); k=horszones(n,v)&~n['class'].str.startswith('Autre').values
z=np.load('zsaut_nat.npy')[k]; XN=XN[k]; yN=n['class'][k].replace(V2).values.astype(str); gN=('c'+n.carre[k].astype(str)).values; fo=folds(v)
rng=np.random.default_rng(7); alea=np.ones(len(yN),bool); alea[rng.choice(len(yN),int((z>5).sum()),replace=False)]=False
VAR={'tout':np.ones(len(yN),bool),'z>5 retirés':z<=5,'z>3 retirés':z<=3,'hasard (témoin)':alea}
lab=v.code.map(PUR)
def fit_rf(X,y,g,n_=80000,s=0):
    w=wts(y,g); i=np.random.default_rng(100+s).choice(len(y),n_,p=w)
    return RandomForestClassifier(300,max_features='sqrt',min_samples_leaf=2,n_jobs=8,random_state=s).fit(X[i],y[i])
def both(X,y,g,Xt):
    pm,cl=pred(fit(X,y,g),Xt); rf=fit_rf(X,y,g); assert list(rf.classes_)==list(cl); return (pm+rf.predict_proba(Xt))/2,cl
R={}
for vn,m in VAR.items():
    print(vn,'points gardés',m.sum(),flush=True)
    t=time.time(); P,cl=both(XN[m],yN[m],gN[m],XV); R[('A',vn)]=cl[P.argmax(1)]; print(' A',round(time.time()-t),flush=True)
    T=np.empty(len(v),object)
    for f in range(5):
        tr=(fo!=f)&lab.notna().values; te=fo==f
        X=np.vstack([XN[m],XV[tr]]); y=np.r_[yN[m],lab[tr].values.astype(str)]; g=np.r_[gN[m],('z'+v.grp[tr].astype(str)).values]
        P,cl=both(X,y,g,XV[te]); T[te]=cl[P.argmax(1)]
    R[('B',vn)]=T; print(' B',round(time.time()-t),flush=True)
pd.to_pickle(R,'p3_pred.pkl')
ok=lab.notna().values; y=lab.values; grp=v.grp.values; G=np.unique(grp); gi={g:np.where((grp==g)&ok)[0] for g in G}
def sc(t,idx): q=t[idx]==y[idx]; s=pd.Series(q).groupby(y[idx]).mean(); return q.mean(),s.mean()
rng=np.random.default_rng(0); BS=[rng.choice(G,len(G)) for _ in range(1000)]; IDX=[np.concatenate([gi[g] for g in s]) for s in BS]
L=[]
for (st,vn),t in R.items():
    a,b=sc(t,np.where(ok)[0]); ref=R[(st,'tout')]
    d=np.array([np.subtract(sc(t,i),sc(ref,i)) for i in IDX])
    L.append(dict(réglage=st,variante=vn,accord=round(a,3),équilibré=round(b,3),
                  d_accord=f"{a-sc(ref,np.where(ok)[0])[0]:+.3f} [{np.quantile(d[:,0],.025):+.3f};{np.quantile(d[:,0],.975):+.3f}]",
                  d_équilibré=f"{b-sc(ref,np.where(ok)[0])[1]:+.3f} [{np.quantile(d[:,1],.025):+.3f};{np.quantile(d[:,1],.975):+.3f}]"))
pd.set_option('display.width',250); print(pd.DataFrame(L).to_string(index=False))
# rappel par essence, réglage B
print(pd.DataFrame({vn:pd.Series(R[('B',vn)][ok]==y[ok]).groupby(y[ok]).mean() for vn in VAR}).round(3).to_string())
print('FIN')
