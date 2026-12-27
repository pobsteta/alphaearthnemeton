# Point 1 : probabilités hors pli (réseaux et forêt aléatoire) pour deux jeux de classes.
# E2 : 14 essences + bouleau, saule ; E6 : + frêne, aulne, charme, cèdre.
# Apprentissage : national v2 hors zones v3 + points v3 purs des autres plis (comme e1.py, réglage C).
from base import *
from sklearn.ensemble import RandomForestClassifier
n,XN,v,XV=load(); k=horszones(n,v)&~n['class'].str.startswith('Autre').values
XN=XN[k]; yN=n['class'][k].replace(V2).values.astype(str); gN=('c'+n.carre[k].astype(str)).values; fo=folds(v)
SIX={'12':'Bouleau','25':'Saule','17':'Frêne','13':'Aulne','11':'Charme','65':'Cèdre'}
S={'E2':{**PUR,'12':'Bouleau','25':'Saule'},'E6':{**PUR,**SIX}}
def fit_rf(X,y,g,n_=80000,s=0):
    w=wts(y,g); i=np.random.default_rng(100+s).choice(len(y),n_,p=w)
    return RandomForestClassifier(300,max_features='sqrt',min_samples_leaf=2,n_jobs=8,random_state=s).fit(X[i],y[i])
for nm in sys.argv[1:]:
    mp=S[nm]; lab=v.code.map(mp); out={}
    for f in range(5):
        t=time.time(); tr=(fo!=f)&lab.notna().values; te=fo==f
        X=np.vstack([XN,XV[tr]]); y=np.r_[yN,lab[tr].values.astype(str)]; g=np.r_[gN,('z'+v.grp[tr].astype(str)).values]
        pm,cl=pred(fit(X,y,g),XV[te]); rf=fit_rf(X,y,g); pr=rf.predict_proba(XV[te]); assert list(rf.classes_)==list(cl)
        if not out: out={'cl':cl,'mlp':np.zeros((len(v),len(cl)),np.float32),'rf':np.zeros((len(v),len(cl)),np.float32)}
        assert list(cl)==list(out['cl']); out['mlp'][te]=pm; out['rf'][te]=pr
        print(nm,'pli',f,round(time.time()-t),'s',flush=True)
    np.savez(f'p1_{nm}.npz',P_mlp=out['mlp'],P_rf=out['rf'],cl=out['cl'].astype(str),fo=fo)
print('FIN',flush=True)
