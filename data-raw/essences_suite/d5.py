# Apprentissage sur les cinq départements BD Forêt v3, contrôle sur les 67 zones de test.
# A : national v2 seul (14 essences) ; B : + départements, 14 essences + bouleau, saule ;
# C : + départements, 21 essences (frêne, aulne, charme, cèdre, arbousier en plus).
# D : comme C, sans frêne, charme ni saule (exclues= du lanceur), 18 essences.
# Aucun point d'apprentissage à moins de 10 km d'une zone de test (même règle pour A, B, C).
# Dmeta.csv et XD.f32 : export des tables embeddings_v3_<année>.rds de reference_bdforet_v3.R.
from base import *
from sklearn.ensemble import RandomForestClassifier
from scipy.spatial import cKDTree
n,XN,v,XV=load(); d=pd.read_csv('Dmeta.csv',dtype={'code_v3':str}); XD=np.fromfile('XD.f32',np.float32).reshape(-1,320); assert len(d)==len(XD)
T=cKDTree(v[['x','y']].values); loin=lambda q:T.query(q[['x','y']].values,distance_upper_bound=1e4)[0]>1e4
kn=loin(n)&~n['class'].str.startswith('Autre').values; kd=loin(d)
print('national',kn.sum(),'départements',kd.sum(),'sur',len(d),'carrés',d.carre[kd].nunique(),flush=True)
yn=n['class'].replace(V2).values.astype(str); yd=d['class'].replace(V2).values.astype(str)
RARE=['Frêne','Aulne','Charme','Cèdre','Arbousier']
te=np.where(v.code.isin([*PUR,'12','25','17','13','11','65','40']).values)[0]; Q=XV[te]
for nm in sys.argv[1:]:
    t=time.time(); s=np.zeros(len(d),bool) if nm=='A' else kd&~np.isin(yd,{'B':RARE,'D':['Frêne','Charme','Saule']}.get(nm,[]))
    X=np.vstack([XN[kn],XD[s]]); y=np.r_[yn[kn],yd[s]]; g=np.r_[('c'+n.carre[kn].astype(str)).values,d.carre[s].values.astype(str)]
    pm,cl=pred(fit(X,y,g),Q); i=np.random.default_rng(100).choice(len(y),80000,p=wts(y,g))
    rf=RandomForestClassifier(300,max_features='sqrt',min_samples_leaf=2,n_jobs=6,random_state=0).fit(X[i],y[i]); assert list(rf.classes_)==list(cl)
    np.savez(f'd5_{nm}.npz',P=(pm+rf.predict_proba(Q))/2,cl=cl.astype(str),te=te); print(nm,len(y),'points',len(cl),'classes',round(time.time()-t),'s',flush=True)
print('FIN',flush=True)
