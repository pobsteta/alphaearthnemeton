import numpy as np,pandas as pd,warnings,time,sys,os; warnings.filterwarnings('ignore')
from sklearn.neural_network import MLPClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import roc_auc_score,average_precision_score
A=[f"A{i:02d}" for i in range(64)]; YR=(2020,2021,2022,2023,2024)
def deq(b): b=b.astype(np.float32); return np.sign(b)*(b/127.5)**2
def load():
    if not os.path.exists('XN.npy'):
        n=pd.read_csv('nat_emb_u.csv',dtype={c:np.float32 for c in A}); v=pd.read_csv('v3pts.csv',dtype={**{c:np.float32 for c in A},'code':str}); N=len(n); XN=[];XV=[]
        for y in YR:
            if y==2022: a,b=n[A].values,v[A].values
            else: e=deq(np.load(f'c_{y}.npy')); a,b=e[:N],e[N:]
            XN.append(a);XV.append(b)
        np.save('XN.npy',np.hstack(XN).astype(np.float32));np.save('XV.npy',np.hstack(XV).astype(np.float32)); n.drop(columns=A).to_csv('Nmeta.csv',index=False); v.drop(columns=A).to_csv('Vmeta.csv',index=False)
    n=pd.read_csv('Nmeta.csv',low_memory=False);v=pd.read_csv('Vmeta.csv',dtype={'code':str},low_memory=False)
    v['grp']=v.zone.map(pd.read_csv('grp.csv',index_col=0).grp); return n,np.load('XN.npy'),v,np.load('XV.npy')
V2={"Pin à crochets ou pin cembro":'Pin à crochets',"Pin laricio ou pin noir":'Pin laricio/noir',"Peupleraie":'Peuplier',"Sapin ou épicéa":'Sapin/épicéa'}
PUR={'01':'Chênes décidus','06':'Chênes sempervirents','09':'Hêtre','10':'Châtaignier','14':'Robinier','19':'Peuplier','51':'Pin maritime','52':'Pin sylvestre','53':'Pin laricio/noir','57':"Pin d'Alep",'58':'Pin à crochets','61':'Sapin/épicéa','62':'Sapin/épicéa','61-62':'Sapin/épicéa','63':'Mélèze','64':'Douglas'}
NEUF={'12':'Bouleau','17':'Frêne','25':'Saule','13':'Aulne'}
MEL={'01-09':'M chêne-hêtre','01-11':'M chêne-charme','49-50':'M feuillus','01-17':'M feuillus','09-61':'M feuillus-conif','50-80-90':'M feuillus-conif','01-06-80':'M feuillus-conif','80-90':'M conifères','90-91':'M conifères','80-81':'M conifères'}
def wts(y,g):
    k=pd.Series(y).astype(str)+'|'+pd.Series(g).astype(str); n=k.map(k.value_counts()).values; u=pd.DataFrame(dict(y=y,k=k)).drop_duplicates().y.value_counts(); w=1/(n*pd.Series(y).map(u).values); return w/w.sum()
def fit(X,y,g,seeds=2,n=80000,h=(128,)):
    w=wts(y,g); M=[]
    for s in range(seeds):
        r=np.random.default_rng(s); i=r.choice(len(y),n,p=w); M.append(make_pipeline(StandardScaler(),MLPClassifier(h,alpha=1e-2,max_iter=12,batch_size=512,random_state=s)).fit(X[i],y[i]))
    return M
def pred(M,X): return sum(m.predict_proba(X) for m in M)/len(M),M[0].classes_
def horszones(n,v):
    k=np.ones(len(n),bool)
    for _,q in v.groupby('zone'): k&=~((n.x>q.x.min()-500)&(n.x<q.x.max()+500)&(n.y>q.y.min()-500)&(n.y<q.y.max()+500)).values
    return k
def folds(v,k=5,seed=1):
    u=np.unique(v.grp); f=dict(zip(u,np.random.default_rng(seed).permutation(np.arange(len(u))%k))); return v.grp.map(f).values
