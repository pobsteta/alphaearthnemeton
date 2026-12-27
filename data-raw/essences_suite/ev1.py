# Point 1 : évaluation des probabilités hors pli de p1.py.
# Modèles : réseaux, forêt aléatoire, moyenne des deux.
# A priori : (z) fréquence locale v2 de la zone, comme aef_species_prior() (alpha 0.25) ;
#            (p) code v2 du pixel : rapport P(classe | code v2) / P(classe) appris sur les points v3
#                des plis d'apprentissage ; donne un a priori aussi aux essences absentes de la v2.
# Poids des nouvelles essences : facteur choisi sur les 4 autres plis (validation imbriquée).
# Intervalles : bootstrap sur les 62 groupes (1000 tirages), différences appariées.
from base import *
import json
nm=sys.argv[1]; Z=np.load(f'p1_{nm}.npz'); cl=Z['cl']; fo=Z['fo']; K=len(cl)
v=load()[2]
SIX={'12':'Bouleau','25':'Saule','17':'Frêne','13':'Aulne','11':'Charme','65':'Cèdre'}
mp={**PUR,**SIX}; lab=v.code.map(mp); keep=lab.notna().values & np.isin(lab.fillna('').values,cl)
NEW=[c for c in cl if c in SIX.values()]; P14=[c for c in cl if c not in NEW]
yi=np.full(len(v),-1); yi[keep]=pd.Series(lab[keep]).map({c:i for i,c in enumerate(cl)}).values
grp=v.grp.values
V2C={'FF1G01-01':'Chênes décidus','FF1-09-09':'Hêtre','FF1G06-06':'Chênes sempervirents','FF1-10-10':'Châtaignier','FF1-14-14':'Robinier','FP':'Peuplier',
     'FF2-51-51':'Pin maritime','FF2-52-52':'Pin sylvestre','FF2G53-53':'Pin laricio/noir','FF2-57-57':"Pin d'Alep",'FF2G58-58':'Pin à crochets',
     'FF2G61-61':'Sapin/épicéa','FF2-63-63':'Mélèze','FF2-64-64':'Douglas'}
# (z) a priori de zone : part des points de la zone par classe v2 pure, lissée, puissance 0.25 ; nouvelles classes neutres
v2cl=v.v2code.map(V2C)
Zp=np.ones((len(v),K),np.float32)
for z,q in v.groupby('zone'):
    s=q.v2code.map(V2C).value_counts(); a=np.array([s.get(c,0) for c in P14],float); a=a/max(a.sum(),1); a=.99*a+.01/len(P14); f=a**.25
    row=np.ones(K); row[[list(cl).index(c) for c in P14]]=f; row[[list(cl).index(c) for c in NEW]]=np.exp(np.log(f).mean())
    Zp[q.index]=row
# (p) a priori pixel : rapport P(c|code)/P(c) appris sur les plis d'apprentissage
code=v.v2code.fillna('NA').values
def pix_prior(f,alpha=.5,m=20):
    tr=(fo!=f)&keep; C=pd.crosstab(code[tr],yi[tr]).reindex(columns=range(K),fill_value=0); pc=np.maximum(C.sum(0).values/C.values.sum(),1e-3)
    R=(C.values+m*pc)/(C.values.sum(1,keepdims=True)+m)/pc; R=pd.DataFrame(R,index=C.index)
    o=np.ones((len(v),K),np.float32); te=fo==f; known=np.isin(code[te],R.index)
    idx=np.where(te)[0]; o[idx[known]]=np.nan_to_num(R.loc[code[te][known]].values,nan=1.)**alpha
    return o
PP={a:np.zeros((len(v),K),np.float32) for a in (.5,1.)}
for f in range(5):
    for a in PP: te=fo==f; PP[a][te]=pix_prior(f,a)[te]
def norm(Q): return Q/Q.sum(1,keepdims=True)
def metrics(Q,m=None):
    m=keep if m is None else m&keep; t=Q.argmax(1); y=yi; ok=(t==y)
    r={}; i14=np.isin(y,[list(cl).index(c) for c in P14])&m
    r['accord14']=ok[i14].mean(); r['equil14']=np.mean([ok[(y==list(cl).index(c))&m].mean() for c in P14 if ((y==list(cl).index(c))&m).any()])
    r['equil_tout']=np.mean([ok[(y==j)&m].mean() for j in range(K) if ((y==j)&m).any()])
    for c in NEW+['Pin laricio/noir']:
        j=list(cl).index(c); T=(y==j)&m; Pd=(t==j)&m; r[f'r_{c}']=(T&Pd).sum()/max(T.sum(),1); r[f'p_{c}']=(T&Pd).sum()/max(Pd.sum(),1)
        r[f'pL_{c}']=(T&Pd).sum()/max(((t==j)&(m|~keep)).sum(),1)
        r[f'f1_{c}']=2*r[f'r_{c}']*r[f'p_{c}']/max(r[f'r_{c}']+r[f'p_{c}'],1e-9)
    return r
def tune_new(Q):
    """facteur sur les nouvelles classes, choisi sur les 4 autres plis (max de l'équilibré tout + F1 moyen des nouvelles)"""
    grid=[.15,.25,.35,.5,.7,1.]; out=np.zeros_like(Q); ch=[]
    jn=[list(cl).index(c) for c in NEW]
    for f in range(5):
        best=None
        for g in grid:
            W=np.ones(K); W[jn]=g; R=metrics(norm(Q*W),fo!=f); s=R['equil_tout']+np.mean([R[f'f1_{c}'] for c in NEW])
            if best is None or s>best[0]: best=(s,g)
        W=np.ones(K); W[jn]=best[1]; out[fo==f]=norm(Q*W)[fo==f]; ch.append(best[1])
    return out,ch
M={'mlp':Z['P_mlp'],'rf':Z['P_rf'],'mlp+rf':(Z['P_mlp']+Z['P_rf'])/2}
cfg={}
for mn,P in M.items():
    cfg[mn]=P
    cfg[mn+' z']=norm(P*Zp)
    for a in PP: cfg[f'{mn} p{a}']=norm(P*PP[a]); cfg[f'{mn} z+p{a}']=norm(P*Zp*PP[a])
choix={}
for k in [k for k in list(cfg) if k.startswith('mlp+rf')]:
    cfg[k+' w'],choix[k+' w']=tune_new(cfg[k])
res={k:metrics(Q) for k,Q in cfg.items()}
T=pd.DataFrame(res).T; pd.set_option('display.width',250); pd.set_option('display.max_columns',50)
print(T[['accord14','equil14','equil_tout']+[c for c in T.columns if c.startswith(('r_','p_','pL_'))]].round(3).to_string())
print('facteurs choisis',choix)
# bootstrap sur groupes
ref='mlp'; best=sys.argv[2] if len(sys.argv)>2 else None
G=np.unique(grp); rng=np.random.default_rng(0); B=1000; gi={g:np.where(grp==g)[0] for g in G}
cols=['accord14','equil14','equil_tout']+[f'r_{c}' for c in NEW+['Pin laricio/noir']]+[f'p_{c}' for c in NEW]
show=[ref,'mlp+rf','mlp+rf z','mlp+rf z+p0.5','mlp+rf z+p1.0','mlp+rf z+p0.5 w','mlp+rf z+p1.0 w']
bs={k:[] for k in show}
for b in range(B):
    s=rng.choice(G,len(G)); idx=np.concatenate([gi[g] for g in s]); w=np.bincount(idx,minlength=len(v))>0
    # pondération par répétition : on duplique via indices
    for k in show:
        Q=cfg[k][idx]; y=yi[idx]; kk=keep[idx]; t=Q.argmax(1); ok=t==y; r={}
        i14=np.isin(y,[list(cl).index(c) for c in P14])&kk; r['accord14']=ok[i14].mean()
        r['equil14']=np.mean([ok[(y==list(cl).index(c))&kk].mean() for c in P14 if ((y==list(cl).index(c))&kk).any()])
        r['equil_tout']=np.mean([ok[(y==j)&kk].mean() for j in range(K) if ((y==j)&kk).any()])
        for c in NEW+['Pin laricio/noir']:
            j=list(cl).index(c); TT=(y==j)&kk; Pd=(t==j)&kk; r[f'r_{c}']=(TT&Pd).sum()/max(TT.sum(),1); r[f'p_{c}']=(TT&Pd).sum()/max(Pd.sum(),1)
        bs[k].append(r)
print('\nIntervalles à 95 % (bootstrap sur groupes) : valeur [bas ; haut]')
L=[]
for k in show:
    D=pd.DataFrame(bs[k]); row={c:f"{res[k][c]:.3f} [{D[c].quantile(.025):.3f};{D[c].quantile(.975):.3f}]" for c in cols}; row['cfg']=k; L.append(row)
print(pd.DataFrame(L).set_index('cfg')[cols].to_string())
print('\nDifférences appariées avec', ref)
L=[]
for k in show[1:]:
    D=pd.DataFrame(bs[k])-pd.DataFrame(bs[ref]); row={c:f"{res[k][c]-res[ref][c]:+.3f} [{D[c].quantile(.025):+.3f};{D[c].quantile(.975):+.3f}]" for c in ['accord14','equil14','equil_tout']}; row['cfg']=k; L.append(row)
print(pd.DataFrame(L).set_index('cfg').to_string())
np.savez(f'ev1_{nm}.npz',**{k.replace(' ','_'):cfg[k] for k in show},cl=cl)
