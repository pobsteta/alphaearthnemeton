# Scores de d5.py sur les 67 zones, avec les a priori de zone (alpha 0,25) et de code V2 du pixel
# (appris sur les départements, alpha 0,5). Intervalles : bootstrap sur les 62 groupes, différences appariées.
from base import *
from scipy.spatial import cKDTree
v=pd.read_csv('Vmeta.csv',dtype={'code':str},low_memory=False); v['grp']=v.zone.map(pd.read_csv('grp.csv',index_col=0).grp)
d=pd.read_csv('Dmeta.csv',dtype={'code_v3':str}); d['class']=d['class'].replace(V2)
d=d[cKDTree(v[['x','y']].values).query(d[['x','y']].values)[0]>1e4]
NOM={**PUR,'12':'Bouleau','25':'Saule','17':'Frêne','13':'Aulne','11':'Charme','65':'Cèdre','40':'Arbousier'}
V2C={'FF1G01-01':'Chênes décidus','FF1-09-09':'Hêtre','FF1G06-06':'Chênes sempervirents','FF1-10-10':'Châtaignier','FF1-14-14':'Robinier','FP':'Peuplier','FF2-51-51':'Pin maritime','FF2-52-52':'Pin sylvestre','FF2G53-53':'Pin laricio/noir','FF2-57-57':"Pin d'Alep",'FF2G58-58':'Pin à crochets','FF2G61-61':'Sapin/épicéa','FF2-63-63':'Mélèze','FF2-64-64':'Douglas'}
P14=sorted(set(PUR.values())); R={}
for nm in 'ABCD':
    Z=np.load(f'd5_{nm}.npz'); cl=list(Z['cl']); te=Z['te']; K=len(cl); q=v.iloc[te].reset_index(drop=True); y=q.code.map(NOM).values
    zp=np.ones((len(q),K)); i14=[cl.index(c) for c in P14]; nv=[j for j in range(K) if j not in i14]
    for z,w in v.groupby('zone'):
        a=w.v2code.map(V2C).value_counts().reindex(P14).fillna(0).values; a=a/max(a.sum(),1); f=(.99*a+.01/14)**.25; r=np.ones(K); r[i14]=f; r[nv]=np.exp(np.log(f).mean()); zp[(q.zone==z).values]=r
    e=d[d['class'].isin(cl)&d.code_v2.notna()]; C=pd.crosstab(e.code_v2,e['class']).reindex(columns=cl,fill_value=0); pc=np.maximum(C.sum(0).values/C.values.sum(),1e-3)
    W=pd.DataFrame(((C.values+20*pc)/(C.values.sum(1,keepdims=True)+20)/pc)**.5,index=C.index); W.loc[:,C.sum(0).values==0]=1.
    pp=W.reindex(q.v2code.values).fillna(1.).values
    for s,m in {'':1,'+z':zp,'+zp':zp*pp}.items(): R[nm+s]=np.array(cl)[(Z['P']*m).argmax(1)]
g=q.grp.values; m14=np.isin(y,P14); P16=P14+['Bouleau','Saule']
# Comptes par groupe et par essence : le bootstrap ne refait que des sommes.
CL=np.unique(y); G,gi=np.unique(g,return_inverse=True); yi=np.searchsorted(CL,y); H=(len(G),len(CL))
tab=lambda w:np.bincount(gi*H[1]+yi,weights=w,minlength=H[0]*H[1]).reshape(H)
N=tab(np.ones(len(y))); OK={k:tab((t==y).astype(float)) for k,t in R.items()}; c14=np.isin(CL,P14); c16=np.isin(CL,P16)
def sc(k,w):
    n,o=w@N,w@OK[k]; r=np.where(n>0,o/np.maximum(n,1),np.nan)
    return np.stack([o[...,c14].sum(-1)/n[...,c14].sum(-1),np.nanmean(r[...,c14],-1),np.nanmean(r[...,c16],-1),o.sum(-1)/n.sum(-1)],-1)
S=pd.DataFrame({k:sc(k,np.ones(len(G))) for k in R},index=['accord14','équil14','équil16','accord_tout']).T
print(S.round(3).to_string())
BW=np.random.default_rng(0).multinomial(len(G),np.ones(len(G))/len(G),1000).astype(float); B={k:sc(k,BW) for k in R}
for a,b in (('B','A'),('B+zp','A+z'),('C+zp','A+z'),('C+zp','B+zp'),('D+zp','C+zp'),('D+zp','A+z'),('B+zp','B+z')):
    D=B[a]-B[b]; lo,hi=np.nanquantile(D,[.025,.975],axis=0); print(a,'-',b,*(f"{c} {S.loc[a,c]-S.loc[b,c]:+.3f} [{l:+.3f};{h:+.3f}]" for c,l,h in zip(S.columns,lo,hi)),sep=' | ')
L=[]
for c in P14+['Bouleau','Saule','Frêne','Aulne','Charme','Cèdre','Arbousier']:
    T=y==c; r=dict(essence=c,points=T.sum(),groupes=len(np.unique(g[T])))
    for k in ('A+z','B+zp','C+zp','D+zp'):
        p=R[k]==c; r[k]=f"{100*(T&p).sum()/max(T.sum(),1):.0f}/{100*(T&p).sum()/max(p.sum(),1):.0f}"
    L.append(r)
print('rappel/précision (%), sur tous les points purs des 21 essences\n'+pd.DataFrame(L).to_string(index=False))
for c in ['Frêne','Aulne','Charme','Bouleau']: print(c,'dit (C+zp) :',(pd.Series(R['C+zp'][y==c]).value_counts(normalize=True).head(4)*100).round().to_dict())
