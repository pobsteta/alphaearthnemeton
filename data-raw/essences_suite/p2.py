# Point 2 : proportions d'essences par polygone, à partir des probabilités par pixel (hors pli).
# Pas de proportions de référence : on contrôle la cohérence avec la règle de la BD Forêt
# (peuplement pur = une essence couvre au moins 75 %) et avec la composition des polygones mélangés v3.
# Deux estimateurs : part des pixels où l'essence est la plus probable (vote) ; moyenne des probabilités.
from base import *
from sklearn.metrics import roc_auc_score
v=pd.read_csv('Vmeta.csv',dtype={'code':str},low_memory=False)
Z=np.load('ev1_E2.npz'); cl=list(Z['cl']); P=Z['mlp+rf_z+p0.5']; K=len(cl)
v['top']=np.array(cl)[P.argmax(1)]
NOM={**PUR,'12':'Bouleau','25':'Saule'}
MEL2={'01-09':('Chênes décidus','Hêtre'),'09-61':('Hêtre','Sapin/épicéa'),'01-06':('Chênes décidus','Chênes sempervirents'),
      '61-62':None}   # 61-62 : sapin + épicéa, une seule classe du modèle -> compté comme pur
MIN=10
g=v.groupby('poly'); n=g.size(); ok=n[n>=MIN].index
vote=pd.crosstab(v.poly,v.top,normalize='index').reindex(columns=cl,fill_value=0).loc[ok]
moy=pd.DataFrame(P,columns=cl).groupby(v.poly.values).mean().loc[ok]
meta=g.agg(code=('code','first'),zone=('zone','first'),grp=('grp','first') if 'grp' in v else ('zone','first'),n=('x','size')).loc[ok]
meta['grp']=meta.zone.map(pd.read_csv('grp.csv',index_col=0).grp)
pur=meta.code.map(NOM); meta['pur']=pur.notna()
print('polygones >=',MIN,'points :',len(meta),'dont purs (essence du modèle)',meta.pur.sum())
L=[]
for nmE,E in (('vote',vote),('moyenne des probabilités',moy)):
    r={'estimateur':nmE}
    q=meta[meta.pur]; s=np.array([E.loc[p,c] for p,c in zip(q.index,pur[meta.pur])])
    r['purs : part estimée de l\'essence (médiane)']=round(np.median(s),3); r['purs : part >= 75 %']=round((s>=.75).mean(),3)
    r['purs : essence en tête']=round(np.mean([E.loc[p].idxmax()==c for p,c in zip(q.index,pur[meta.pur])]),3)
    top=E.max(1); m=meta.code.isin(MEL)|meta.code.isin(['49-50'])
    r['mélanges : part de tête >= 75 %']=round((top[m]>=.75).mean(),3)
    r['AUC pur/mélange (1 - part de tête)']=round(roc_auc_score(~meta.pur[meta.pur|m],1-top[meta.pur|m]),3)
    for k,(a,b) in [(k,x) for k,x in MEL2.items() if x]:
        q=meta[meta.code==k]
        if len(q): sa=E.loc[q.index,a]; sb=E.loc[q.index,b]; r[f'{k} ({len(q)} pol.) : les 2 essences >= 10 %']=round(((sa>=.1)&(sb>=.1)).mean(),3); r[f'{k} : part cumulée des 2']=round((sa+sb).median(),3)
    L.append(r)
T=pd.DataFrame(L).set_index('estimateur').T; pd.set_option('display.width',200); print(T.to_string())
# témoins : la même règle « les 2 essences >= 10 % » appliquée aux polygones purs de chacune
for k,(a,b) in [(k,x) for k,x in MEL2.items() if x]:
    for c in (a,b):
        q=meta[meta.pur&(pur==c)]; print(f'  témoin {k} sur purs {c} ({len(q)} pol.) :', round(((vote.loc[q.index,a]>=.1)&(vote.loc[q.index,b]>=.1)).mean(),3))
# calibration : part estimée moyenne par essence sur l'ensemble des points v3 purs, contre la part vraie
y=v.code.map(NOM); m=y.notna().values
vrai=y[m].value_counts(normalize=True); est_v=v.top[m].value_counts(normalize=True); est_p=pd.Series(P[m].mean(0),index=cl)
C=pd.DataFrame({'vraie':vrai,'vote':est_v,'moy. proba':est_p}).fillna(0).round(3).sort_values('vraie',ascending=False); print('\nParts sur les points purs (toutes zones) :'); print(C.to_string())
print('écart absolu moyen  vote',round((C.vote-C.vraie).abs().mean(),4),' moy. proba',round((C['moy. proba']-C.vraie).abs().mean(),4))
# par zone : erreur de composition (somme des écarts absolus / 2 = part mal attribuée), points purs
Lz=[]
for z,q in v[m].groupby('zone'):
    if len(q)<200: continue
    tv=q.code.map(NOM).value_counts(normalize=True); ev=q.top.value_counts(normalize=True); ep=pd.Series(P[q.index].mean(0),index=cl)
    Lz.append(dict(zone=z,n=len(q),vote=(tv.reindex(cl,fill_value=0)-ev.reindex(cl,fill_value=0)).abs().sum()/2,proba=(tv.reindex(cl,fill_value=0)-ep).abs().sum()/2))
Lz=pd.DataFrame(Lz); print('\nPart de surface mal attribuée par zone (points purs, zones >= 200 points,',len(Lz),'zones) : médiane vote',round(Lz.vote.median(),3),'| proba',round(Lz.proba.median(),3),'| 90e centile vote',round(Lz.vote.quantile(.9),3))
vote.to_csv('p2_parts_vote.csv'); meta.to_csv('p2_polygones.csv')
