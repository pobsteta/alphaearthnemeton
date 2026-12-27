import re,sys
exec(open('ev3.py').read().split("if __name__")[0])
Z=np.load('v3_my.npz'); cl=list(Z['cl']); norm=lambda s:s.replace("'",'').replace('.','').replace(' ','').replace('X','')
w=W.values[:,[[norm(c) for c in cols].index(norm(k)) for k in cl]]; names=np.array([C[k] for k in cl])
P=Z['concat_RFpMLP']*w; P/=P.sum(1,keepdims=True); p['top']=names[P.argmax(1)]; p['conf']=P.max(1); srt=np.argsort(-P,1); p['t2']=names[srt[:,1]]; p['ent']=-(P*np.log(P+1e-9)).sum(1)
con=np.isin(names,['Douglas','Mélèze','Pin à crochets',"Pin d'Alep",'Pin laricio/noir','Pin maritime','Pin sylvestre','Sapin/épicéa']); p['pcon']=P[:,con].sum(1); pins=np.isin(names,['Pin à crochets',"Pin d'Alep",'Pin laricio/noir','Pin maritime','Pin sylvestre']); p['ppin']=P[:,pins].sum(1)
pur=p.ref.notna(); print('confiance pur/mél',p[pur].conf.mean(),p[~pur].conf.mean())
from sklearn.metrics import roc_auc_score
print('AUC pixel pur vs non pur (1-conf)',roc_auc_score(~pur,1-p.conf))
M={'01-09':('Chênes décidus','Hêtre'),'09-61':('Hêtre','Sapin/épicéa'),'01-06':('Chênes décidus','Chênes sempervirents')}
for k,(a,b) in M.items():
    q=p[p.code==k]; ia,ib=list(names).index(a),list(names).index(b); pp=P[q.index]; g=pd.DataFrame(dict(z=q.poly.values,a=(q.top==a).values,b=(q.top==b).values)).groupby('z').mean(); nn=q.groupby('poly').size(); G=g[nn>=10]
    print(k,'pts',len(q),'zones',q.zone.nunique(),f"top1 {a} {(q.top==a).mean():.2f} {b} {(q.top==b).mean():.2f} | les 2 dans top2 {np.mean([set((t,u))=={a,b} for t,u in zip(q.top,q.t2)]):.2f} | proba {pp[:,ia].mean():.2f}/{pp[:,ib].mean():.2f} | polygones>=10pts {len(G)} avec les 2 >=15% {((G.a>=.15)&(G.b>=.15)).mean():.2f}")
    print('   témoin : même critère dans les polygones purs',{s:round(((lambda h:((h.a>=.15)&(h.b>=.15)).mean())(pd.DataFrame(dict(z=r.poly.values,a=(r.top==a).values,b=(r.top==b).values)).groupby('z').mean()[r.groupby('poly').size()>=10])),2) for s,r in ((s,p[p.ref==s]) for s in(a,b))})
for k,l in p[~pur].groupby('code'):
    print(k,len(l),l.zone.nunique(),'conif%',round((l.pcon>.5).mean(),2),'pcon',round(l.pcon.mean(),2),'pin',round(l.ppin.mean(),2),'conf',round(l.conf.mean(),2),l.top.value_counts(normalize=True).head(4).round(2).to_dict())
print(p.groupby('tff').agg(n=('x','size'),pcon=('pcon','mean'),maj=('pcon',lambda s:(s>.5).mean())).round(2))
G=p.groupby('poly').agg(pur=('ref',lambda s:s.notna().iloc[0]),n=('x','size'),conf=('conf','mean'),pc=('pcon','mean'),tff=('tff','first'),part=('top',lambda s:s.value_counts(normalize=True).iloc[0])); H=G[G.n>=10]; print('polygones>=10',len(H),'AUC part',roc_auc_score(~H.pur,1-H.part),'AUC conf',roc_auc_score(~H.pur,1-H.conf))
