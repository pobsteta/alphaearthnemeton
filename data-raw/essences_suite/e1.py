from base import *
n,XN,v,XV=load(); k=horszones(n,v)&~n['class'].str.startswith('Autre').values; XN=XN[k]; yN=n['class'][k].replace(V2).values; gN=('c'+n.carre[k].astype(str)).values; fo=folds(v)
S={'A':({},False),'B':(PUR,True),'C':({**PUR,**NEUF},True),'D':({**PUR,**NEUF,**MEL},True)}
R={}
for nm,(mp,use) in S.items():
    lab=v.code.map(mp) if mp else pd.Series(np.nan,index=v.index,dtype=object); P=None; t=time.time()
    for f in (range(5) if use else [0]):
        if use:
            tr=(fo!=f)&lab.notna().values; X=np.vstack([XN,XV[tr]]); y=np.r_[yN,lab[tr].values.astype(str)].astype(str); g=np.r_[gN,('z'+v.grp[tr].astype(str)).values]; te=fo==f
        else: X,y,g,te=XN,yN.astype(str),gN,np.ones(len(v),bool)
        p,c=pred(fit(X,y,g),XV[te])
        if P is None: cl=c;P=np.zeros((len(v),len(cl)),np.float32)
        assert list(c)==list(cl); P[te]=p
    np.savez(f'e1_{nm}.npz',P=P,cl=cl.astype(str)); print(nm,len(cl),round(time.time()-t),flush=True)
