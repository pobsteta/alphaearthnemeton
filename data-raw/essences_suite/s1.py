from base import *
v=load()[2]; D=v.code.map({**PUR,**NEUF,**MEL}); pur=v.code.map(PUR); neuf=v.code.map(NEUF); mel=v.code.map(MEL); ok=D.notna().values
r14=[]; 
for nm in sys.argv[1:]:
    Z=np.load(f'e1_{nm}.npz'); P,cl=Z['P'],Z['cl']; t=cl[P.argmax(1)]; m=pur.notna().values; q=(t==pur.values)
    b=pd.Series(q[m]).groupby(pur[m].values).mean(); im=np.char.startswith(cl.astype(str),'M ')
    print(f"\n{nm}: purs14 accord {q[m].mean():.3f} équilibré {b.mean():.3f} | tout {(t==D.values)[ok].mean():.3f}")
    # essence pure la plus probable, mélanges masqués
    if im.any(): P2=P*~im; t2=cl[P2.argmax(1)]; q2=t2==pur.values; print(f"   mélanges masqués : purs14 accord {q2[m].mean():.3f} équilibré {pd.Series(q2[m]).groupby(pur[m].values).mean().mean():.3f}")
    o=[]
    for c in list(dict.fromkeys(NEUF.values()))+list(dict.fromkeys(MEL.values()))+['Chênes décidus','Hêtre','Pin sylvestre','Pin laricio/noir','Robinier','Peuplier']:
        if c in cl: T=(D==c).values[ok];Q=(t==c)[ok]; o.append(f"{c} r{(T&Q).sum()/T.sum():.2f} p{(T&Q).sum()/max(Q.sum(),1):.2f} iou{(T&Q).sum()/(T|Q).sum():.2f}")
    print('  ',' | '.join(o))
    s=P[:,im].sum(1) if im.any() else 1-P.max(1); mm=mel.notna().values; print('   détection mélange AUC',round(roc_auc_score(mm[ok],s[ok]),3), 'moyenne/polygone', end=' ')
    G=pd.DataFrame(dict(p=v.poly[ok],s=s[ok],m=mm[ok])).groupby('p').agg(s=('s','mean'),m=('m','first'),n=('s','size')); G=G[G.n>=10]; print(round(roc_auc_score(G.m,G.s),3))
    if im.any(): Q=im[P.argmax(1)][ok]; T=mm[ok]; print(f"   mélange dit mélange {Q[T].mean():.2f} ; pur dit mélange {Q[~T].mean():.2f}")
