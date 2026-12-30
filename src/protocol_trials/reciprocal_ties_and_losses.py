"""Reciprocal group with ties as one half, the least evidence, equal need, and wells that leave the record. Invented aquifers.
survivors: pairs of wells still in view. worst: a pair with a lost well counts against the prediction.
Squares are counted only where they hold a well of a pair actually compared (fourth review).
Run: python src/protocol_trials/reciprocal_ties_and_losses.py"""
from multiprocessing import Pool; import numpy as np, reciprocal_groups_model as r, reciprocal_main_cause as c, drought_tests_model as m
LOOKS=(8,13,18,23,28)          # January 1998 to 2018; the made-up record ends in January 2026, so the last look has eight later years
W={'regional trouble is main cause':dict(fast='main'),'same, neighbours unlinked':dict(fast='main_unlinked'),'no link, places alike':{}}
def one(a):
    n,lost,linked,rep=a; g=np.random.default_rng([rep,int(100*lost),linked,len(n)]); w=c.world(g,1000,**W[n]); H=w['H'].round(2); An=w['A']/np.maximum(w['n'],1)[:,None]; need=g.choice(3,1000,p=[.2,.65,.15]); P=[]
    for t in LOOKS:
        e=r.slope(H[:,t-8:t+1]); L=r.slope(H[:,t+1:min(t+10,37)]); own=(e>=-.25)&(w['n']>=3); sick=An@(e<-.25); good=sick<=.25
        # wells that leave: at random, or falling ones in healthy groups and steady ones in mixed groups
        p=np.where(good==(L<np.median(L[own])),2*lost,0) if linked else np.full(1000,lost); gone=g.random(1000)<p; L=np.where(gone,np.nan,L)
        A=np.where(own)[0]; i,j=np.where((abs(e[A][:,None]-e[A][None])<=.05)&(w['div'][A][:,None]==w['div'][A][None])&(need[A][:,None]==need[A][None])&good[A][:,None]&~good[A][None]); i,j=A[i],A[j]; P.append((i,j,(L[i]>L[j])+.5*(L[i]==L[j]),np.isfinite(L[i]+L[j]),np.full(len(i),t)))
    i,j,x,seen,t=map(np.concatenate,zip(*P)); out=[]; enough=min(len(np.unique(i[seen])),len(np.unique(j[seen])))>=20 and len(np.unique(t[seen]))>=3
    for keep in (seen,np.ones(len(i),bool)):
        lo=[]; fewest=99
        for q in range(4):
            s=m.squares(w['xy'],q); K=s.max()+1; fewest=min(fewest,len(np.unique(np.r_[s[i[seen]],s[j[seen]]]))); M=g.multinomial(K,np.full(K,1/K),300); key=s[i[keep]]*K+s[j[keep]]; Z=np.bincount(key,x[keep]*seen[keep],K*K).reshape(K,K); D=np.bincount(key,minlength=K*K).reshape(K,K); d=((M@D)*M).sum(1); lo.append(np.quantile(np.where(d>0,((M@Z)*M).sum(1)/np.where(d>0,d,1),0),.025))
        out+=[(x*seen)[keep].mean(),min(lo)>.5 and enough and fewest>=20]
    return a[:3],out+[1-seen.mean(),len(np.unique(i))]
if __name__=='__main__':
    J=[(n,l,k,rep) for n in W for l,k in ((0.,0),(.03,0),(.1,0),(.03,1),(.1,1)) for rep in range(60)]
    with Pool(2) as p: R=p.map(one,J,4)
    print('world | wells lost, how | pairs lost | healthy wells in healthy groups | survivors: share, supported | worst: share, supported')
    for k in dict.fromkeys(x[0] for x in R):
        v=np.nanmean([x[1] for x in R if x[0]==k],0); print(f"{k[0]} | {k[1]:.0%} {'by how they behave' if k[2] else 'at random'} | {v[4]:.0%} | {v[5]:.0f} | {v[0]:.2f}, {v[1]:.0%} | {v[2]:.2f}, {v[3]:.0%}")
