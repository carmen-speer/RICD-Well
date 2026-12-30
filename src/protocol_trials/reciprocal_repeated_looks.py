"""Early warning read at several dates: healthy wells in healthy or mixed groups at each date, judged on the years after it."""
from multiprocessing import Pool; import numpy as np, reciprocal_groups_model as r, reciprocal_spreading_trouble as z, drought_tests_model as m
ORIG={'one look':[8],'five looks':[8,13,18,23,28]}     # January indices: 1998, 2003, 2008, 2013, 2018
def world(g,N,fast=False,**kw):
    if not fast: return z.world(g,N,**kw)
    # trouble strikes a locality at any time in the record and reaches the rest within six years
    NY=36; w=z.world(g,N); nc=N//8; cl=np.arange(N)//8; s0=g.integers(-6,60,nc)[cl]+g.integers(0,7,N); size=g.uniform(.5,1.2,nc)[cl]
    if fast=='unlinked': s0=g.integers(-6,60,N)+g.integers(0,7,N); size=g.uniform(.5,1.2,N)
    drop=np.cumsum((np.arange(NY)[None]>=s0[:,None])*size[:,None],1); w['H'][:,1:]-=drop; return w
C={'trouble spreads, slow':dict(spread='local'),'trouble spreads, fast':dict(fast='local'),'fast trouble, unlinked':dict(fast='unlinked',rho=0.),'same trouble, unlinked':dict(spread='apart',rho=0.),'water moves':dict(k=.05),'neither, places alike':{},'neither, very alike':dict(rho=.6),'neighbours unrelated':dict(rho=0.)}
def one(a):
    n,kw,rep,N=a; g=np.random.default_rng([rep,N,sum(map(ord,n)),5]); kw=dict(kw)
    if kw.get('fast')=='unlinked': kw.pop('rho')
    w=world(g,N,**kw); H=w['H']; An=w['A']/np.maximum(w['n'],1)[:,None]; out=[]
    grids=[]
    for q in range(4):
        s=m.squares(w['xy'],q); K=s.max()+1; grids.append((s,K,g.multinomial(K,np.full(K,1/K),300)))
    for looks in ORIG.values():
        aa,bb,xx=[],[],[]
        for t in looks:
            e=r.slope(H[:,t-8:t+1]); L=r.slope(H[:,t+1:min(t+10,37)]); own=(e>=-.25)&(w['n']>=3); sick=An@(e<-.25)
            A=np.where(own)[0]; i,j=np.where((abs(e[A][:,None]-e[A][None])<=.05)&(w['div'][A][:,None]==w['div'][A][None])&(sick[A][:,None]<=.25)&(sick[A][None]>.25))
            aa.append(A[i]); bb.append(A[j]); xx.append((L[A[i]]>L[A[j]])*1.)
        a_,b_,x=map(np.concatenate,(aa,bb,xx)); lo=[];hi=[]
        for s,K,W in grids:
            key=s[a_]*K+s[b_]; Z=np.bincount(key,x,K*K).reshape(K,K); D=np.bincount(key,minlength=K*K).reshape(K,K); d=((W@D)*W).sum(1); v=((W@Z)*W).sum(1)/np.where(d>0,d,1)
            lo.append(np.quantile(np.where(d>0,v,0),.025)); hi.append(np.quantile(np.where(d>0,v,1),.975))
        out+=[len(np.unique(a_)),x.mean() if len(x) else np.nan,min(lo)>.5,max(hi)<.5]
    return n,N,out
if __name__=='__main__':
    J=[(n,k,rep,N) for n,k in C.items() for N in (600,1000) for rep in range(100)]
    with Pool(2) as p: R=p.map(one,J,4)
    print('world, N | one look: wells, share, yes, opposite | five looks: wells, share, yes, opposite')
    for n in C:
        for N in (600,1000):
            v=np.nanmean(np.array([x[2] for x in R if x[:2]==(n,N)],float),0); print(f'{n:26s}{N:5d} ',' '.join(f'{q:7.2f}' for q in v))
