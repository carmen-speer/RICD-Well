"""Early warning read at several dates: healthy wells in healthy or mixed groups at each date, judged on the years after it."""
from multiprocessing import Pool; import numpy as np, reciprocal_groups_model as r, reciprocal_spreading_trouble as z, drought_tests_model as m
ORIG={'one look':[8],'five looks':[8,13,18,23,28]}     # January indices: 1998, 2003, 2008, 2013, 2018
def world(g,N,fast=False,**kw):
    if not fast: return z.world(g,N,**kw)
    if fast in('main','main_unlinked','main_part'): return main(g,N,fast)
    # trouble strikes a locality at any time in the record and reaches the rest within six years
    NY=36; w=z.world(g,N); cap=float(fast=='local' or 0)
    nc=N//8; cl=np.arange(N)//8; s0=g.integers(-6,60,nc)[cl]+g.integers(0,7,N); size=g.uniform(.5,1.2,nc)[cl]
    if fast=='unlinked': s0=g.integers(-6,60,N)+g.integers(0,7,N); size=g.uniform(.5,1.2,N)
    drop=np.cumsum((np.arange(NY)[None]>=s0[:,None])*size[:,None],1); w['H'][:,1:]-=drop; return w
def main(g,N,fast):
    NY=36; nc=N//8; cl=np.arange(N)//8; w=z.world(g,N); H=np.zeros((N,NY+1))
    p=m.P[:,m.YRS>=1990][:,:NY]; sd=(1-p/m.MEAN[:,None])[w['div']]
    E=g.uniform(.2,1.5,N); Q=E*g.uniform(.7,1.05,N)
    if fast=='main_part': k=g.random(N)<.3; Q[k]=E[k]*g.uniform(1.3,2.,k.sum())     # three in ten wells sink for reasons of their own
    start=g.integers(-6,45,nc)[cl]+g.integers(0,11,N); size=g.uniform(.5,1.2,nc)[cl]
    if fast=='main_unlinked': start=g.integers(-6,45,N)+g.integers(0,11,N); size=g.uniform(.5,1.2,N)
    u=.5*(.5**.5*g.standard_normal((nc,NY))[cl]+.5**.5*g.standard_normal((N,NY)))
    f=E[:,None]*(1-.5*sd)+u-(Q[:,None]+(np.arange(NY)[None]>=start[:,None])*size[:,None])*np.exp(g.uniform(-.5,1.5,N)[:,None]*sd+.1*g.standard_normal((N,NY)))
    H[:,1:]=np.cumsum(f,1); w['H']=H+.2*g.standard_normal(H.shape); return w
C={'regional trouble is main cause':dict(fast='main'),'regional, plus 3 in 10 own':dict(fast='main_part'),'same, neighbours unlinked':dict(fast='main_unlinked')}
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
            v=np.nanmean(np.array([x[2] for x in R if x[:2]==(n,N)],float),0); print(f'{n:32s}{N:5d} ',' '.join(f'{q:7.2f}' for q in v))
