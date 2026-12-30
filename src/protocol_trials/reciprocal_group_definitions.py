"""Healthy wells in healthy groups against healthy wells in mixed groups. Three definitions of a healthy group, and a graded reading."""
from multiprocessing import Pool; import numpy as np, reciprocal_groups_model as r, reciprocal_spreading_trouble as z, drought_tests_model as m
C=dict(z.C); C['neighbours unrelated']=dict(rho=0.)
DEF=('all','three quarters','half')
def sup(g,xy,a_,b_,x):
    lo=[]
    for q in range(4):
        s=m.squares(xy,q); K=s.max()+1; W=g.multinomial(K,np.full(K,1/K),300); key=s[a_]*K+s[b_]
        Z=np.bincount(key,x,K*K).reshape(K,K); D=np.bincount(key,minlength=K*K).reshape(K,K); d=((W@D)*W).sum(1); lo.append(np.quantile(np.where(d>0,((W@Z)*W).sum(1)/np.where(d>0,d,1),0),.025))
    return min(lo)>.5
def one(a):
    n,kw,rep,N=a; g=np.random.default_rng([rep,N,sum(map(ord,n)),4]); w=z.world(g,N,**kw); H=w['H']; e=r.slope(H[:,:9]); L=r.slope(H[:,9:])
    sick=np.array([np.mean(e[w['A'][i]]<-.25) if w['n'][i]>=3 else np.nan for i in range(N)]); own=(e>=-.25)&np.isfinite(sick); out=[]
    for c in (0.,.25,.5):
        A=np.where(own&(sick<=c))[0]; B=np.where(own&(sick>c))[0]
        i,j=np.where((abs(e[A][:,None]-e[B][None])<=.05)&(w['div'][A][:,None]==w['div'][B][None])); a_,b_=A[i],B[j]; x=(L[a_]>L[b_])*1.
        out+=[len(A),x.mean() if len(x) else np.nan,bool(len(x)) and sup(g,w['xy'],a_,b_,x)]
    # graded: over all pairs of healthy wells alike in themselves, does the one with the smaller share of unhealthy neighbours stay steadier?
    A=np.where(own)[0]; i,j=np.where((abs(e[A][:,None]-e[A][None])<=.05)&(w['div'][A][:,None]==w['div'][A][None])&(sick[A][:,None]<sick[A][None])); a_,b_=A[i],A[j]; x=(L[a_]>L[b_])*1.
    return n,N,out+[len(A),x.mean(),sup(g,w['xy'],a_,b_,x)]
if __name__=='__main__':
    J=[(n,k,rep,N) for n,k in C.items() for N in (600,1000) for rep in range(100)]
    with Pool(2) as p: R=p.map(one,J,4)
    print('world, N | for each of all / three quarters / half healthy: healthy-group wells, share, supported | graded: wells, share, supported')
    for n in C:
        for N in (600,1000): print(f'{n:26s}{N:5d}',np.round(np.nanmean(np.array([x[2] for x in R if x[:2]==(n,N)],float),0),2))
