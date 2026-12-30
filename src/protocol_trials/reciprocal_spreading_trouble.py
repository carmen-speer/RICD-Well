"""Third world: regional trouble that reaches neighbouring wells at different times, with no water moving between them.
Is the steadier-together prediction supported, and does each site's own pumping tell it from water moving?"""
from multiprocessing import Pool; import numpy as np, reciprocal_groups_model as r, drought_tests_model as m
def world(g,N,k=0.,rho=.3,spread='none',tau=.5,sigma=.2):
    NY=36; p=m.P[:,m.YRS>=1990][:,:NY]; sd=1-p/m.MEAN[:,None]; div=np.arange(N)*5//N; cl=np.arange(N)//8; nc=cl.max()+1; w=60*N/1000
    xy=np.c_[(div[::8][:nc]+g.random(nc))[cl]*w+g.uniform(-5,5,N),100*g.random(nc)[cl]+g.uniform(-5,5,N)]
    U=lambda a,b:a+(b-a)*m.cdf(rho**.5*g.standard_normal(nc)[cl]+(1-rho)**.5*g.standard_normal(N))
    E=U(.2,1.5); Q=np.minimum(4,E*U(.7,2.)); s=sd[div]; y=np.arange(NY)[None]
    # trouble strikes 60% of localities from a year between -4 and 20 and reaches each site after a further 0 to 12 years
    start=(g.integers(-4,20,nc))[cl]+g.integers(0,13,N); hit=(g.random(nc)<.6)[cl]; size=g.uniform(.5,1.2,nc)[cl]
    if spread=='apart': start=g.integers(-4,32,N); hit=g.random(N)<.6; size=g.uniform(.5,1.2,N)   # same trouble, no link between neighbours
    on=(hit[:,None]&(y>=start[:,None]))*size[:,None]*(spread!='none')
    u=tau*(.5**.5*g.standard_normal((nc,NY))[cl]+.5**.5*g.standard_normal((N,NY)))
    pump=(Q[:,None]+on)*np.exp(g.uniform(-.5,1.5,N)[:,None]*s+.1*g.standard_normal((N,NY))); f=E[:,None]*(1-.5*s)+u-pump
    d=np.hypot(*(xy[:,None]-xy[None]).transpose(2,0,1)); A=(d<=10)&(d>0); n=A.sum(1); Aw=A/np.maximum(n,1)[:,None]; h=np.zeros((N,NY+1))
    for t in range(NY): h[:,t+1]=h[:,t]+f[:,t]+k*(Aw@h[:,t]-h[:,t])*(n>0)
    return dict(H=h+sigma*g.standard_normal(h.shape),A=A,n=n,xy=xy,div=div,pump=pump)
C={'trouble spreads locally':dict(spread='local'),'same trouble, unlinked':dict(spread='apart',rho=0.),'water moves':dict(k=.05),'both':dict(k=.05,spread='local'),'neither, places alike':{}}
def one(a):
    n,kw,rep,N=a; g=np.random.default_rng([rep,N,sum(map(ord,n))]); w=world(g,N,**kw); H=w['H']; e=r.slope(H[:,:9]); L=r.slope(H[:,9:])
    rise=np.log(w['pump'][:,9:].mean(1)/w['pump'][:,:8].mean(1)); ok=w['n']>=3; nb=np.array([np.median(e[w['A'][i]]) if ok[i] else np.nan for i in range(N)])
    A=np.where(ok&(e>=-.25)&(nb>=-.25))[0]; B=np.where(ok&(e>=-.25)&(nb<-.25))[0]
    base=(abs(e[A][:,None]-e[B][None])<=.05)&(w['div'][A][:,None]==w['div'][B][None]); out=[]
    for v,ok2 in ((L,base),(-rise,base),(L,base&(abs(rise[A][:,None]-rise[B][None])<=.1))):
        i,j=np.where(ok2); a_,b_=A[i],B[j]; x=(v[a_]>v[b_]).astype(float); lo=[]
        for q in range(4):
            s=m.squares(w['xy'],q); K=s.max()+1; W=g.multinomial(K,np.full(K,1/K),300); key=s[a_]*K+s[b_]
            Z=np.bincount(key,x,K*K).reshape(K,K); D=np.bincount(key,minlength=K*K).reshape(K,K); d=((W@D)*W).sum(1); lo.append(np.quantile(np.where(d>0,((W@Z)*W).sum(1)/np.where(d>0,d,1),0),.025))
        out+=[x.mean() if len(x) else np.nan,min(lo)>.5]
    return n,N,out+[len(A),len(B)]
if __name__=='__main__':
    J=[(n,k,rep,N) for n,k in C.items() for N in (1000,2000) for rep in range(100)]
    with Pool(2) as p: R=p.map(one,J,4)
    print('world, N | steadier: share, supported | own pumping rose less: share, supported | steadier at equal pumping change: share, supported | members, lone')
    for n in C:
        for N in (1000,2000): print(f'{n:26s}{N:5d}',np.round(np.nanmean([x[2] for x in R if x[:2]==(n,N)],0),2))
