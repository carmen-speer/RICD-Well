"""Reciprocal comparison group on made-up wells under the real rainfall record. No real level or pumping is read."""
import sys,json; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import numpy as np, drought_tests_model as m
from multiprocessing import Pool
NY=36; YRS=np.arange(1990,2026)              # Januaries 1990..2026 -> 37 levels, 36 flows
def world(g,N,k=0.,rho=.3,tau=.5,sigma=.2,reach=10.):
    """k: share of the gap that opens between a site and its neighbours that flows across each year.
    rho: likeness of neighbouring sites in inflow and pumping."""
    p=m.P[:,m.YRS>=1990][:,:NY]; sd=1-p/m.MEAN[:,None]
    div=np.arange(N)*5//N; cl=np.arange(N)//8; nc=cl.max()+1; w=60*N/1000
    xy=np.c_[(div[::8][:nc]+g.random(nc))[cl]*w+g.uniform(-5,5,N),100*g.random(nc)[cl]+g.uniform(-5,5,N)]
    U=lambda a,b:a+(b-a)*m.cdf(rho**.5*g.standard_normal(nc)[cl]+(1-rho)**.5*g.standard_normal(N))
    E=U(.2,1.5); Q=np.minimum(4,E*U(.7,3.)); r=g.uniform(-.5,1.5,N); s=sd[div]
    u=tau*(.5**.5*g.standard_normal((nc,NY))[cl]+.5**.5*g.standard_normal((N,NY)))
    f=E[:,None]*(1-.5*s)+u-Q[:,None]*np.exp(r[:,None]*s+.1*g.standard_normal((N,NY)))
    d=np.hypot(*(xy[:,None]-xy[None]).transpose(2,0,1)); A=(d<=reach)&(d>0); n=A.sum(1); Aw=A/np.maximum(n,1)[:,None]
    h=np.zeros((N,NY+1))
    for t in range(NY): h[:,t+1]=h[:,t]+f[:,t]+k*(Aw@h[:,t]-h[:,t])*(n>0)
    return dict(H=h+sigma*g.standard_normal(h.shape),A=A,n=n,xy=xy,div=div,Q=Q)
def slope(H):
    T=H.shape[1]; i,j=np.triu_indices(T,1); return np.median((H[:,j]-H[:,i])/(j-i),1)
def one(a):
    name,kw,N,rep,cut,wid=a; g=np.random.default_rng([rep,N,sum(map(ord,name))])
    w=world(g,N,**kw); early=slope(w['H'][:,:9]); late=slope(w['H'][:,9:])   # Jan 1990-1998; Jan 1999-2026
    ok=w['n']>=3; nb=np.array([np.median(early[w['A'][i]]) if ok[i] else np.nan for i in range(N)])
    own=early>=-cut; mem=ok&own&(nb>=-cut); lone=ok&own&(nb<-cut); rest=ok&~mem; stay=late>=-cut
    def pairs(x,y,v,width=.1):
        i,j=np.where((np.abs(early[x][:,None]-early[y][None])<=width)&(w['div'][x][:,None]==w['div'][y][None]))
        a_,b_=x[i],y[j]; return a_,b_,(v[a_]>v[b_])+.5*(v[a_]==v[b_])
    M,L=np.where(mem)[0],np.where(lone)[0]; a_,b_,v=pairs(M,L,late,wid)
    out=dict(world=name,N=N,cut=cut,wid=wid,um=len(np.unique(a_)),ul=len(np.unique(b_)),mem=len(M),lone=len(L),stay_mem=stay[M].mean() if len(M) else np.nan,stay_lone=stay[L].mean() if len(L) else np.nan,
             stay_rest=stay[rest].mean(),est=v.mean() if len(v) else np.nan)
    lo=[];hi=[];lod=[]
    for q in range(4):
        sq=m.squares(w['xy'],q); n=sq.max()+1; W=g.multinomial(n,np.full(n,1/n),300)
        if len(v):
            key=sq[a_]*n+sq[b_]; Nn=np.bincount(key,v,n*n).reshape(n,n); C=np.bincount(key,minlength=n*n).reshape(n,n)
            den=((W@C)*W).sum(1); r=((W@Nn)*W).sum(1)/np.where(den>0,den,1); lo.append(np.quantile(np.where(den>0,r,0),.025)); hi.append(np.quantile(np.where(den>0,r,1),.975))
        c=lambda z:W@np.bincount(sq,z.astype(float),n)
        dd=c(mem&stay)/np.maximum(c(mem),1)-c(rest&stay)/np.maximum(c(rest),1); lod.append(np.quantile(dd,.025))
    out.update(sup_pairs=bool(lo and min(lo)>.5),con_pairs=bool(hi and max(hi)<.5),sup_design=bool(min(lod)>0),width=max(hi)-min(lo) if lo else np.nan)
    return out
CELLS={'neighbours pull (weak)':dict(k=.03),'neighbours pull (strong)':dict(k=.1),'neighbours do not matter':dict(k=0.,rho=0.),
       'no pull, places alike':dict(k=0.,rho=.3),'no pull, places very alike':dict(k=0.,rho=.6)}
if __name__=='__main__':
    R=int(sys.argv[1]); C=[(N,.25,w) for N in (300,600,1000) for w in (.05,.1)]+[(1000,.35,.05)]
    J=[(n,k,N,r,c,w) for n,k in CELLS.items() for N,c,w in C for r in range(R)]
    with Pool(2) as p: res=p.map(one,J,4)
    json.dump(res,open('recip.json','w'))
    print('world | N cut width | usable members, lone | share | supported: pairs, design | contrary')
    for n in CELLS:
        for N,c,w in C:
            x=[r for r in res if (r['world'],r['N'],r['cut'],r['wid'])==(n,N,c,w)]; f=lambda k:np.nanmean([float(r[k]) for r in x])
            print(f"{n:28s} {N:5d} {c:.2f} {w:.2f} | {f('um'):4.0f} {f('ul'):4.0f} | {f('est'):.2f} | {f('sup_pairs'):.3f} {f('sup_design'):.2f} | {f('con_pairs'):.3f}")
    print('by usable members (all sizes, cut .25, width .05): supported')
    for n in CELLS:
        t=[]
        for lo,hi in ((0,20),(20,30),(30,45),(45,70),(70,200)):
            x=[r['sup_pairs'] for r in res if r['world']==n and r['cut']==.25 and r['wid']==.05 and lo<=min(r['um'],r['ul'])<hi]; t.append(f"{np.mean(x) if x else np.nan:.2f} ({len(x)})")
        print(f"{n:28s}",' '.join(t))
