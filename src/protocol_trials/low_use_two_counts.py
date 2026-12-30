"""H4 with two counts (ruled December 30): places with sustained low use, and single rights that pumped nothing.
Made-up blocks of six rights. Officials act, or do not, on rights without use; a farm that changed its crop keeps its right properly.
Run: python src/protocol_trials/low_use_two_counts.py"""
import sys; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np, secondary_rules as s
R,NY=6,36
def world(g,B,mix,act,lost_reports=0.):
    """mix: share of blocks that stop, fail to a trickle, change to a crop at 15% of the water, or go on. act: yearly chance that officials end a right once five years without use are complete."""
    kind=g.choice(4,B,p=mix); q=g.dirichlet(np.ones(R)*2,B)[:,:,None]*np.exp(.1*g.standard_normal((B,1,NY))+.25*g.standard_normal((B,R,NY))); y=np.arange(NY); t0=g.integers(11,16,B)
    for b in range(B):
        if kind[b]==0: q[b][y[None]>=t0[b]+g.integers(0,3,(R,1))]=0
        if kind[b]==1:                                   # half the rights stop, the rest trickle on
            f=np.clip(1-(y-t0[b])*.25,.08,1); q[b]*=f; q[b,:R//2][:,y>=t0[b]+3]=0
        if kind[b]==2: q[b][:,y>=t0[b]]*=.15             # still running, on purpose, with every right in use
        if kind[b]==3 and g.random()<.4: q[b,0,t0[b]:]=0  # one right idle on a farm that goes on
    square=g.integers(0,max(B//4,1),B); pull=g.standard_normal(B)[square]; from math import erf
    chance=np.array([.5*(1+erf(z/2**.5)) for z in (.3**.5*pull[:,None]+.7**.5*g.standard_normal((B,R))).ravel()]).reshape(B,R)
    first=s.no_use(q.reshape(-1,NY)).reshape(B,R); ends=np.full((B,R),999)
    if act>0: wait=np.floor(np.log(np.maximum(chance,1e-9))/np.log(1-act)).astype(int); ends=np.where(first>=0,first+5+wait,999)
    seen=q.copy()
    if lost_reports: seen[g.random(q.shape)<lost_reports]=np.nan
    return kind,seen,ends,square
def read(kind,q,ends,square):
    Q=q.sum(1); f,l=s.low_use(Q); stay=s.still_low(Q,f,l); use=stay==1; b=np.flatnonzero(use)
    x=np.array([(ends[i]>f[i]+9).mean()>=.5 for i in b],float); z=s.no_use(q.reshape(-1,NY)); later=np.array([i>=0 and i+10<=NY and (q.reshape(-1,NY)[k,i+5:i+10]==0).all() for k,i in enumerate(z)])
    k=np.flatnonzero(later); r=(ends.ravel()[k]>z[k]+9).astype(float); sq=np.repeat(square,R)[k]
    g=lambda x,u:(*s.share_interval(x,u)[1:],len(np.unique(u)),len(x)) if len(x) else (0.,1.,0,0)
    return x.mean() if len(x) else np.nan,r.mean() if len(r) else np.nan,g(x,square[b]),g(r,sq),len(b),len(k),(f>=0).sum()-len(b),np.mean(kind[b]==2) if len(b) else 0
if __name__=="__main__":
    ran=dict(stop=(.25,.15,.0,.6),crops=(.05,.05,.40,.5),mixed=(.15,.1,.15,.6)); ACT=(("nobody acts",0.),("1 in 10 a year",.1),("1 in 4 a year",.25),("half a year by year",.5))
    print("blocks | what lies behind low use | officials | places: share active, rights: share active | places alone would say: supported | H4: supported, counts against, not yet known, described | low-use places, idle rights, running farms among the places")
    for B in (120,300):
        for m,mix in ran.items():
            for a,act in ACT:
                T=[]
                for rep in range(120):
                    v=read(*world(np.random.default_rng([rep,B,int(100*act),len(m)]),B,mix,act)); h=s.h4_verdict(v[2],v[3]); T.append([v[0],v[1],s.share_verdict(*v[2])=="supported"]+[h==k for k in ("supported","counts against","not yet known","described")]+[v[4],v[5],v[7]])
                t=np.nanmean(T,0); print(f"{B} | {m} | {a} | {t[0]:.2f} {t[1]:.2f} | {t[2]:.0%} | "+", ".join(f"{x:.0%}" for x in t[3:7])+f" | {t[7]:.0f}, {t[8]:.0f}, {t[9]:.0%}")
