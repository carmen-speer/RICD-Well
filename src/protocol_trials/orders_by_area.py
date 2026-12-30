"""H7 on made-up areas under the real rainfall record: did pumping and the gap shrink more under enforced limits?
Unit: the area. Each area with an order is set against every area without one of its own division and dates (placebo ranks)."""
import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import numpy as np, drought_tests_model as m
P=m.P[:,m.YRS>=1990]; S=1-P/m.MEAN[:,None]; NY=36
def panel(g,nA,B,drift_sd,div):
    s=S[div]; q=np.ones((nA,B,NY)); r=g.uniform(.2,1.2,(nA,B,1))
    walk=np.cumsum(drift_sd*g.standard_normal((nA,1,NY)),2)                 # crops, prices, habits move a whole area together
    return np.exp(r*s[:,None]+walk+.12*g.standard_normal((nA,B,NY)))
def effect(logq,start,k=5):
    a=max(0,start-8); b=min(NY,start+k); return logq[...,start:b].mean(-1)-logq[...,a:start].mean(-1)
def trial(g,kind,nE,nP,nC=40,B=12,sd=.03):
    div=g.integers(0,3,nE+nP+nC); start=g.choice([23,28,31],nE+nP); q=panel(g,nE+nP+nC,B,sd,div)
    eff={'enforced works':(.75,1.),'both work':(.75,.75),'neither works':(1.,1.)}[kind]
    for i in range(nE+nP): q[i,:,start[i]:]*=eff[0] if i<nE else eff[1]
    L=np.log(q.mean(1)); d=[];pl=[]
    for i in range(nE+nP):
        c=np.where(div[nE+nP:]==div[i])[0]+nE+nP
        if len(c)<5: return None
        e=effect(L[c],start[i]); d.append(effect(L[i],start[i])-e.mean()); pl.append((e-e.mean())*np.sqrt((len(c)+1)/max(len(c)-1,1)))
    d=np.array(d); draw=lambda ix:np.mean([g.choice(pl[i],4000) for i in ix],0) if len(ix) else np.zeros(4000)
    E,Pp=np.arange(nE),np.arange(nE,nE+nP); a=d[E].mean(); pa=(draw(E)<=a).mean()
    out=[pa<.025]
    if nP: 
        diff=a-d[Pp].mean(); pd=(draw(E)-draw(Pp)<=diff).mean(); out.append(pd<.025)
    else: out.append(np.nan)
    return out
print('areas enforced, paper-only | worlds: shrinks against areas without order, shrinks more than paper-only')
for sd in (.03,.06):
    for nE,nP in ((1,0),(2,0),(4,0),(3,1),(4,3),(8,8)):
        t=[]
        for k in ('enforced works','both work','neither works'):
            R=[trial(np.random.default_rng([r,nE,nP,int(sd*100)]),k,nE,nP,sd=sd) for r in range(400)]; R=np.array([x for x in R if x],float); t.append(f'{np.nanmean(R[:,0]):.2f} {R[:,1].mean():.2f}')
        print(f'yearly drift {sd}',nE,nP,' | '.join(t))
