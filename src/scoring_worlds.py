"""Made-up places with whole histories, for src/scoring.py: sites, water rights, dated copies, droughts. No Kansas record."""
import numpy as np
from calibration import ACRES
from scoring import Place
def place(seed,sites=250,first=1990,last=2026,truth="balance",gaps=.01,copies=True,size=(150,200),windfall=.3,bad_floor=.05):
    """truth 'balance': the level answers to pumping less inflow. 'unrelated': it wanders by itself and pumping says nothing,
    so that the tracker has no advantage to show. windfall: share of sites with extra inflow for some years, then none."""
    g=np.random.default_rng([seed,77]); N=last-first+1; T=N-1; xy=g.uniform(0,1,(sites,2))*size; div=(xy[:,0]//50).astype(int); dist=np.where(xy[:,1]>190,-1,(xy[:,1]//40).astype(int)); R=2.
    m=g.integers(4,9,sites); right=np.arange(m.sum()); owner=np.repeat(np.arange(sites),m); P=xy[owner]+g.uniform(-1.2,1.2,(len(owner),2)); year=np.arange(first,last)
    dry=[(d,y,y+n-1) for d in range(3) for y,n in ((2002,2),(2011,2),(2022,1))]; short=np.zeros((3,T))
    for d,a,b in dry: short[d,(year>=a)&(year<=b)]=1
    S=np.clip(.15+.03*g.standard_normal(sites),.06,.28); inflow=g.uniform(.05,.25,sites); total=g.lognormal(np.log(.32),.35,sites)
    step=g.integers(6,T-6,sites); kind=g.choice(4,sites,p=[.6,.15,.15,.1]); f=np.ones((sites,T)); col=np.arange(T)
    for i in range(sites):
        if kind[i]==1: f[i,col>=step[i]]=.6
        if kind[i]==2: f[i,col>=step[i]]=1.5
    wet=np.zeros((sites,T)); w=g.random(sites)<windfall; a=g.integers(4,T-8,sites)
    for i in np.flatnonzero(w): wet[i,a[i]:a[i]+7]=g.uniform(.6,1.)*total[i]
    weather=g.standard_normal((3,T)); q=total[:,None]*f*np.exp(.25*short[div]+.08*g.standard_normal((sites,T))); e=inflow[:,None]*(1-.6*short[div])+wet+.03*weather[div]
    dh=(e-q)/S[:,None] if truth=="balance" else -1.1+1.6*g.standard_normal((sites,T))+np.cumsum(.25*g.standard_normal((sites,T)),1)
    h0=g.uniform(45,110,sites); h=np.maximum(h0[:,None]+np.c_[np.zeros(sites),np.cumsum(dh,1)],2.)+.1*g.standard_normal((sites,N)); h[g.random(h.shape)<gaps]=np.nan
    # What a block pumps, seen through the rights of every site inside it: split its use among its own rights.
    share=g.dirichlet(np.ones(1)*2,len(owner)).ravel(); size_=g.lognormal(0,.6,len(owner)); size_/=np.bincount(owner,size_)[owner]
    Q=(q*np.pi*R*R*ACRES)[owner]*size_[:,None]; true=Q.copy(); force=np.ones(Q.shape,bool); Q[g.random(Q.shape)<gaps/2]=np.nan
    old=[]
    if copies:
        for y in (2018,2021,2024):
            c=Q.copy(); wrong=(np.random.default_rng([seed,5]).random(Q.shape)<.1)&(year[None]>=y-3); c=np.where(wrong,c*np.exp(np.random.default_rng([seed,6]).normal(0,.12,Q.shape)),c); c[:,year>=y]=np.nan; old.append((y,c))
    floor=np.where(g.random(sites)<.2,22.,30.); since=np.full(sites,1994); lost=g.random(sites)<bad_floor; floor[lost]=np.nan; since[lost]=-1; bed=g.uniform(2000,2600,sites)
    return Place(name=np.array([f"site {i}" for i in range(sites)]),xy=xy,division=div,district=dist,first=first,level=h+bed[:,None],bed=bed,floor=floor,since=since,q=Q,force=force,
        points=dict(right=right,xy=P,share=np.ones((len(right),T))),radius=R,s_mean=np.repeat(np.clip(S+.02*g.standard_normal(sites),.05,.3)[:,None],N,1),s_error=np.full((sites,N),.02),droughts=tuple(dry),range_miles=10.,side=24.,copies=tuple(old))
