"""The climate run: renewal that follows rainfall, and five years to come taken from the rainfall record. A secondary run beside the verdict
(design, ruling 4, option B); the headline is untouched. Tried on made-up places only.

  rain index x     a division's rainfall for a calendar year, in standard deviations from its mean of 1901 to 1997,
                   the last year that the first forecast may know, so that no later rain moves the scale on which an earlier year is read
  renewal          change of level = a + b x - pumping / S + noise, with the S of the headline. b is held toward zero by a prior of
                   WIDTH feet a year for each standard deviation, so that a short record cannot invent an answer to rain
  pumping          log pumping moves by c x; c from the changes from one year to the next, held toward zero likewise
  projection       pumping at its weather-free mean of the last five years. Each draw takes one real run of five years from the record,
                   any that ended before the forecast year, and both flows answer to it
Versions, all on the same draws: `climate` as above; `average years`, the same fit with five ordinary years ahead; `rain alone`, a rival that
knows the rain and the levels and neither the pumping, nor whether it was reported, nor the yield, so that a gain from the rain is not taken for a gain from the balance."""
from __future__ import annotations
import numpy as np
import scoring as X
from find_droughts import load
from well_model import HORIZON, TAU_GRID, covariance_tools, project, ledger, flag_summary

WIDTH=.5; PULL=1.; STEP=.5; YARDSTICK=(1901,1997); VERSIONS=("climate","average years","rain alone")

def index(by_year):
    """Rainfall as the index. The years of the yardstick must all be there, with a figure; a later year without one stays without one."""
    base=np.array([by_year.get(y,np.nan) for y in range(YARDSTICK[0],YARDSTICK[1]+1)],float)
    if not np.isfinite(base).all() or base.std(ddof=1)<=0: raise ValueError(f"no scale for the rain: a year from {YARDSTICK[0]} to {YARDSTICK[1]} has no figure, or all are alike")
    return {y:(v-base.mean())/base.std(ddof=1) for y,v in by_year.items()}

def kansas():
    """{division code: {year: rain index}}"""
    return {int(k[0]):index(v) for k,v in load().items()}

def covariance(idx,sigma,tau):
    """Inverse covariance of the yearly changes for each tau, and its log determinant. sigma: one error, or one for each January of the record."""
    v=np.broadcast_to(np.asarray(sigma,float)**2,(idx[-1]+2,)) if np.ndim(sigma)==0 else np.asarray(sigma,float)**2; n=len(idx); D=np.diag(v[idx]+v[idx+1]); a=np.flatnonzero(np.diff(idx)==1); D[a,a+1]=D[a+1,a]=-v[idx[a+1]]
    V=D[None]+np.asarray(tau)[:,None,None]**2*np.eye(n); return np.linalg.inv(V),np.linalg.slogdet(V)[1]

def fit(h,q,x,sigma,S,u,z,width=WIDTH,minimum=X.LEAST):
    """Draws of a and b (sites by draws) given the yields S. x: sites by years. u: one uniform a draw, z: two normals a draw. Missing years are left out at their own place in time."""
    dh=np.diff(h,axis=1); good=np.isfinite(dh)&np.isfinite(q)&np.isfinite(x)&(q>=0); B,K=S.shape; a=np.full((B,K),np.nan); b=a.copy(); known={}
    for i in range(B):
        k=np.flatnonzero(good[i])
        if len(k)<minimum: continue
        key=(tuple(k),sigma if np.ndim(sigma)==0 else None)
        if key[1] is None or key not in known: known[key]=covariance(k,sigma if np.ndim(sigma)==0 else sigma[i],TAU_GRID)
        P,ld=known[key]; M=np.stack([np.ones(len(k)),x[i,k]]); MP=np.einsum("ai,tij->taj",M,P); L=np.einsum("tai,bi->tab",MP,M)+np.diag([0,1/width**2]); C=np.linalg.inv(L); Y=dh[i,k][:,None]+q[i,k][:,None]/S[i]                # years by draws
        m=np.einsum("tab,tbk->tak",C,np.einsum("taj,jk->tak",MP,Y)); fitq=np.einsum("jk,tjl,lk->tk",Y,P,Y,optimize=True)-np.einsum("tak,tab,tbk->tk",m,L,m); lw=-.5*(fitq+(ld+np.linalg.slogdet(L)[1])[:,None]); p=np.exp(lw-lw.max(0)); p/=p.sum(0)
        t=np.minimum((np.cumsum(p,0)<u[i]).sum(0),len(TAU_GRID)-1); r=np.linalg.cholesky(C)[t]; e=np.einsum("kab,bk->ak",r,z[i]); d=np.arange(K); a[i]=m[t,0,d]+e[0]; b[i]=m[t,1,d]+e[1]
    return a,b

def answer(q,x):
    """c for each site: how the logarithm of pumping moves with the rain, from changes between neighbouring years; a change beyond STEP counts as STEP, since a cut for good is no weather."""
    with np.errstate(divide="ignore",invalid="ignore"): l=np.diff(np.where(q>0,np.log(q),np.nan),axis=1)
    dx=np.diff(x,axis=1); k=np.isfinite(l)&np.isfinite(dx); l=np.clip(np.where(k,l,0),-STEP,STEP); dx=np.where(k,dx,0); return (l*dx).sum(1)/((dx**2).sum(1)+PULL)

def stretches(rain,t,draws,g):
    """One real run of five years for each draw, whole and ended before year t. A year without a figure breaks a run as a missing one does. None where the record holds none: the run then has no answer there."""
    rain={v:r for v,r in rain.items() if np.isfinite(r)}; y=np.array(sorted(v for v in rain if v<t)); starts=np.array([v for v in y if all(v+j in rain and v+j<t for j in range(HORIZON))],int)
    if not len(starts): return None
    s=starts[g.integers(0,len(starts),draws)]; return np.array([[rain[v+j] for j in range(HORIZON)] for v in s])

def warn(h,q,S,x,ahead,sigma,floor,u,z,bridged):
    """Warnings and the chance of a collapse for the three versions at one cutoff. ahead: sites by draws by five years. bridged: levels with single gaps closed, for the ledger."""
    a,b=fit(h,q,x,sigma,S,u,z); c=answer(q,x); R=(bridged[:,None,:]-np.asarray(floor)[:,None,None])*S[:,:,None]; E=S[:,:,None]*(a[:,:,None]+b[:,:,None]*x[:,None,:]); W=np.broadcast_to(q[:,None,:],E.shape); book=ledger(R,W,E)
    with np.errstate(invalid="ignore"): free=q*np.exp(-c[:,None]*x)
    last=free[:,-HORIZON:]; n=np.isfinite(last).sum(1); base=np.where(n>=3,np.nansum(last,1)/np.maximum(n,1),np.nan); out={}
    for name,f in (("climate",ahead),("average years",np.zeros_like(ahead))):
        d=base[:,None,None]*np.exp(c[:,None,None]*f)-S[:,:,None]*(a[:,:,None]+b[:,:,None]*f); v=project(R,book,d); out[name]=(v["flag"],v["probability"])
    a,b=fit(h,np.zeros(q.shape),x,sigma,np.ones(S.shape),u,z); way=bridged[:,-1,None,None]+np.cumsum(a[:,:,None]+b[:,:,None]*ahead,2); known=np.isfinite(way).all(2)&np.isfinite(floor)[:,None]
    v=flag_summary((way<=np.asarray(floor)[:,None,None]).any(2)|(bridged[:,-1]<=floor)[:,None],known); out["rain alone"]=(v["flag"],v["probability"]); return out

def forecasts(p,rain,draws=X.DRAWS,with_R4=False):
    """The headline's forecasts, the tracker's own chance of a collapse, and the three versions on the same site-years. rain: {division: {year: index}}."""
    fit_,track=X.fit,X.tracker; now={}; got=[]
    def watch_fit(h,q,sigma,random,**k): now.update(h=h,sigma=sigma); return fit_(h,q,sigma,random,**k)
    def watch(h,q,S,E,**k):
        r=track(h,q,S,E,**k); got.append((now["h"],now["sigma"],h,q,S,r["tracker"]["probability"])); return r
    X.fit,X.tracker=watch_fit,watch
    try: f=X.forecasts(p,draws,with_R4=with_R4)
    finally: X.fit,X.tracker=fit_,track
    new={n:(np.full(f["y"].shape,np.nan),np.full(f["y"].shape,np.nan)) for n in ("tracker",)+VERSIONS}
    for j,(h,sigma,bridged,q,S,chance) in enumerate(got):
        t=int(f["years"][j]); k=np.flatnonzero(f["open"][:,j]); years=range(p.first,t); new["tracker"][0][:,j]=f["flag"][0,:,j]; new["tracker"][1][k,j]=chance[k]
        if not len(k): continue
        runs={d:stretches(rain.get(d,{}),t,draws,X.stream("climate",d,t)) for d in set(p.division[k])}; k=k[[runs[p.division[i]] is not None for i in k]]
        if not len(k): continue
        x=np.array([[rain[p.division[i]].get(y,np.nan) for y in years] for i in k]); u=np.stack([X.stream(p.name[i],t,"climate").random(draws) for i in k]); z=np.stack([X.stream(p.name[i],t,"climate z").standard_normal((2,draws)) for i in k])
        for n,(a,b) in warn(h[k],q[k],S[k],x,np.stack([runs[p.division[i]] for i in k]),sigma[k] if np.ndim(sigma) else sigma,p.floor[k],u,z,bridged[k]).items(): new[n][0][k,j]=a; new[n][1][k,j]=b
    return f,new
