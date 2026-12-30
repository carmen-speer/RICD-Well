"""RICD-Well v0.3 / draft 12. Well adapter only: U,L, production, anchors = 0.
Predictor inputs contain ONLY observations at the forecast cutoff.
Array convention: blocks B, posterior draws K, historical flows T, levels T+1.
"""
from __future__ import annotations
import csv
import hashlib
import json
import platform
import warnings
from functools import lru_cache
from pathlib import Path
import numpy as np

SEED = 20261224
FLOOR = 30.0
DRAWS = 500
S_GRID = np.linspace(.05, .30, 60)
TAU_GRID = np.linspace(.05, 1.5, 20)
MIN_RECORD = 10
HORIZON = 5
TOL = 1e-9
OUT = Path("data/simulation")
MISSING, BELOW, ABOVE, SKIP = -1, 0, 1, 2

def rng(*names):
    """Stable named spawn keys, independent of call/processing order."""
    key = []
    for name in names:
        key.extend(np.frombuffer(hashlib.sha256(str(name).encode()).digest()[:16],
                                 dtype="<u4").tolist())
    return np.random.Generator(np.random.PCG64(np.random.SeedSequence(SEED, spawn_key=tuple(key))))

def jsonable(x):
    if isinstance(x, np.ndarray): return jsonable(x.tolist())
    if isinstance(x, np.generic): return jsonable(x.item())
    if isinstance(x, float) and not np.isfinite(x): return None
    if isinstance(x, dict): return {str(k): jsonable(v) for k,v in x.items()}
    if isinstance(x, (tuple,list)): return [jsonable(v) for v in x]
    return x

def write_results(name, settings, rows, **extra):
    OUT.mkdir(parents=True, exist_ok=True)
    payload = dict(seed=SEED, numpy=np.__version__, python=platform.python_version(),
                   specification="Well simulation 0.6; design 15; C-CT 0.3",
                   settings=settings, rows=rows, **extra)
    (OUT/(name+".json")).write_text(json.dumps(jsonable(payload), indent=2, allow_nan=False))
    fields = sorted({k for row in rows for k in row})
    with (OUT/(name+".csv")).open("w", newline="") as f:
        cw=csv.DictWriter(f, fieldnames=fields); cw.writeheader()
        for row in rows:
            cw.writerow({k:json.dumps(jsonable(v)) if isinstance(v,(dict,list,tuple,np.ndarray))
                         else jsonable(v) for k,v in row.items()})

def med(x, axis=-1):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmedian(x, axis=axis)

@lru_cache(maxsize=256)
def covariance_tools(indices, sigma, tau_values):
    idx=np.asarray(indices); tau=np.asarray(tau_values)
    n=len(idx)
    cov=np.broadcast_to(-sigma**2*(np.abs(idx[:,None]-idx[None,:])==1),
                        (len(tau),n,n)).copy().astype(float)
    diag=np.arange(n)
    cov[:,diag,diag]=tau[:,None]**2+2*sigma**2
    inv=np.linalg.inv(cov)
    logdet=np.linalg.slogdet(cov)[1]
    row=inv.sum(axis=-1); precision=row.sum(axis=-1)
    centered=inv-row[:,:,None]*row[:,None,:]/precision[:,None,None]
    return centered,row,precision,logdet

def quadratics_by_january(d, x, mask, sigma, tau_values):
    """What the fit needs when every January has its own error. d, x: sites by valid intervals; sigma: sites by Januaries.
    Var e(y) = tau^2 + sigma(y)^2 + sigma(y+1)^2 and Cov(e(y), e(y+1)) = -sigma(y+1)^2, the January the two years share.
    The part without tau is taken apart once for each site (eigenvalues), and tau^2 is then added to every eigenvalue.
    Returns dd, dx, xx after the intercept is removed, the weighted sums of d and x, the precision and the log determinant."""
    idx=np.flatnonzero(mask); v=np.asarray(sigma,float)**2; n=len(idx); D=np.zeros((len(d),n,n)); k=np.arange(n)
    D[:,k,k]=v[:,idx]+v[:,idx+1]
    a=np.flatnonzero(np.diff(idx)==1); D[:,a,a+1]=D[:,a+1,a]=-v[:,idx[a+1]]
    if not np.isfinite(D).all(): raise ValueError("a January in use has no measurement error")
    lam,V=np.linalg.eigh(D); d,x,one=(np.einsum("bij,bi->bj",V,z) for z in (d,x,np.ones_like(d)))
    total=np.maximum(lam,0)[:,None,:]+np.asarray(tau_values)[None,:,None]**2; w=1/total; s=lambda p,r:np.einsum("btj,bj,bj->bt",w,p,r)
    prec=s(one,one); d1,x1=s(d,one),s(x,one)
    return s(d,d)-d1**2/prec,s(d,x)-d1*x1/prec,s(x,x)-x1**2/prec,d1,x1,prec,np.log(total).sum(-1)

def fit(h, q, sigma, random, draws=DRAWS, minimum=MIN_RECORD, known_s=None,
        s_grid=S_GRID, tau_grid=TAU_GRID, s_draws=None):
    """Exact grid integration of the Gaussian intercept with improper flat prior.
    E=a*S in volume. Missing complete intervals selected by original calendar indices.
    random: Generator or (B, draws) arrays of uniforms and standard normals.
    s_draws (B, draws): specific yield drawn from independent site evidence. It is
    then never updated by the pumping record; tau and a are drawn given each S.
    sigma: one measurement error for every January, or an array like h with one for each.
    """
    by_january=np.ndim(sigma)>0
    if by_january and (np.shape(sigma)!=np.shape(h) or s_draws is None): raise ValueError("errors by January need one for each level, and S from site evidence")
    h=np.asarray(h,float); q=np.asarray(q,float)
    B,T=q.shape
    if h.shape!=(B,T+1): raise ValueError("fit requires terminal January")
    dh=np.diff(h,axis=-1)
    valid=np.isfinite(dh)&np.isfinite(q)&(q>=0)
    n=valid.sum(axis=1)
    s_out=np.full((B,draws),np.nan); a_out=s_out.copy(); tau_out=s_out.copy()
    e_mean=np.full(B,np.nan)
    if isinstance(random,np.random.Generator):
        u=random.random((B,draws)); z=random.standard_normal((B,draws))
    else: u,z=random
    # Group identical masks; vectorize quadratic forms over blocks, tau and S.
    masks, group=np.unique(valid,axis=0,return_inverse=True)
    sg=np.array([known_s] if known_s is not None else s_grid,float)
    tg=np.asarray(tau_grid,float)
    if np.any(sg<=0) or np.any(tg<=0): raise ValueError("positive grids required")
    for g,mask in enumerate(masks):
        rows=np.flatnonzero(group==g)
        if mask.sum()<minimum: continue
        idx=tuple(np.flatnonzero(mask))
        d=dh[rows][:,mask]; x=q[rows][:,mask]
        if by_january:
            dd,dx,xx,d1,x1,prec,ld=quadratics_by_january(d,x,mask,np.asarray(sigma)[rows],tg); Sd=s_draws[rows]; iv=1/Sd[:,None,:]
            lw=-.5*(dd[:,:,None]+2*dx[:,:,None]*iv+xx[:,:,None]*iv**2+(ld+np.log(prec))[:,:,None])
            pt=np.exp(lw-lw.max(1,keepdims=True)); pt/=pt.sum(1,keepdims=True); ti=np.minimum((np.cumsum(pt,1)<u[rows][:,None,:]).sum(1),len(tg)-1)
            am=(d1[:,:,None]+x1[:,:,None]*iv)/prec[:,:,None]
            a_out[rows]=np.take_along_axis(am,ti[:,None,:],1)[:,0]+z[rows]/np.sqrt(np.take_along_axis(prec,ti,1))
            s_out[rows]=Sd; tau_out[rows]=tg[ti]; e_mean[rows]=np.mean(np.sum(pt*am,1)*Sd,1)
            continue
        P,w,prec,ld=covariance_tools(idx,float(sigma),tuple(tg))
        dd=np.einsum("bi,tij,bj->bt",d,P,d)
        dx=np.einsum("bi,tij,bj->bt",d,P,x)
        xx=np.einsum("bi,tij,bj->bt",x,P,x)
        invs=1/sg
        if s_draws is not None:
            Sd=s_draws[rows]; iv=1/Sd[:,None,:]
            quad=dd[:,:,None]+2*dx[:,:,None]*iv+xx[:,:,None]*iv**2
            lw=-.5*(quad+(ld+np.log(prec))[None,:,None])
            pt=np.exp(lw-lw.max(1,keepdims=True)); ct=np.cumsum(pt/pt.sum(1,keepdims=True),axis=1)
            ti=np.minimum((ct<u[rows][:,None,:]).sum(1),len(tg)-1)
            am=((d@w.T)[:,:,None]+(x@w.T)[:,:,None]*iv)/prec[None,:,None]
            a_out[rows]=np.take_along_axis(am,ti[:,None,:],1)[:,0]+z[rows]/np.sqrt(prec[ti])
            s_out[rows]=Sd; tau_out[rows]=tg[ti]; e_mean[rows]=np.mean(np.sum(pt/pt.sum(1,keepdims=True)*am,1)*Sd,1)
            continue
        quad=dd[:,:,None]+2*dx[:,:,None]*invs+xx[:,:,None]*invs**2
        logw=-.5*(quad+ld[None,:,None]+np.log(prec)[None,:,None])
        weights=np.exp(logw-logw.max(axis=(1,2),keepdims=True))
        weights/=weights.sum(axis=(1,2),keepdims=True)
        am=(d@w.T)[:,:,None]/prec[None,:,None]+(x@w.T)[:,:,None]/prec[None,:,None]*invs
        e_mean[rows]=np.sum(weights*am*sg,axis=(1,2))
        cdf=np.cumsum(weights.reshape(len(rows),-1),axis=1); cdf[:,-1]=1.
        # Batched binary search; no loop over draws.
        low=np.zeros((len(rows),draws),int); high=np.full_like(low,cdf.shape[1]-1)
        while np.any(low<high):
            mid=(low+high)//2
            less=np.take_along_axis(cdf,mid,axis=1)<u[rows]
            low=np.where(less,mid+1,low); high=np.where(less,high,mid)
        ti,si=np.divmod(low,len(sg))
        s_out[rows]=sg[si]; tau_out[rows]=tg[ti]
        a_out[rows]=am[np.arange(len(rows))[:,None],ti,si]+z[rows]/np.sqrt(prec[ti])
    return dict(S=s_out,a=a_out,tau=tau_out,E=s_out*a_out,mean_E=e_mean,n=n)

def theil(x, minimum=3):
    """Median pairwise slope on calendar positions; median intercept."""
    x=np.asarray(x,float)
    n=x.shape[-1]; t=np.arange(n,dtype=float)
    i,j=np.triu_indices(n,1)
    if n<minimum: return np.full(x.shape[:-1],np.nan),np.full(x.shape[:-1],np.nan)
    slope=med((x[...,j]-x[...,i])/(j-i))
    intercept=med(x-slope[...,None]*t)
    good=np.isfinite(x).sum(axis=-1)>=minimum
    return np.where(good,slope,np.nan),np.where(good,intercept+slope*(n-1),np.nan)

def predictions(q,e,steps=5):
    """Projected W, E and D for (B,K,T) arrays (design draft 12, section 4.2).
    Work and renewal are each held at their mean over the last five years, using years
    where both are known (at least three). The slide is still reported, never projected.
    """
    W=q[...,-5:]; E=e[...,-5:]
    positive=(W>0)&(E>0)&np.isfinite(W)&np.isfinite(E)
    with np.errstate(divide="ignore",invalid="ignore"):
        sw,lw=theil(np.where(positive,np.log(W),np.nan))
        se,le=theil(np.where(positive,np.log(E),np.nan))
    both=np.isfinite(W)&np.isfinite(E); n=both.sum(-1); ok=n>=3
    def held(x):
        m=np.divide(np.where(both,x,0).sum(-1),n,out=np.full(n.shape,np.nan),where=ok)
        return np.repeat(m[...,None],steps,axis=-1)
    wp,ep=held(W),held(E)
    return wp,ep,wp-ep,ok,sw-se

def identity_check(distance, rhs, scale):
    good=np.isfinite(distance)
    if np.any(good & (~np.isfinite(rhs) | (np.abs(distance-rhs)>TOL*np.maximum(scale,1e-15)))):
        raise ArithmeticError("C-CT §5.3 identity failed; no scoring permitted")
    return int(good.sum()),int((~good).sum())

def ledger(R,q,e):
    """Vectorized over all blocks/draws; chronological loop only.
    R is signed storage margin; q,e are volume. Complete interval required.
    """
    B,K,T=q.shape
    # CHOICE: an interval with either January missing is a missing reading
    # for the ledger as well as the fit; no reconstruction across it.
    valid=np.isfinite(q)&np.isfinite(e)&np.isfinite(R[...,:-1])&np.isfinite(R[...,1:])&(q>=0)
    d=np.where(valid,q-e,np.nan)
    eps=np.where(valid,np.diff(R,axis=-1)+d,np.nan)
    case=np.zeros(q.shape,np.int8)
    case[valid&(e>0)]=1
    case[valid&(q>0)&(e==0)]=2
    case[valid&(q>0)&(e<0)]=3
    case[valid&(q==0)&(e<0)]=4
    case[valid&(q==0)&(e==0)]=5
    with np.errstate(divide="ignore",invalid="ignore"):
        c=np.where(case==1,q/e,np.nan)
    m=np.full_like(c,np.nan)
    for i in range(T):
        win=c[...,max(0,i-2):i+1]; n=np.isfinite(win).sum(-1)
        np.divide(np.nansum(win,-1),n,out=m[...,i],where=n>=2)
    status=np.full(q.shape,MISSING,np.int8)
    status[(case==1)&np.isfinite(m)&(m<=1)]=BELOW
    status[((case==1)&(m>1))|(case==2)|(case==3)]=ABOVE
    status[(case==4)|(case==5)]=SKIP
    shape=(B,K)
    active=np.zeros(shape,bool); unknown=active.copy()
    pending=np.full(shape,-1,int); cross=pending.copy(); confirmation=pending.copy()
    debt=np.zeros(shape); res=np.zeros(shape); cap=np.full(shape,np.nan)
    pd=np.zeros(shape); pe=np.zeros(shape); pc=cap.copy()
    crosses=np.full(q.shape,-1,int); confirms=crosses.copy(); ended=np.zeros(q.shape,bool)
    distances=np.full_like(q,np.nan); debts=distances.copy(); residuals=distances.copy()
    active_hist=np.zeros(q.shape,bool); unknown_hist=active_hist.copy()
    scale=np.maximum(np.max(np.where(np.isfinite(R),np.abs(R),0),axis=-1),1e-15)
    checks=undefined=0
    for i in range(T):
        st=status[...,i]; dd=d[...,i]; ee=eps[...,i]
        old=active.copy()
        unknown |= old & ~valid[...,i]
        update=old&~unknown
        debt=np.where(update,debt+dd,debt); res=np.where(update,res+ee,res)
        free=~old & ~unknown
        confirm=free&(st==ABOVE)&(pending>=0)
        first=free&(st==ABOVE)&(pending<0)
        skip=free&(st==SKIP)&(pending>=0)
        debt=np.where(confirm,pd+dd,debt); res=np.where(confirm,pe+ee,res)
        cap=np.where(confirm,pc,cap)
        cross=np.where(confirm,pending,cross); confirmation=np.where(confirm,i,confirmation)
        active |= confirm
        pending=np.where(first,i,np.where(skip,pending,-1))
        pd=np.where(first,dd,np.where(skip,pd+dd,0))
        pe=np.where(first,ee,np.where(skip,pe+ee,0))
        pc=np.where(first,R[...,i],np.where(skip,pc,np.nan))
        # Check before repayment too, while the episode has a defined ledger.
        dist=np.where(active&~unknown,cap-debt,np.nan)
        a,b=identity_check(dist,R[...,i+1]-res,scale); checks+=a; undefined+=b
        close=active&~unknown&(debt<=0)
        ended[...,i]=close
        crosses[...,i]=np.where(active,cross,-1)
        confirms[...,i]=np.where(active,confirmation,-1)
        active &= ~close
        active_hist[...,i]=active; unknown_hist[...,i]=unknown
        distances[...,i]=np.where(active&~unknown,dist,np.nan)
        debts[...,i]=np.where(active&~unknown,debt,np.nan)
        residuals[...,i]=np.where(active&~unknown,res,np.nan)
        cross=np.where(active,cross,-1); confirmation=np.where(active,confirmation,-1)
    return dict(case=case,status=status,coverage=c,running_mean=m,active=active,unknown=unknown,
                cross=cross,confirmation=confirmation,active_history=active_hist,
                unknown_history=unknown_hist,cross_history=crosses,confirmation_history=confirms,
                ended=ended,debt=debt,cap=cap,residual=res,distance=distances[...,-1],
                distance_history=distances,debt_history=debts,residual_history=residuals,
                global_debt=np.where(np.all(valid,-1),np.sum(d,-1),np.nan),
                checks=checks,undefined=undefined)

def flag_summary(draw_flag, computable):
    n=computable.sum(1); K=computable.shape[1]
    hits=(draw_flag&computable).sum(1)
    p=np.divide(hits,n,out=np.full(n.shape,np.nan),where=n>0)
    low=hits/K; high=(hits+K-n)/K
    return dict(flag=np.where(n>=.5*K,(p>=.5).astype(float),np.nan),probability=p,
                p_low=low,p_high=high,missing_fraction=1-n/K,
                sensitive=(low<.5)&(high>=.5))

def project(R,book,dproj,mode="tracker",window=0):
    """window: first projected step that counts as a hit. 0 in the headline; 1 in the forward test, whose first step is the bridge year."""
    active=book["active"].copy(); unknown=book["unknown"].copy()
    cap=book["cap"].copy(); debt=book["debt"].copy(); res=book["residual"].copy()
    margin=R[...,-1].copy()
    current=np.where(active&~unknown,cap-debt,np.nan)
    if mode=="credit": current=np.where(active&~unknown,margin,np.nan)
    if mode=="margin":
        current=margin.copy()
        # CHOICE: margin-only uses separately projected flows when possible,
        # and the identical registered deficit fallback otherwise.
        unknown=np.zeros_like(unknown)
    computable=~unknown&np.isfinite(margin)&np.all(np.isfinite(dproj),axis=-1)
    reached=np.isfinite(current)&(current<=0)
    hit=np.zeros_like(active); projected=np.full(dproj.shape,np.nan)
    projected_cross=np.full(dproj.shape,-1,int); projected_end=np.zeros(dproj.shape,bool)
    scale=np.maximum(np.max(np.where(np.isfinite(R),np.abs(R),0),axis=-1),
                     np.sum(np.where(np.isfinite(dproj),abs(dproj),0),axis=-1))
    scale=np.maximum(scale,1e-15)
    checks=undefined=0
    for j in range(dproj.shape[-1]):
        d=dproj[...,j]
        if mode=="margin":
            margin=margin-d
            dist=np.where(computable,margin,np.nan)
        else:
            new=~active&computable&(d>0)
            cap=np.where(new,margin,cap); debt=np.where(new,0,debt)
            res=np.where(new,0,res); active|=new
            debt=np.where(active&computable,debt+d,debt)
            margin-=d
            raw=np.where(active&computable,cap-debt,np.nan)
            a,b=identity_check(raw,margin-res,scale); checks+=a; undefined+=b
            ended=active&computable&(debt<=0)
            projected_cross[...,j]=np.where(new,j+1,-1)
            projected_end[...,j]=ended
            active&=~ended
            dist=np.where(active&computable,margin if mode=="credit" else raw,np.nan)
        projected[...,j]=dist
        if j>=window: hit|=np.isfinite(dist)&(dist<=0)
    summary=flag_summary(reached|hit,computable)
    return dict(**summary,draw_flag=np.where(computable,(reached|hit).astype(float),np.nan),
                reached=np.where(computable,reached.astype(float),np.nan),
                projected_flag=np.where(computable,hit.astype(float),np.nan),current=current,
                projected=projected,projected_cross=projected_cross,projected_end=projected_end,
                computable=computable,checks=checks,undefined=undefined)

def per_site(floor,ndim):
    """A single floor as it is, or one floor for each site shaped to fit arrays of ndim axes."""
    return floor if np.ndim(floor)==0 else np.asarray(floor,float).reshape((-1,)+(1,)*(ndim-1))

def trend(h,linear=False,floor=FLOOR,steps=5,window=0):
    v=np.asarray(h,float)[...,-5:]
    valid=np.isfinite(v)
    with np.errstate(divide="ignore",invalid="ignore"):
        x=v if linear else np.where(v>0,np.log(v),np.nan)
    slope,level=theil(x)
    future=level[...,None]+slope[...,None]*np.arange(1,steps+1)
    if not linear: future=np.exp(future)
    ok=np.isfinite(v[...,-1])&np.isfinite(slope)
    if not linear: ok &= np.all(~valid|(v>0),axis=-1)
    ok &= np.isfinite(floor)&(np.asarray(floor)>0)          # no floor, no forecast
    f=(v[...,-1]<=floor)|np.any((future<=per_site(floor,future.ndim))[...,window:],axis=-1)
    return dict(flag=np.where(ok,f.astype(float),np.nan),projected=future)

def changing(q,lo=.8,hi=1.25):
    q=np.asarray(q,float)
    if q.shape[-1]<7:
        s=np.full(q.shape[:-1],np.nan); return s,s.copy(),s.copy(),s.copy()
    old=q[...,-7:-2].mean(-1); recent=q[...,-2:].mean(-1)
    ratio=np.divide(recent,old,out=np.full_like(old,np.nan),where=old>0)
    ratio=np.where((old==0)&(recent>0),np.inf,ratio)
    state=np.where(np.isnan(old)|np.isnan(recent),np.nan,
                   np.where((old==0)&(recent==0),2,((ratio<=lo)|(ratio>=hi)).astype(float)))
    return state,ratio,old,recent

def limit_history(q,kind,amount,start):
    """kind 0 known absent; 1 annual; 5 five-year; -1 unknown.
    Period starts known at cutoff only, including renewals.
    Return breach by completed year and accumulated spending in current period.
    """
    B,T=q.shape
    spent=np.zeros(B); breach=np.zeros((B,T),bool)
    for y in range(T):
        k=kind[:,y]; lim=amount[:,y]; st=start[:,y]
        reset=(k!=5)|(y==st)|((y-st)%5==0)
        spent=np.where(reset,0,spent)+q[:,y]
        breach[:,y]=((k==1)|(k==5))&(spent>lim+1e-10*np.maximum(1,abs(lim)))
    return breach,spent

def h9_projection(q,wp,ep,dp,logok,limits,lapse=False,base=None,legal=None):
    """Only limit metadata known at the cutoff plus completed observed use.
    base (B,): yearly limit that returns when a flex account ends; finite only
    where the five-year total (kind 5) is a flex account. legal (B,T): years in
    which use above the recorded limit is taken as lawful, never as a breach.
    limits arrays historical through cutoff (T+1 columns; next period metadata
    at t, if in force at cutoff). No realized future compliance.
    """
    kind,amount,start=limits
    B,T=q.shape
    if kind.shape!=(B,T+1) or amount.shape!=kind.shape or start.shape!=kind.shape:
        raise ValueError("limit metadata must be cutoff-aligned")
    state,r,old,recent=changing(q)
    # CHOICE: all known legal limits are treated as enforceable for H9 unless
    # recent use demonstrates a paper breach. No future followed setting is read.
    breach,_=limit_history(q,kind[:,:T],amount[:,:T],start[:,:T])
    if legal is not None: breach&=~legal
    paper=breach[:,-2:].any(-1)
    # CHOICE: if a recent year belongs to an allocation period with missing
    # reported use, its breach status is unknown rather than "compliant".
    breach_known=np.ones(B,bool)
    for y in range(max(0,T-2),T):
        ky=kind[:,y]; ly=amount[:,y]; sy=start[:,y]
        begin=sy+5*np.floor_divide(y-sy,5)
        period_mask=(np.arange(T)[None,:]>=begin[:,None])&(np.arange(T)[None,:]<=y)
        period_known=np.all(np.isfinite(np.where(period_mask,q,0)),axis=1)
        breach_known &= (ky>=0)&((ky==0)|np.isfinite(ly))&((ky!=5)|period_known)
    k=kind[:,-1]; lim=amount[:,-1]; st=start[:,-1]
    period=st+5*np.floor_divide(T-st,5)
    yrs=np.arange(T)
    complete=np.all(np.isfinite(np.where((yrs>=period[:,None])&(k[:,None]==5),q,0)),axis=1)
    used=np.sum(np.where((yrs>=period[:,None])&(k[:,None]==5),q,0),axis=1)
    remaining=np.maximum(lim-used,0)
    left=np.where(k==5,5-(T-period),1)
    pace=np.where(k==5,remaining/left,lim)
    cut=(state==1)&(r<=.8)
    bound=cut&~paper&(k>0)&(pace<=1.1*recent)
    unbound=cut&~paper&~bound&(k>=0)
    rising=(state==1)&(r>=1.25)&~paper
    path=np.where(unbound[:,None,None],
                  (recent[:,None]+np.minimum(np.arange(1,6)/2,1)*(old-recent)[:,None])[:,None,:],wp)
    flex=np.zeros(B,bool) if base is None else (k==5)&np.isfinite(base)
    constrained=((bound|rising)&(k>0))|(unbound&flex)
    if flex.any():
        # A flex total holds only until the account ends. Then use climbs back over
        # two years towards its earlier level, never above the returning yearly limit.
        after=np.arange(1,6)[None,:]-left[:,None]
        back=recent[:,None]+np.clip(after/2,0,1)*(old-recent)[:,None]
        held=bound if not lapse else np.zeros(B,bool)
        path=np.where((held&flex)[:,None,None]&(after>0)[:,None,:],back[:,None,:],path)
        if not lapse:
            path=np.where((constrained&flex)[:,None,None]&(after>0)[:,None,:],
                          np.minimum(path,np.where(flex,base,np.inf)[:,None,None]),path)
    path=np.where((constrained&(k==1))[:,None,None],np.minimum(path,lim[:,None,None]),path)
    # One common scaling factor for each projected allocation period.
    for offset in (0,1):
        which=(np.arange(5)[None,:]<left[:,None]) if offset==0 else (np.arange(5)[None,:]>=left[:,None])
        budget=remaining if offset==0 else lim
        subset=which[:,None,:]
        total=np.sum(np.where(subset,path,0),axis=-1)
        factor=np.minimum(1,np.divide(budget[:,None],total,out=np.ones_like(total),where=total>0))
        apply=constrained&(k==5)&((offset==0)|(not lapse)&~flex)
        path=np.where(apply[:,None,None]&subset,path*factor[...,None],path)
    modified=np.where(logok[...,None],path-ep,dp)
    # CHOICE: missing observed changing status means H9 unavailable; inactive
    # uses unchanged headline if metadata known, and fallback never modifies D.
    known=np.isfinite(state)&(k>=0)&((k==0)|np.isfinite(lim))&((k!=5)|complete)&breach_known
    modified=np.where(known[:,None,None],modified,np.nan)
    label=np.where(~known,"unknown",np.where(paper,"paper",np.where(bound,"bound",
          np.where(unbound,"unbound",np.where(rising,"rising","unchanged")))))
    return modified,label

def flex_readings(q,limits,unsure):
    """Every reading the record allows where a right may be in a flex account.
    unsure (B,): the right could hold one and the records cannot say. It matters only
    if use passed the yearly limit, or is missing, in the last five years: otherwise
    any account still running leaves at least the yearly limit for each year left.
    CHOICE: an unseen account is given the statutory maximum, five yearly limits; one
    more may be carried over, so a start needing more than six is impossible.
    """
    kind,amount,start=limits; B,T=q.shape; L=amount[:,-1]
    over=~(q[:,-5:]<=L[:,None]*(1+1e-10))
    doubt=unsure&(kind[:,-1]==1)&np.isfinite(L)&over.any(1)
    lawful=np.ones((B,T),bool); readings=[(limits,None,None,doubt),(limits,None,lawful,doubt)]
    for s in range(max(0,T-4),T):
        k=kind.copy(); a=amount.copy(); st=start.copy()
        k[:,s:]=5; a[:,s:]=5*L[:,None]; st[:,s:]=s
        # A missing year inside an account makes that start unreadable, not impossible.
        readings.append(((k,a,st),L,lawful,doubt&~(np.nansum(q[:,s:],1)>6*L)))
    return doubt,readings

def tracker(h,q,S,E,limits=None,floor=FLOOR,base=None,unsure=None,steps=5,window=0):
    """S (B,K), E (B,K) constant or (B,K,T) varying; h,q already truncated.
    steps: years projected, five in the headline and six in the forward test, whose last known January lies a year further back.
    window: first projected step that counts; the forward test starts at 1, so that a dip expected in the bridge year alone warns of nothing."""
    if steps!=5 and limits is not None: raise NotImplementedError("limits are projected over five years only")
    h=np.asarray(h,float); q=np.asarray(q,float); S=np.asarray(S,float); E=np.asarray(E,float)
    B,T=q.shape; K=S.shape[1]
    if h.shape!=(B,T+1) or S.shape[0]!=B: raise ValueError("cutoff shape mismatch")
    R=(h[:,None,:]-per_site(floor,3))*S[:,:,None]
    W=np.broadcast_to(q[:,None,:],(B,K,T))
    if E.ndim==2: E=np.broadcast_to(E[:,:,None],W.shape)
    if E.shape!=W.shape: raise ValueError("renewal shape mismatch")
    book=ledger(R,W,E)
    wp,ep,dp,logok,slide=predictions(W,E,steps)
    main=project(R,book,dp,window=window)
    main.update(book=book,slide=slide,log_projection=logok,
                median_coverage=med(book["coverage"][...,-1],axis=1),
                median_running=med(book["running_mean"][...,-1],axis=1),
                median_distance=med(book["distance"],axis=1),
                median_debt=med(book["debt_history"][...,-1],axis=1),
                median_slide=med(slide,axis=1),
                p_coverage=np.divide((book["coverage"][...,-1]>1).sum(1),
                    np.isfinite(book["coverage"][...,-1]).sum(1),
                    out=np.full(B,np.nan),where=np.isfinite(book["coverage"][...,-1]).sum(1)>0))
    result=dict(tracker=main,R7=trend(h,False,floor,steps,window),R7L=trend(h,True,floor,steps,window),
                margin=project(R,book,dp,"margin",window),credit=project(R,book,dp,"credit",window))
    if limits is not None:
        h9,label=h9_projection(q,wp,ep,dp,logok,limits,base=base)
        result["H9"]=project(R,book,h9); result["H9"]["label"]=label
        result["H9"]["fallback_draws"]=(~logok).sum(1)
        alt,_=h9_projection(q,wp,ep,dp,logok,limits,lapse=True,base=base)
        result["H9_lapse"]=project(R,book,alt)
        if unsure is not None:
            # Keep the site only if every possible reading gives the same warning.
            # Its strength is then read from the lawful yearly reading: no breach is
            # recorded where none is established.
            doubt,readings=flex_readings(q,limits,unsure)
            flags=[]
            for i,(lim,b,legal,possible) in enumerate(readings):
                out=project(R,book,h9_projection(q,wp,ep,dp,logok,lim,base=b,legal=legal)[0])
                if i==1: lawful=out
                flags.append(np.where(possible,out["flag"],flags[0] if flags else np.nan))
            agree=doubt&np.all(np.array(flags)==flags[0],axis=0)
            for key,value in lawful.items():
                if isinstance(value,np.ndarray) and value.shape[0]==B:
                    pick=doubt.reshape((B,)+(1,)*(value.ndim-1))
                    result["H9"][key]=np.where(pick,value,result["H9"][key])
            for name in ("H9","H9_lapse"):
                for key in ("flag","p_low","p_high","probability"):
                    result[name][key]=np.where(doubt&~agree,np.nan,result[name][key])
            result["H9"]["label"]=np.where(doubt,np.where(agree,"flex unknown, same warning","flex unknown"),label)
        # Dummy: every limit marked absent, so all cuts are distrusted unread.
        blank,_=h9_projection(q,wp,ep,dp,logok,(np.zeros_like(limits[0]),limits[1],limits[2]))
        result["H9_dummy"]=project(R,book,blank)
    return result

def benchmarks(h,q,S,true_history,current_mean,floor=FLOOR):
    """True values passed only through the cutoff by the oracle caller."""
    S=np.asarray(S,float)[:,None]
    return (tracker(h,q,S,np.asarray(true_history)[:,None,:],floor=floor)["tracker"],
            tracker(h,q,S,np.asarray(current_mean)[:,None],floor=floor)["tracker"])

def risk_set(h,q,floor=FLOOR):
    """All current eligibility states computed forward, never retroactively."""
    # CHOICE: after an unresolved dip or gap capable of hiding a collapse,
    # require the recovery record; an observed isolated dip resumes immediately.
    B,N=h.shape
    eligible=np.zeros((B,N),bool); collapsed=np.zeros(B,bool)
    # initially below: no initial risk set, require confirmed recovery
    collapsed|=np.isfinite(h[:,0])&(h[:,0]<=floor)
    run=np.zeros(B,int); previous=np.full(B,np.nan)
    for t in range(N):
        here=h[:,t]; above=np.isfinite(here)&(here>floor)
        below=np.isfinite(here)&(here<=floor)
        if t:
            collapsed |= below & (previous<=floor)
            collapsed |= ~np.isfinite(here)&(previous<=floor)
            collapsed |= below&~np.isfinite(previous)
            collapsed |= ~np.isfinite(here)&~np.isfinite(previous)
            complete=np.isfinite(q[:,t-1])
            run=np.where(above,np.where((previous>floor)&complete,run+1,1),0)
        else: run=np.where(above,1,0)
        collapsed &= ~(run>=5)
        eligible[:,t]=above&~collapsed
        previous=here
    return eligible

def forward_outcomes(h,last,floor=FLOOR):
    """The forward test: collapses dated to the second to sixth January after the last one known (2029 to 2033 after 2027),
    each confirmed by the January that follows, the last by the seventh (2034). A collapse dated to the first
    (2028) happened before the new limits: it is marked apart and is neither a hit nor a quiet case.
    Returns (1, 0 or nan; True where the site collapsed in the bridge year)."""
    fl=per_site(floor,2); a=h[:,last+1:last+7]; b=h[:,last+2:last+8]
    if b.shape[1]!=6: raise ValueError("confirmation window missing")
    both=(a<=fl)&(b<=fl); clear=(a>fl)|(b>fl); early=both[:,0]
    y=np.where(both[:,1:].any(1),1.,np.where(clear[:,1:].all(1),0.,np.nan)); return np.where(early|~clear[:,0]&~both[:,0],np.nan,y),early

def outcomes(h,t,floor=FLOOR):
    # Each candidate pair: positive if both known below; disproved if either above.
    a=h[:,t+1:t+6]; b=h[:,t+2:t+7]
    if a.shape[1]!=5 or b.shape[1]!=5: raise ValueError("confirmation window missing")
    floor=per_site(floor,2)
    yes=np.any((a<=floor)&(b<=floor),axis=1)
    no=np.all((a>floor)|(b>floor),axis=1)
    return np.where(yes,1.,np.where(no,0.,np.nan))

def confusion(flag,y,mask=None):
    good=np.isfinite(flag)&np.isfinite(y)
    if mask is not None: good&=mask
    return np.array([np.sum(good&(y==1)&(flag==1)),np.sum(good&(y==1)),
                     np.sum(good&(y==0)&(flag==1)),np.sum(good&(y==0))],float)

def scores(c):
    c=np.asarray(c,float)
    tpr=np.divide(c[...,0],c[...,1],out=np.full(c.shape[:-1],np.nan),where=c[...,1]>0)
    fpr=np.divide(c[...,2],c[...,3],out=np.full(c.shape[:-1],np.nan),where=c[...,3]>0)
    return tpr,fpr,tpr-fpr

def clustered_counts(flag,y,units,mask=None):
    """Block x year arrays; compute per-unit numerator/denominator."""
    good=np.isfinite(flag)&np.isfinite(y)
    if mask is not None: good&=mask
    raw=np.stack([good&(y==1)&(flag==1),good&(y==1),good&(y==0)&(flag==1),good&(y==0)],-1).sum(1)
    _,inv=np.unique(units,return_inverse=True)
    out=np.zeros((inv.max()+1,4)); np.add.at(out,inv,raw)
    return out

def bootstrap_pair(c1,c2,random,n=1000):
    G=len(c1); weights=random.multinomial(G,np.full(G,1/G),size=n)
    j1=scores(weights@c1)[2]; j2=scores(weights@c2)[2]
    # v0.3 §8.1: resample without either class has J=0.
    bad=~np.isfinite(j1)|~np.isfinite(j2)
    j1=np.where(bad,0,j1); j2=np.where(bad,0,j2)
    return np.percentile(j1-j2,[2.5,97.5]),np.percentile(j1,[2.5,97.5]),int(bad.sum())
