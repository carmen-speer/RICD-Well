"""Does reading divergence sort cut sites better than distrusting every cut unread?

Specification 0.6, section 3. Forecasts are those of the full simulation (same worlds,
same draws). At each site where pumping was cut, every version gives a depth: the lowest
margin above the floor it projects over the next five Januaries, in feet. Sorting ability
is the chance that a site that collapses is given a lower margin than one that does not
(0.5 is a coin toss), so a version gains nothing by simply being more cautious.
  python src/well_divergence.py [--repeats 2]
"""
from __future__ import annotations
import argparse, os
from multiprocessing import Pool
from time import perf_counter
import numpy as np
import well_model as M, well_worlds as W

ARMS=("A3","A4","A5")          # held by a limit; unbound and rebounds; unbound and lasts
READ=("H9","H9_dummy","tracker","R7L","R7")
SHARES=tuple(np.round(np.linspace(0,1,11),1))
BINS=4000; RESAMPLES=2000

def depth(R,S,flows):
    return -np.median((R-np.maximum.accumulate(np.cumsum(flows,-1),-1)[...,-1])/S,axis=1)

def one(task):
    arm,rep=task; world=W.generate(arm,W.CENTRAL,rep); parts=[]
    for t in W.FORECASTS:
        h,q,limits=W.cutoff(world,t); y=M.outcomes(world["h_obs"],t)
        state,ratio=M.changing(q)[:2]
        ids=np.flatnonzero(M.risk_set(h,q)[:,-1]&(state==1)&(ratio<=.8)&np.isfinite(y))
        if not ids.size: continue
        hs,qs=h[ids],q[ids]; lim=tuple(a[ids] for a in limits); none=(np.zeros_like(lim[0]),lim[1],lim[2])
        f=M.fit(hs,qs,W.CENTRAL.sigma,W.fit_random(arm,W.CENTRAL,rep,t,ids,"full"),
                s_draws=W.site_draws(world,ids,t,"full"))
        out=M.tracker(hs,qs,f["S"],f["E"],lim); S=f["S"]; R=(hs[:,-1:]-M.FLOOR)*S
        shape=(len(ids),S.shape[1],t)
        wp,ep,dp,ok,_=M.predictions(np.broadcast_to(qs[:,None,:],shape),np.broadcast_to(f["E"][:,:,None],shape))
        low={"H9":depth(R,S,M.h9_projection(qs,wp,ep,dp,ok,lim)[0]),
             "H9_dummy":depth(R,S,M.h9_projection(qs,wp,ep,dp,ok,none)[0]),"tracker":depth(R,S,dp)}
        for name in ("R7L","R7"):
            low[name]=-(np.minimum(out[name]["projected"].min(-1),hs[:,-1])-M.FLOOR)
        flags=np.array([out[v]["flag"] for v in READ]); score=np.array([low[v] for v in READ])
        keep=np.isfinite(flags).all(0)&np.isfinite(score).all(0)
        parts.append(np.vstack([y[ids],flags,score])[:,keep])
    return arm,rep,np.concatenate(parts,1) if parts else np.empty((1+2*len(READ),0))

def sorting(pos,neg):
    """Chance a collapse is ranked above a survivor, from counts by depth bin; ties half."""
    below=np.cumsum(neg,-1)-neg/2
    return (pos*below).sum(-1)/(pos.sum(-1)*neg.sum(-1))

def best(pos,neg):
    hit=np.cumsum(pos[...,::-1],-1)/pos.sum(-1,keepdims=True)
    false=np.cumsum(neg[...,::-1],-1)/neg.sum(-1,keepdims=True)
    return (hit-false).max(-1)

def analyse(data,repeats,resamples=RESAMPLES):
    """data[arm][rep]: rows y, flags, scores. Returns result rows."""
    edges=[]; V=len(READ)
    pooled=np.concatenate([x for a in ARMS for x in data[a]],1)
    for v in range(V): edges.append(np.unique(np.quantile(pooled[1+V+v],np.linspace(0,1,BINS+1)[1:-1])))
    count={a:np.zeros((repeats,V,2,BINS)) for a in ARMS}; flag={a:np.zeros((repeats,V,4)) for a in ARMS}
    for a in ARMS:
        for r,x in enumerate(data[a]):
            y=x[0]==1
            for v in range(V):
                b=np.searchsorted(edges[v],x[1+V+v],side="right")
                count[a][r,v,0]=np.bincount(b[y],minlength=BINS); count[a][r,v,1]=np.bincount(b[~y],minlength=BINS)
                f=x[1+v]; flag[a][r,v]=(f[y].sum(),y.sum(),f[~y].sum(),(~y).sum())
    draw={a:M.rng("divergence",a).multinomial(repeats,np.full(repeats,1/repeats),size=resamples).astype(float) for a in ARMS}
    boot={a:np.einsum("br,rvyk->bvyk",draw[a],count[a],optimize=True) for a in ARMS}
    rows=[]
    for held in (1,0):
        for s in SHARES:
            w=dict(zip(ARMS,(held,s,1-s)))
            total=sum(w[a]*count[a].sum(0) for a in ARMS); again=sum(w[a]*boot[a] for a in ARMS)
            tally=sum(w[a]*flag[a].sum(0) for a in ARMS)
            point=sorting(total[:,0],total[:,1]); spread=sorting(again[:,:,0],again[:,:,1]); top=best(total[:,0],total[:,1])
            for v,name in enumerate(READ):
                hit,false=tally[v,0]/tally[v,1],tally[v,2]/tally[v,3]
                row=dict(held_cuts_included=bool(held),share_rebound=float(s),version=name,sorting=point[v],
                         best_score=top[v],hit_rate=hit,false_alarm_rate=false,J=hit-false)
                if v:
                    lead=np.percentile(spread[:,0]-spread[:,v],[2.5,97.5])
                    row.update(divergence_lead=point[0]-point[v],lead_low=lead[0],lead_high=lead[1])
                rows.append(row)
    return rows

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument("--repeats",type=int,default=W.REPEATS)
    n=p.parse_args().repeats; start=perf_counter(); data={a:[None]*n for a in ARMS}
    with Pool(os.cpu_count()) as pool:
        for arm,rep,x in pool.imap_unordered(one,[(a,r) for a in ARMS for r in range(n)]): data[arm][rep]=x
    rows=analyse(data,n); elapsed=perf_counter()-start
    M.write_results("well_divergence"+("" if n==W.REPEATS else "_trial"),
        dict(repeats=n,resamples=RESAMPLES,bins=BINS,seed=M.SEED,forecasts={a:int(sum(x.shape[1] for x in data[a])) for a in ARMS}),
        rows,seconds=elapsed)
    for r in rows:
        if r["version"] in ("H9","H9_dummy") and r["share_rebound"] in (0,.5,1): print({k:round(v,4) if isinstance(v,float) else v for k,v in r.items()})
    print(f"Elapsed {elapsed:.1f}s; estimated full {elapsed*W.REPEATS/n:.0f}s")

if __name__=="__main__": main()
