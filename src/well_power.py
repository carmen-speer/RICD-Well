"""Part B: conditional paired statistical power. No aquifer or Kansas inputs."""
from __future__ import annotations
import argparse, os
from dataclasses import dataclass, asdict, replace
from functools import lru_cache
from math import asin, pi
from multiprocessing import Pool
from statistics import NormalDist
from time import perf_counter
import numpy as np
from well_model import rng, clustered_counts, scores, write_results, SEED

REPEATS=2000
BOOTSTRAPS=1000
PILOT=5
# Leads at changing sites. PLANNED_LEAD is what the design plans for (ruled December 26):
# the lead the confirmed first trials showed, so a go-ahead means the test can detect
# what has been seen. EARLIER_LEAD, the figure ruled December 24, is reported beside it.
PLANNED_LEAD=.04
EARLIER_LEAD=.10
# Leads at steady sites (ruled December 27). STEADY_LEAD is what the go-ahead counts:
# about half the .034 the full simulation measured. FULL_STEADY_LEAD is shown beside it.
STEADY_LEAD=.02
FULL_STEADY_LEAD=.034
SHARES=(.05,.10,.20,.30,.50)
MIN_EVENTS=20
YEARS=18
CLUSTER=8
NORMAL=NormalDist()
QUAD_X,QUAD_W=np.polynomial.legendre.leggauss(96)

@dataclass(frozen=True)
class Case:
    B:int=400
    D:int=40
    G:int=10
    share:float=.20
    pos_multiplier:float=1.
    rho:float=.3
    unequal:bool=False
    tpr:float=.60
    fpr:float=.20
    qpos:float=.7
    qneg:float=.7
    steady:float=0.

    @property
    def pplus(self): return min(.8,self.share*self.pos_multiplier)
    @property
    def true_delta(self): return (self.pplus*(self.tpr-.50)-self.share*(self.fpr-.20)
                                   +(1-self.pplus)*self.steady)

def agreement(p1,p2,r):
    """Gaussian copula agreement via integration of Plackett's derivative.
    Substitution r=sin(theta) removes the endpoint singularity.
    """
    if r<=-1: return abs(1-p1-p2)
    if r>=1: return 1-abs(p1-p2)
    a=NORMAL.inv_cdf(1-p1); b=NORMAL.inv_cdf(1-p2)
    upper=asin(r); theta=upper*(QUAD_X+1)/2
    corr=np.sin(theta)
    integrand=np.exp(-(a*a-2*corr*a*b+b*b)/(2*np.cos(theta)**2))
    joint_lower=(1-p1)*(1-p2)+upper*np.sum(QUAD_W*integrand)/(4*pi)
    return p1+p2-1+2*joint_lower

@lru_cache(maxsize=128)
def calibrate(p1,p2,q):
    lo=abs(1-p1-p2); hi=1-abs(p1-p2)
    if not lo-1e-12<=q<=hi+1e-12: raise ValueError("infeasible agreement")
    if abs(q-lo)<1e-12: return -1.
    if abs(q-hi)<1e-12: return 1.
    l,h=-1.,1.
    for _ in range(55):
        m=(l+h)/2
        if agreement(p1,p2,m)<q: l=m
        else: h=m
    return (l+h)/2

def ar1(random,shape,phi):
    z=random.standard_normal(shape)
    for i in range(1,shape[-1]):
        z[...,i]=phi*z[...,i-1]+np.sqrt(1-phi*phi)*z[...,i]
    return z

def cohort(c,random):
    if c.B%CLUSTER or c.D>c.B//2 or c.G>c.D: raise ValueError("infeasible cohort")
    C=c.B//CLUSTER
    if c.G>C: raise ValueError("more starting clusters than clusters")
    sizes=np.full(c.G,c.D//c.G,int); sizes[:c.D%c.G]+=1
    if c.unequal:
        # CHOICE: retain at least one collapse for every other event when half
        # the collapses would otherwise leave too few distinct events.
        sizes[0]=min((c.D+1)//2,c.D-c.G+1)
        left=c.D-sizes[0]; sizes[1:]=left//(c.G-1)
        sizes[1:1+left%(c.G-1)]+=1
    starts=random.choice(C,c.G,replace=False)
    event=np.full(c.B,-1,int)
    coll=np.full(c.B,1000,int)
    parent=np.arange(C)
    def root(a):
        while parent[a]!=a:
            parent[a]=parent[parent[a]]; a=parent[a]
        return a
    for g in range(c.G):
        n=sizes[g]; touched=[]; origin=starts[g]
        event_year=random.integers(2,22)
        # CHOICE: next cluster means cyclic numerical order; starting clusters
        # are distinct but may have been partly filled by an earlier spill.
        for offset in range(C):
            cl=(origin+offset)%C
            ids=np.arange(cl*CLUSTER,(cl+1)*CLUSTER)
            ids=ids[event[ids]<0]
            ids=random.permutation(ids)[:n]
            if len(ids):
                touched.append(cl); event[ids]=g
                coll[ids]=event_year+random.integers(0,3,len(ids))
                n-=len(ids)
            if not n: break
        if n: raise RuntimeError("event overflow")
        for cl in touched[1:]: parent[root(cl)]=root(touched[0])
    cluster=np.arange(c.B)//CLUSTER
    units=np.array([root(i) for i in cluster])
    groups=np.where(event>=0,event,c.G+cluster)
    t=np.arange(1,YEARS+1)
    risk=t<coll[:,None]
    y=np.where(risk,((coll[:,None]>t)&(coll[:,None]<=t+5)).astype(float),np.nan)
    return y,event,groups,units

def latent(c,groups,random):
    # Event and survivor-cluster effects on two independent marginal fields.
    shared=random.standard_normal((2,groups.max()+1))
    residual=ar1(random,(2,c.B,YEARS),.5)
    return np.sqrt(c.rho)*shared[:,groups,None]+np.sqrt(1-c.rho)*residual

def paired_flags(c,y,change,x,identical=False):
    pos=y==1; settled=.6+c.steady
    p1=np.where(pos,np.where(change,.5,.6),.2)
    p2=np.where(pos,np.where(change,c.tpr,settled),np.where(change,c.fpr,.2))
    r=np.where(pos,np.where(change,calibrate(.5,c.tpr,c.qpos),calibrate(.6,settled,.95)),
                  np.where(change,calibrate(.2,c.fpr,c.qneg),calibrate(.2,.2,.95)))
    thresholds={p:NORMAL.inv_cdf(1-p) for p in (.5,.6,.2,c.tpr,c.fpr,settled)}
    def threshold(p):
        a=np.empty(p.shape)
        for v,h in thresholds.items(): a[p==v]=h
        return a
    z1=x[0]; z2=r*x[0]+np.sqrt(np.maximum(0,1-r*r))*x[1]
    rival=(z1>threshold(p1)).astype(float)
    track=(z2>threshold(p2)).astype(float)
    if identical: track=rival.copy()
    return np.where(np.isfinite(y),track,np.nan),np.where(np.isfinite(y),rival,np.nan)

def changing_status(c,y,random):
    x=ar1(random,y.shape,.8)
    return x>np.where(y==1,NORMAL.inv_cdf(1-c.pplus),NORMAL.inv_cdf(1-c.share))

def case_key(c):
    # A tie at steady sites keeps the key, and so the draws, of specification 0.5.
    return tuple((k,v) for k,v in asdict(c).items() if k!="steady" or v)

def feasible(c):
    if c.D>c.B//2 or c.G>c.D or c.G>c.B//8: return "infeasible cohort"
    try:
        calibrate(.5,c.tpr,c.qpos); calibrate(.2,c.fpr,c.qneg); calibrate(.6,.6+c.steady,.95)
    except ValueError: return "infeasible agreement"
    return None

def cases():
    center=Case()
    grid=[replace(center,D=d,G=g,share=s) for d in (10,20,40,80,160)
          for g in (3,5,10,20) for s in (.05,.10,.20,.30,.50)]
    departures={"B":(200,1000),"rho":(0.,.6),"unequal":(True,),
                "pos_multiplier":(.5,2.),"tpr":(.5,.7,.8),
                "qpos":(.5,.85),"qneg":(.85,)}
    for key,values in departures.items(): grid.extend(replace(center,**{key:v}) for v in values)
    grid.append(replace(center,tpr=.55,fpr=.15))
    # The planned lead is smaller, so it needs a larger range of sites and collapses.
    small=replace(center,tpr=.50+PLANNED_LEAD)
    grid.extend(replace(small,B=b,D=d,G=g,share=s) for b in (400,1000,2000)
                for d in (40,80,160,320,480,640,960) if d<=b//2
                for g in (5,10,20,40) for s in (.10,.20,.30,.50))
    large=replace(small,B=1000,D=320,G=20,share=.50)
    grid.extend(replace(large,rho=r) for r in (0.,.6))
    grid.append(replace(large,tpr=.50+PLANNED_LEAD/2,fpr=.20-PLANNED_LEAD/2))
    # CHOICE: one-departure rule applies to all sensitivities, including q.
    return list(dict.fromkeys(grid))

def steady_cases():
    """The go-ahead grid of specification 0.6: leads at changing and steady sites."""
    base=Case(tpr=.50+PLANNED_LEAD,steady=STEADY_LEAD)
    grid=[replace(base,B=b,D=d,G=g,share=s) for b in (200,400,1000,2000)
          for d in (20,40,80,160,320) for g in (5,10,20,40) for s in SHARES]
    grid.extend(replace(base,steady=FULL_STEADY_LEAD,B=b,D=d,G=g,share=s) for b in (400,1000)
                for d in (20,40,80,160) for g in (10,20) for s in (.10,.20,.30))
    middle=replace(base,B=1000,D=80,G=20,share=.10)
    grid.extend(replace(middle,rho=r) for r in (0.,.6))
    grid.extend((replace(middle,unequal=True),replace(middle,qpos=.85),replace(middle,qneg=.85)))
    return [c for c in dict.fromkeys(grid) if feasible(c) is None]

def central(r):
    return (r["rho"]==.3 and not r["unequal"] and r["pos_multiplier"]==1
            and r["qpos"]==.7 and r["qneg"]==.7 and r["fpr"]==.2)

def requirement(rows,steady=STEADY_LEAD):
    """For each changing share, the smallest sites, collapses and events with an 80%
    chance of a win. Shares are kept apart: with a lead at steady sites, more changing
    sites are no longer simply better."""
    out={}
    for s in SHARES:
        ok=[r for r in rows if central(r) and r["steady"]==steady and r["share"]==s and r["win"]>=.8]
        out[s]=[{k:r[k] for k in ("B","D","G","win","established","r1","coverage")} for r in ok
                if not any(all(o[k]<=r[k] for k in "BDG") and any(o[k]<r[k] for k in "BDG") for o in ok)]
    return out

def go_ahead(need,sites,collapses,events,share):
    """Blind counts against the requirement, at the run shares on both sides of the count."""
    if events<MIN_EVENTS or share>max(SHARES): return False
    below=[s for s in SHARES if s<=share]; above=[s for s in SHARES if s>=share]
    use={max(below) if below else min(SHARES),min(above)}
    return all(any(r["B"]<=sites and r["D"]<=collapses and r["G"]<=events for r in need[s]) for s in use)

def ci(scores_,weights,counts):
    vals=scores(weights@counts)[2]; bad=~np.isfinite(vals)
    return np.percentile(np.where(bad,0,vals),[2.5,97.5]),bad

def single(c,rep,nboot=BOOTSTRAPS):
    key=case_key(c)
    y,event,groups,units=cohort(c,rng("B",key,rep,"cohort"))
    change=changing_status(c,y,rng("B",key,rep,"changing"))
    x=latent(c,groups,rng("B",key,rep,"fields"))
    track,rival=paired_flags(c,y,change,x)
    ca=clustered_counts(track,y,units); cb=clustered_counts(rival,y,units)
    a=scores(ca.sum(0))[2]; b=scores(cb.sum(0))[2]
    G=len(ca)
    weights=rng("B",key,rep,"bootstrap").multinomial(G,np.full(G,1/G),size=nboot)
    ja=scores(weights@ca)[2]; jb=scores(weights@cb)[2]
    bad=~np.isfinite(ja)|~np.isfinite(jb)
    ja=np.where(bad,0,ja); jb=np.where(bad,0,jb)
    interval=np.percentile(ja-jb,[2.5,97.5]); lo=np.percentile(ja,2.5)
    valid=np.isfinite(a)&np.isfinite(b)
    win=bool(valid and a>b)
    advantage=bool(valid and interval[0]>0)
    r1=bool(valid and lo>0)
    # Separate R1 operating points, same cohort and dependence, not the paired
    # comparator experiment. Bootstrap draws held fixed.
    r1points=[]
    for tpr,fpr in ((.5,.2),(.6,.3)):
        thr=np.where(y==1,NORMAL.inv_cdf(1-tpr),NORMAL.inv_cdf(1-fpr))
        f=np.where(np.isfinite(y),(x[1]>thr).astype(float),np.nan)
        cc=clustered_counts(f,y,units)
        iv,bb=ci(scores,weights,cc)
        r1points.append(bool(np.isfinite(scores(cc.sum(0))[2]) and iv[0]>0))
    ch=change&np.isfinite(y)
    # CHOICE: collapsing changing block means at least one changing positive forecast.
    ccblocks=int(np.sum(np.any(ch&(y==1),axis=1)))
    rows=dict(win=win,established=advantage,r1=r1,joint_win_r1=win and r1,
              joint_established_r1=advantage and r1,joint_all=win and advantage and r1,
              coverage=bool(valid and interval[0]<=c.true_delta<=interval[1]),
              r1_50_20=r1points[0],r1_60_30=r1points[1],
              changing_blocks=int(np.any(ch,axis=1).sum()),changing_forecasts=int(ch.sum()),
              collapsing_changing_blocks=ccblocks,units=G,positive_windows=int((y==1).sum()),
              negative_windows=int((y==0).sum()),pplus=float(ch[y==1].mean()) if np.any(y==1) else np.nan,
              pminus=float(ch[y==0].mean()) if np.any(y==0) else np.nan,
              delta=a-b,scorable=bool(valid),bad_boot=int(bad.sum()),
              interval_low=interval[0],interval_high=interval[1])
    return rows

def run_case(c,reps=REPEATS):
    results=[single(c,i) for i in range(reps)]
    keys=results[0]
    out=dict(**asdict(c),true_delta=c.true_delta,repeats=reps)
    for k in keys:
        arr=np.array([x[k] for x in results],float)
        finite=arr[np.isfinite(arr)]
        out[k]=float(finite.mean()) if finite.size else None
        if k in ("changing_blocks","changing_forecasts","collapsing_changing_blocks"):
            out[k+"_median"]=float(np.median(finite)); out[k+"_p05"]=float(np.percentile(finite,5))
            out[k+"_p95"]=float(np.percentile(finite,95))
    return out

def front(rows,lead):
    """Smallest combinations reaching an 80% chance of a win at this lead."""
    # CHOICE: count coordinates of conditional design use median across
    # replicates; uncertainty/quantiles are also in case output, not hidden.
    candidates=[r for r in rows if r.get("steady",0)==0 and r["rho"]==.3 and abs((r["tpr"]-r["fpr"])-.3-lead)<1e-9
                and r["win"]>=.8 and r["pos_multiplier"]==1 and not r["unequal"]
                and r["qpos"]==.7 and r["qneg"]==.7]
    coords=("changing_blocks_median","collapsing_changing_blocks_median","D","G")
    return [r for r in candidates if not any(all(s[k]<=r[k] for k in coords)
            and any(s[k]<r[k] for k in coords) for s in candidates)]

def decisions(rows):
    planned=front(rows,PLANNED_LEAD); earlier=front(rows,EARLIER_LEAD)
    # CHOICE: separate-event gate uses the stated central case D=40,
    # B=400, share=.20, equal event sizes, central agreement/rates.
    central=[r for r in rows if r["D"]==40 and r["B"]==400 and r["share"]==.2
             and r["rho"]==.3 and not r["unequal"] and r["pos_multiplier"]==1
             and r["tpr"]==.6 and r["fpr"]==.2 and r["qpos"]==.7 and r["qneg"]==.7]
    eligible=[r["G"] for r in central if r["coverage"]>=.92]
    return dict(planned_lead=PLANNED_LEAD,pareto=planned,
                earlier_lead=EARLIER_LEAD,pareto_at_earlier_lead=earlier,
                min_separate_events=min(eligible,default=None),conditional_only=True,
                collapse_minimum=max(10,min(r["D"] for r in planned)) if planned else None)

def timed(task):
    c,reps=task; tick=perf_counter(); row=run_case(c,reps)
    row["seconds"]=perf_counter()-tick; return row

def steady_main(pilot,reps):
    start=perf_counter(); rows=[]
    with Pool(os.cpu_count()) as pool:
        for row in pool.imap(timed,[(c,reps) for c in steady_cases()]):
            rows.append(row); print({k:row[k] for k in ("B","D","G","share","steady","win","seconds")},flush=True)
    elapsed=perf_counter()-start
    settings=dict(repeats=reps,bootstraps=BOOTSTRAPS,seed=SEED,pilot=pilot,cluster=CLUSTER,years=YEARS,
                  changing_lead=PLANNED_LEAD,steady_lead=STEADY_LEAD,full_steady_lead=FULL_STEADY_LEAD,
                  minimum_events=MIN_EVENTS)
    need={} if pilot else dict(requirement=requirement(rows),
                               requirement_at_full_steady_lead=requirement(rows,FULL_STEADY_LEAD))
    write_results("well_site_count"+("_pilot" if pilot else ""),settings,rows,decisions=need,
                  seconds=elapsed,estimated_full_seconds=elapsed*REPEATS/reps)
    print(f"Elapsed {elapsed:.2f}s; estimated full {elapsed*REPEATS/reps:.2f}s")

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot",action="store_true",help="five repeats per feasible power case")
    parser.add_argument("--steady",action="store_true",help="the go-ahead grid of specification 0.6")
    args=parser.parse_args(); reps=PILOT if args.pilot else REPEATS
    if args.steady: return steady_main(args.pilot,reps)
    start=perf_counter(); rows=[]; skipped=[]
    for c in cases():
        why=feasible(c)
        if why: skipped.append(dict(**asdict(c),reason=why)); continue
        tick=perf_counter(); row=run_case(c,reps); row["seconds"]=perf_counter()-tick
        rows.append(row); print("B",asdict(c),"seconds",round(row["seconds"],2),flush=True)
    elapsed=perf_counter()-start
    settings=dict(repeats=reps,bootstraps=BOOTSTRAPS,seed=SEED,pilot=args.pilot,
                  cluster=CLUSTER,years=YEARS)
    write_results("well_power_pilot" if args.pilot else "well_power",settings,rows,
                  excluded=skipped,decisions={} if args.pilot else decisions(rows),
                  seconds=elapsed,estimated_full_seconds=elapsed*REPEATS/reps)
    print(f"Elapsed {elapsed:.2f}s; estimated full {elapsed*REPEATS/reps:.2f}s")

if __name__=="__main__": main()
