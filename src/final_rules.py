"""Last simulation before registration: the protocol's final rules on invented aquifers.
Specification 0.9 (0.8 is the version of commit d1b58c0). No Kansas record is read.
Since 0.9, sites are grouped by need, and each is held to the floor of its own group.
  python src/final_rules.py limit                      F1, the limit for filled-in reports
  python src/final_rules.py piece --index 0 --of 20 --out pieces     F2, one share of the forecasts
  python src/final_rules.py join pieces                F2 and F3 from all shares
"""
from __future__ import annotations
import argparse, collections, json, os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from well_model import FLOOR, SEED, fit, tracker, trend, risk_set, outcomes, changing
from well_worlds import BLOCKS, CENTRAL, generate

OUT=Path(__file__).resolve().parents[1]/"data/simulation"
ARMS=("A1","A2","A3","A4","A5","A6","A7","A8_gain","A8_decline","A10","A11","A12_share","A12_amount",
      "A12_drift","A13_final","A14","A16","A17_outside","A17_change","A18","A19")
TIMES=range(8,30); COVER=.80; LEAST=8; REPEATS=40; FIRST=300   # new aquifers: earlier runs used repeats 0 to 239
KINDS={"random years, 12 rights":(12,"random"),"runs of three years, 12 rights":(12,"runs"),
       "dry years, 12 rights":(12,"dry"),"random years, 5 rights":(5,"random")}
SWINGS=(.1,.25,.5,.8,1.2)
# Groups of need: acres each is judged at, share of sites, and an illustrative floor. A well's
# yield grows about with the square of the soaked depth, so the floor goes with the root of the acres.
ACRES=(60,125,250); SHARES=(.20,.65,.15); FLOORS=FLOOR*np.sqrt(np.array(ACRES)/125); LARGEST=2

def needs(arm,rep,B):
    """The group of each invented site, drawn apart from everything else about it."""
    return np.random.default_rng([SEED,6,ARMS.index(arm),rep]).choice(3,B,p=SHARES)

def floors_of(need):
    """The floor of each site's group. An unknown need (-1) stops the run: as an index it would pick the last, largest group."""
    need=np.asarray(need)
    if not np.isin(need,range(len(ACRES))).all(): raise ValueError("a site without a known group of need")
    return FLOORS[need]

def rights(world,g,n,swing,dry=0.):
    """Reported use of n rights in each block, adding up to the block's record."""
    Q=world["final_Q"] if world["arm"]=="A13_final" else world["Q_obs"]
    B,T=Q.shape; size=g.lognormal(0,.8,(B,n))
    pull=np.exp(-dry*world["weather_u"]/CENTRAL.tau)[:,None,:]**g.uniform(0,2,(B,n,1))
    x=size[:,:,None]*np.exp(swing*g.standard_normal((B,n,T)))*pull
    return x/x.sum(1,keepdims=True)*Q[:,None,:]

def pattern(world,g,shape,kind,rate):
    """True where a report is missing."""
    B,n,T=shape
    if kind=="random": return g.random(shape)<rate
    if kind=="dry":
        w=np.where(world["weather_u"]<-.5*CENTRAL.tau,3.,1.); return g.random(shape)<(rate*w/w.mean())[:,None,:]
    start=g.random(shape)<rate/3; out=start.copy()
    out[:,:,1:]|=start[:,:,:-1]; out[:,:,2:]|=start[:,:,:-2]
    if kind=="mixed": return np.where(g.random((B,n,1))<.5,out,g.random(shape)<rate)
    return out

def fill(q,cover=COVER):
    """Block totals: complete years, and years filled in by the protocol's section 3."""
    here=np.isfinite(q); whole=here.all(1); raw=np.where(whole,np.where(here,q,0).sum(1),np.nan); full=raw.copy()
    usual=np.full(raw.shape,np.nan)
    for t in range(3,q.shape[2]):
        past=q[:,:,max(0,t-5):t]; k=np.isfinite(past).sum(2)
        m=np.where(k>=3,np.where(np.isfinite(past),past,0).sum(2)/np.maximum(k,1),np.nan)
        total=m.sum(1); usual[:,t]=total
        with np.errstate(invalid="ignore",divide="ignore"):
            share=np.where(here[:,:,t],m,0).sum(1)/total
            ok=~whole[:,t]&(total>0)&(share>=cover)
        full[ok,t]=np.where(here[:,:,t],np.nan_to_num(q[:,:,t]),m).sum(1)[ok]
    return raw,full,usual

def bridge(h):
    """A single missing January between two known ones, on a straight line; ledger only."""
    h=h.copy(); gap=~np.isfinite(h[:,1:-1])&np.isfinite(h[:,:-2])&np.isfinite(h[:,2:])
    mid=(h[:,:-2]+h[:,2:])/2; h[:,1:-1]=np.where(gap,mid,h[:,1:-1]); return h

def forecasts(world,h,raw,full,key,times,draws,early=.40,late=.25,floors=FLOOR):
    """Flags of the tracker, R7 and R7L, the outcome, and whether pumping has changed.
    Every one of them reads the same floor, that of the site's group."""
    B=len(h); g=np.random.default_rng([SEED,8,*key]); z=g.standard_normal((2,B))
    bias=1.4 if world["arm"]=="A17_outside" else 1.
    flag=np.full((3,B,len(times)),np.nan); y=np.full((B,len(times)),np.nan); moved=y.copy()
    for c,t in enumerate(times):
        sd=early+(late-early)*(t-8)/21; e=late*z[0]+np.sqrt(sd**2-late**2)*z[1]
        r=np.random.default_rng([SEED,9,*key,t])
        S=(world["S"]*bias*np.exp(e))[:,None]*np.exp(sd*r.standard_normal((B,draws)))
        hh=h[:,:t+1]; f=fit(hh,raw[:,:t],CENTRAL.sigma,r,draws=draws,minimum=LEAST,s_draws=S)
        a=tracker(bridge(hh),full[:,:t],f["S"],f["E"],floor=floors)["tracker"]["flag"]
        ok=risk_set(hh,full[:,:t],floors)[:,-1]&np.isfinite(hh[:,-1])&np.isfinite(full[:,t-1])
        for i,v in enumerate((a,trend(hh,False,floors)["flag"],trend(hh,True,floors)["flag"])): flag[i,:,c]=np.where(ok,v,np.nan)
        y[:,c]=outcomes(h,t,floors); moved[:,c]=changing(full[:,:t])[0]
    return flag,y,moved

def score(tp,p,fp,n): return tp/p-fp/n

# ---------------------------------------------------------------- F1
def limit_case(a):
    name,swing,arm,rep=a; n,kind=KINDS[name]; code=[list(KINDS).index(name),SWINGS.index(swing),ARMS.index(arm),rep]
    F=floors_of(needs(arm,rep,BLOCKS)); w=generate(arm,CENTRAL,rep,floors=F); g=np.random.default_rng([SEED,1,*code])
    q=rights(w,g,n,swing,.10 if kind=="dry" else 0.); h=w["h_obs"]; total=q.sum(1)
    gone=pattern(w,g,q.shape,kind,.02); raw,full,_=fill(np.where(gone,np.nan,q))
    # The masking check: hide reports in the same pattern and compare block totals.
    hide=pattern(w,np.random.default_rng([SEED,2,*code]),q.shape,kind,.02)
    r2,f2,usual=fill(np.where(hide,np.nan,q)); m=~np.isfinite(r2)&np.isfinite(f2)
    err=(np.abs(f2-total)/usual)[m]
    times=range(8,30,3); key=(1,ARMS.index(arm),rep)
    A,y,_=forecasts(w,h,total,total,key,times,200,floors=F); C,_,_=forecasts(w,h,full,full,key,times,200,floors=F)
    both=np.isfinite(A[0])&np.isfinite(C[0])&np.isfinite(y); pos=both&(y==1); neg=both&(y==0)
    use=np.isfinite(A[0])&np.isfinite(y)
    return (name,swing),err,[(A[0]==1)[pos].sum(),(C[0]==1)[pos].sum(),pos.sum(),(A[0]==1)[neg].sum(),(C[0]==1)[neg].sum(),neg.sum(),both.sum(),use.sum()]

def limit(repeats,workers):
    jobs=[(k,s,a,r) for k in KINDS for s in SWINGS for a in ("A1","A3","A4","A7","A18") for r in range(FIRST,FIRST+repeats)]
    errors=collections.defaultdict(list); counts=collections.defaultdict(list)
    with ProcessPoolExecutor(workers) as ex:
        for k,e,c in ex.map(limit_case,jobs,chunksize=2): errors[k].append(e); counts[k].append(c)
    rows=[]; least={}
    for k in sorted(errors,key=lambda k:k[1]):        # smallest swing first
        c=np.array(counts[k],float); g=np.random.default_rng([SEED,3]); w=g.multinomial(len(c),np.full(len(c),1/len(c)),4000)@c
        rise=(w[:,4]-w[:,3])/w[:,5]; loss=(w[:,0]-w[:,1])/w[:,2]; s=c.sum(0)
        extra=loss-least.setdefault(k[0],loss)             # beyond what missing records cost at the smallest error
        rows.append(dict(kind=k[0],swing=k[1],error95=round(float(np.percentile(np.concatenate(errors[k]),95)),4),
            rise_in_false_alarms=round(float((s[4]-s[3])/s[5]),4),upper95=round(float(np.percentile(rise,97.5)),4),
            fall_in_hits=round(float((s[0]-s[1])/s[2]),4),extra_fall_upper95=round(float(np.percentile(extra,97.5)),4),false_alarms_complete=round(float(s[3]/s[5]),4),forecasts_kept=round(float(s[6]/s[7]),3)))
    rows.sort(key=lambda r:r["error95"]); fine=lambda r:r["upper95"]<=.01 and r["extra_fall_upper95"]<=.02
    bad=[r["error95"] for r in rows if not fine(r)]
    good=[r["error95"] for r in rows if fine(r) and r["error95"]<min(bad,default=9)]
    best=int(100*max(good))/100 if good else None
    return dict(specification="0.9, F1",seed=SEED,repeats=repeats,rows=rows,limit=best)

# ---------------------------------------------------------------- F2 and F3
def world_case(a):
    arm,rep=a; i=ARMS.index(arm); need=needs(arm,rep,BLOCKS); F=floors_of(need); w=generate(arm,CENTRAL,rep,floors=F); g=np.random.default_rng([SEED,4,i,rep]); B=len(w["S"])
    q=rights(w,g,12,.25); total=q.sum(1); h=w["h_obs"]
    A=forecasts(w,h,total,total,(2,i,rep),TIMES,500,floors=F)
    gone=pattern(w,g,q.shape,"mixed",.01); hh=np.where(g.random(h.shape)<.02,np.nan,h)
    late=np.where(g.random(B)<.2,g.integers(1,11,B),0); before=np.arange(h.shape[1])[None,:]<late[:,None]
    hh=np.where(before,np.nan,hh); qq=np.where(gone|before[:,None,:-1],np.nan,q); raw,full,_=fill(qq)
    C=forecasts(w,hh,full,full,(2,i,rep),TIMES,500,floors=F)
    code=lambda x:np.where(np.isfinite(x),x,-1).astype(np.int8)
    return {f"{arm}|{rep}|{n}|{k}":code(v) for n,r in (("complete",A),("final",C)) for k,v in zip(("flag","y","moved","need"),(*r,need))}

def piece(index,of,out,repeats,workers):
    jobs=[(a,r) for r in range(FIRST,FIRST+repeats) for a in ARMS][index::of]; data={}
    with ProcessPoolExecutor(workers) as ex:
        for d in ex.map(world_case,jobs): data.update(d)
    Path(out).mkdir(parents=True,exist_ok=True); np.savez_compressed(Path(out)/f"final_{index:02d}.npz",**data)

def tally(flag,y,ok):
    f=flag==1; return np.stack([(f&(y==1)&ok).sum(-1),((y==1)&ok).sum(-1),(f&(y==0)&ok).sum(-1),((y==0)&ok).sum(-1)],-1).astype(float)

def J(c):
    with np.errstate(invalid="ignore",divide="ignore"): return c[...,0]/c[...,1]-c[...,2]/c[...,3]

def envelope(g,xy,counts,side,resamples):
    """Four grids of squares; lowest lower and highest upper end of each quantity."""
    ends=[]; fewest=9999
    for ox,oy in ((0,0),(.5,0),(0,.5),(.5,.5)):
        c=np.floor(xy/side+[ox,oy]).astype(int); _,u=np.unique(c[:,0]*10000+c[:,1],return_inverse=True); m=u.max()+1; fewest=min(fewest,m)
        s=np.zeros((m,)+counts.shape[1:]); np.add.at(s,u,counts)
        w=g.multinomial(m,np.full(m,1/m),resamples).astype(float); j=np.nan_to_num(J(np.tensordot(w,s,1)))
        ends.append(np.percentile(np.stack([j[:,0],j[:,0]-j[:,1],j[:,0]-j[:,2]],1),[2.5,97.5],axis=0))
    e=np.array(ends); return e[:,0].min(0),e[:,1].max(0),fewest

def by_need(C,hit,need):
    """The same score for each group of need, and for all sites outside the largest group."""
    out={}
    for name,m in [(f"{a} acres",need==i) for i,a in enumerate(ACRES)]+[("without the largest group",(need>=0)&(need!=LARGEST))]:
        c=C[m].sum(0); j=J(c); out[name]=dict(sites=int(m.sum()),forecasts=int(c[0,1]+c[0,3]),sites_that_collapse=int(hit[m].sum()),
            tracker=round(float(j[0]),4),R7=round(float(j[1]),4),R7L=round(float(j[2]),4))
    return out

def join(folder,sets,resamples):
    data={}
    for f in sorted(Path(folder).rglob("final_*.npz")):
        with np.load(f) as z: data.update({k:z[k] for k in z.files})
    names=sorted({k.rsplit("|",1)[0] for k in data}); rows=[]; per={}
    for n in names:
        fl,y,mv=(data[n+"|"+k] for k in ("flag","y","moved")); ok=(fl>=0).all(0)&(y>=0)
        per[n]=(np.stack([tally(x,y,ok) for x in fl],1),((y==1)&ok).any(1),tally(mv,y,ok&(mv>=0)),data[n+"|need"])
    summary={}
    for kind in ("complete","final"):
        pool=0; worlds={}
        for a in ARMS:
            mine=[n for n in names if n.startswith(a+"|") and n.endswith(kind)]
            if not mine: continue
            s=sum(per[n][0].sum(0) for n in mine); pool=pool+s; j=J(s); worlds[a]=[round(float(x),3) for x in j]
        j=J(pool); summary[kind]=dict(tracker=round(float(j[0]),4),R7=round(float(j[1]),4),R7L=round(float(j[2]),4),
            hit_rate=round(float(pool[0,0]/pool[0,1]),4),false_alarm_rate=round(float(pool[0,2]/pool[0,3]),4),
            forecasts=int(pool[0,1]+pool[0,3]),worlds_ahead_of_both=sum(v[0]>max(v[1:]) for v in worlds.values()),
            by_need=by_need(*(np.concatenate([per[n][k] for n in names if n.endswith(kind)]) for k in (0,1,3))),worlds=worlds)
    # F3: whole clusters from every world; `keep` leaves out the largest group of need or no one.
    plans={}
    for kind,part in (("final","all"),("complete","all"),("final","without the largest group")):
        mine=[n for n in names if n.endswith(kind)]
        C,hit,mv,need=(np.concatenate([per[n][k] for n in mine]) for k in range(4)); keep=(need>=0)&((need!=LARGEST)|(part=="all"))
        groups=len(C)//8; g=np.random.default_rng([SEED,5]); sites=125*8; power=[]
        # Thinning leaves each collapsing site's record whole, so the target lead is that of the pooled sites.
        for D in (40,80,160,320):
            win=lead=r1=held=0; short=0; squares=[]
            share=D/sites; keep_mean=(C[hit&keep].mean(0)*share+C[~hit&keep].mean(0)*(1-share)); true=J(keep_mean); td=true[0]-true[1:]
            for _ in range(sets):
                pick=(g.choice(groups,min(groups,1000),replace=False)[:,None]*8+np.arange(8)).ravel()
                centre=np.repeat(g.uniform(0,1,(len(pick)//8,2))*[150,200],8,0)
                bad=np.flatnonzero(hit[pick]&keep[pick]); quiet=np.flatnonzero(~hit[pick]&keep[pick])
                # Whole clusters are used until the set has its collapses, then its quiet sites.
                chosen=np.r_[bad[:D],quiet[:sites-D]]
                if len(chosen)<sites: short+=1; continue
                xy=centre[chosen]+g.uniform(-4,4,(sites,2)); c=C[pick[chosen]]; j=J(c.sum(0)); lo,hi,m=envelope(g,xy,c,24.,resamples)
                win+=j[0]>max(j[1:]); lead+=(lo[1:]>0).all(); r1+=lo[0]>0; held+=np.mean((lo[1:]<=td)&(td<=hi[1:])); squares.append(m)
            k=max(sets-short,1); power.append(dict(sites=sites,collapses=D,sets=sets-short,scores_above_both=round(win/k,3),both_leads_clear_zero=round(lead/k,3),
                R1_cleared=round(r1/k,3),interval_holds_true_lead=round(held/k,3),true_lead_over_R7=round(float(td[0]),4),true_lead_over_R7L=round(float(td[1]),4),fewest_squares=int(min(squares,default=0))))
        plans[kind,part]=power
        if (kind,part)==("final","all"): moved=mv.sum(0); runs=len(mine)
    needed=lambda p:min([r["collapses"] for r in p if r["scores_above_both"]>=.8 and r["collapses"]>=80],default=None)
    m=moved; main,small=plans["final","all"],plans["final","without the largest group"]
    return dict(specification="0.9, F2 and F3",seed=SEED,runs=runs,groups=dict(acres=ACRES,share_of_sites=SHARES,floors_feet=[round(float(x),1) for x in FLOORS]),pooled=summary,
        changing_share_before_collapse=round(float(m[0]/m[1]),3),changing_share_quiet=round(float(m[2]/m[3]),3),
        planned_set=main,same_with_complete_records=plans["complete","all"],same_without_the_largest_group=small,
        requirement_at_1000_sites=needed(main),requirement_without_the_largest_group=needed(small))

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument("what",choices=("limit","piece","join")); p.add_argument("folder",nargs="?")
    p.add_argument("--index",type=int,default=0); p.add_argument("--of",type=int,default=1); p.add_argument("--out",default="pieces")
    p.add_argument("--repeats",type=int); p.add_argument("--workers",type=int,default=os.cpu_count()); p.add_argument("--sets",type=int,default=500)
    a=p.parse_args()
    if a.what=="piece": piece(a.index,a.of,a.out,a.repeats or REPEATS,a.workers); return
    r=limit(a.repeats or 6,a.workers) if a.what=="limit" else join(a.folder,a.sets,1000)
    name="final_rules_v0_9_limit.json" if a.what=="limit" else "final_rules_v0_9.json"
    text=json.dumps(r,indent=1); (OUT/name).write_text(text+"\n"); print(text)

if __name__=="__main__": main()
