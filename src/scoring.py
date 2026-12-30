"""The registered test, from histories to a verdict. Registration protocol, draft 9, sections 3 and 4.5 to 8.

Not registered, and tried on made-up places only. It reads no file: converters from the agencies' tables will hand it
one Place, once their layouts are known. Two stages, in this order:
  counts(...)    stage 3: sites, collapses, separate events and changing forecasts, without any flag
  verdict(...)   stage 4: refused unless the counts meet the requirement
Every step takes its sites from one list (`keep`), and its floors and dates from src/site_floors.py.

Still to write: R6, which needs the dated list of official instruments. Until then it is reported as not evaluable, and
no verdict can be better than "incomplete".
A single measurement error for all levels is used; the protocol asks for one by accuracy code.
"""
from __future__ import annotations
import hashlib, json
from dataclasses import dataclass, field, replace
from pathlib import Path
import numpy as np
from calibration import ACRES, STATES, block_members, block_use, distances
from final_rules import bridge
from site_floors import may_be_forecast
from well_model import changing, fit, outcomes, risk_set, theil, tracker, trend
from well_power import MIN_EVENTS, SHARES

SEED=20261218; DRAWS=500; LEAST=8; FIRST_FORECAST=1998; HORIZON=5; RESAMPLES=10000; RERUNS=500
LEAST_SQUARES=20; NEAR_YEARS=2; COURSE_YEARS=5; COURSE_KNOWN=3; LEAST_OTHERS=3; LEAST_SILENT=10
NAMES=("tracker","R7","R7L","R5","R4"); SURROGATES=1000; R4_YEARS=10; NEED=Path(__file__).resolve().parents[1]/"data/simulation/well_site_count.json"

@dataclass
class Place:
    """Everything the test reads. Januaries run from `first`; column i of a yearly table is the calendar year first + i."""
    name: np.ndarray            # site numbers
    xy: np.ndarray              # miles, UTM zone 14 north
    division: np.ndarray        # climate division of each site
    district: np.ndarray        # groundwater management district; -1 outside them
    first: int
    level: np.ndarray           # sites by Januaries: height of the water
    bed: np.ndarray             # height of the bedrock at each site
    floor: np.ndarray           # feet of thickness, from src/site_floors.py; nan without one
    since: np.ndarray           # calendar year at whose end need and floor were both known; -1 never
    q: np.ndarray               # rights by years, acre-feet as corrected; nan where a report is missing
    force: np.ndarray           # rights by years: in force
    points: dict                # right, xy, share: as calibration.read_points gives them
    radius: float
    s_mean: np.ndarray          # sites by Januaries: specific yield from logs drilled before that forecast, and its error
    s_error: np.ndarray
    droughts: tuple = ()        # (division, first dry year, last dry year)
    range_miles: float = 50.
    side: float = 36.
    sigma: float = .1
    copies: tuple = ()          # (year in which the copy was made, rights by years), dated copies of the reports
    left_out: dict = field(default_factory=dict)

def keep(p):
    """The one list of sites: those with a floor and the year since which it is known. Nothing later sees the others."""
    k=np.isfinite(p.floor)&(p.floor>0)&(p.since>=0)&np.isfinite(p.bed)
    out=dict(without_floor_or_need=int((~(np.isfinite(p.floor)&(p.floor>0)&(p.since>=0))).sum()),without_bedrock=int((~np.isfinite(p.bed)).sum()))
    if len(set(p.name))<len(p.name): raise ValueError("a site is listed twice")
    cut={f:getattr(p,f)[k] for f in ("name","xy","division","district","level","bed","floor","since","s_mean","s_error")}
    return replace(p,**cut,left_out=out)

# ------------------------------------------------------------------ forecasts
def stream(*names):
    """A random stream of its own for each site, year and rerun, so that no result hangs on the order of work."""
    return np.random.default_rng(np.frombuffer(hashlib.sha256("|".join(map(str,(SEED,*names))).encode()).digest()[:16],dtype="<u4"))

def forecast_years(p):
    """1998 to the last year whose sixth January is on record."""
    return np.arange(max(FIRST_FORECAST,p.first+LEAST),p.first+p.level.shape[1]-1-HORIZON-1+1)

def entered(h,full):
    """Sites by Januaries: True once nine Januaries in a row and the pumping of the eight years between them have been on record."""
    B,N=h.shape; run=np.zeros(B,int); out=np.zeros((B,N),bool)
    for i in range(N):
        here=np.isfinite(h[:,i]); joined=here&(np.isfinite(h[:,i-1])&np.isfinite(full[:,i-1]) if i else False)
        run=np.where(joined,run+1,np.where(here,1,0)); out[:,i]=run>=LEAST+1
    return np.maximum.accumulate(out,1)

def region_warning(h,floor,district):
    """R5 at one January: a region warns if its share of depleted sites, the site itself left out, is above that of all
    other reference sites. Regions with fewer than three other sites are pooled by adding up their sites."""
    seen=np.isfinite(h); low=seen&(h<=floor); out=np.full(len(h),np.nan)
    n={d:seen[district==d].sum() for d in np.unique(district)}
    for i in range(len(h)):
        others=lambda d:n[d]-(seen[i] and district[i]==d)
        small={d for d in n if others(d)<LEAST_OTHERS}; mine=small if district[i] in small else {district[i]}
        a=np.isin(district,list(mine)); a[i]=False; b=~np.isin(district,list(mine)); b[i]=False
        x,y=seen[a].sum(),seen[b].sum()
        if x>=LEAST_OTHERS: out[i]=float(y>0 and low[a].sum()/x>low[b].sum()/y)
    return out

def smooth_away(x):
    """What is left of yearly series (rows) after a Gaussian kernel, bandwidth a quarter of the years and at least 3."""
    n=x.shape[-1]; b=max(3,int(np.floor(.25*n+.5))); i=np.arange(n); w=np.exp(-(i[:,None]-i[None])**2/(2*b*b)); return x-x@(w/w.sum(1,keepdims=True)).T

def rise_of_memory(r):
    """Kendall's tau-b between the lag-1 autocorrelation in sliding windows of half the series and time; nan under three windows."""
    n=r.shape[-1]; w=max(5,n//2); v=np.lib.stride_tricks.sliding_window_view(r,w,axis=-1); d=v-v.mean(-1,keepdims=True); s=(d**2).sum(-1)
    a=np.where(s>1e-12*np.maximum((v**2).sum(-1),1e-300),(d[...,:-1]*d[...,1:]).sum(-1)/np.where(s>0,s,1),np.nan); i,j=np.triu_indices(a.shape[-1],1)
    sign=np.sign(a[...,j]-a[...,i]); k=np.isfinite(sign); up=np.where(k,sign,0).sum(-1); pairs=k.sum(-1); untied=(k&(sign!=0)).sum(-1)
    with np.errstate(invalid="ignore",divide="ignore"): return np.where(np.isfinite(a).sum(-1)>=3,up/np.sqrt(pairs*untied.astype(float)),np.nan)

def slowing_down(x,g):
    """R4, general specification 8.3: does the memory of detrended pumping rise more than in 95% of made-up series with the
    same memory? Ten years or more without a gap, from the first on record; otherwise no answer."""
    known=np.flatnonzero(np.isfinite(x))
    if not len(known): return np.nan
    x=x[known[0]:]; n=len(x)
    if n<R4_YEARS or not np.isfinite(x).all() or np.ptp(x)==0: return np.nan
    r=smooth_away(x[None])[0]; seen=rise_of_memory(r)
    if not np.isfinite(seen): return np.nan
    d=r-r.mean(); phi=float(np.clip((d[:-1]*d[1:]).sum()/(d**2).sum(),-.99,.99)); sd=r.std(); got=np.zeros(0)
    for _ in range(20):
        z=g.standard_normal((SURROGATES,n)); y=np.empty_like(z); y[:,0]=z[:,0]
        for i in range(1,n): y[:,i]=phi*y[:,i-1]+np.sqrt(1-phi**2)*z[:,i]
        t=rise_of_memory(smooth_away(sd*y)); got=np.r_[got,t[np.isfinite(t)]][:SURROGATES]
        if len(got)==SURROGATES: return float(seen>np.sort(got)[int(.95*SURROGATES)-1])
    return np.nan

def forecasts(p,draws=DRAWS,rerun="main",corrected=None,with_R4=True):
    """Warnings of the five forecasters (R4 is left out of the reruns, which do not read it), the outcome, whether pumping has changed, and whether the year is strictly historical.

    A forecast of year t reads Januaries up to t and pumping up to t - 1, from the latest dated copy made by the end of t
    where there is one, and otherwise from the corrected reports."""
    h=p.level-p.bed[:,None]; B=len(h); years=forecast_years(p); C=len(years); feet=np.pi*p.radius**2*ACRES
    members=block_members(p.xy,p.points,p.radius); book={}
    def use(t):
        made=[k for k,(y,_) in enumerate(p.copies) if y<=t and np.isfinite(p.copies[k][1][:,t-1-p.first]).any()]; k=max(made,key=lambda k:p.copies[k][0]) if made else -1
        if k not in book:
            q=(p.q if corrected is None else corrected) if k<0 else p.copies[k][1]; raw,full,_=block_use(members,p.points,dict(q=q,force=p.force),B); book[k]=(raw/feet,full/feet)
        return (*book[k],k>=0)
    flag=np.full((len(NAMES),B,C),np.nan); y=np.full((B,C),np.nan); moved=y.copy(); open_=np.zeros((B,C),bool); dated=np.zeros(C,bool)
    on_time=may_be_forecast(p.since,years)
    for j,t in enumerate(years):
        c=t-p.first; raw,full,dated[j]=use(t); hh=h[:,:c+1]; raw,full=raw[:,:c],full[:,:c]
        z=np.stack([stream(n,t,rerun).standard_normal((3,draws)) for n in p.name]); u=np.stack([stream(n,t,rerun,"u").random(draws) for n in p.name])
        S=np.clip(p.s_mean[:,c,None]+p.s_error[:,c,None]*z[:,0],.01,.45)
        f=fit(hh,raw,p.sigma,(u,z[:,1]),draws=draws,minimum=LEAST,s_draws=S)
        a=tracker(bridge(hh),full,f["S"],f["E"],floor=p.floor)["tracker"]["flag"]
        ok=on_time[:,j]&entered(hh,full)[:,-1]&risk_set(hh,full,p.floor)[:,-1]&np.isfinite(hh[:,-1])&np.isfinite(full[:,-1])
        for i,v in enumerate((a,trend(hh,False,p.floor)["flag"],trend(hh,True,p.floor)["flag"],region_warning(hh[:,-1],p.floor,p.district))): flag[i,:,j]=np.where(ok,v,np.nan)
        if with_R4:
            for i in np.flatnonzero(ok): flag[4,i,j]=slowing_down(full[i],stream(p.name[i],t,"R4"))
        y[:,j]=np.where(ok,outcomes(h,c,p.floor),np.nan); moved[:,j]=np.where(ok,changing(full)[0],np.nan); open_[:,j]=ok
    return dict(flag=flag,y=y,moved=moved,open=open_,years=years,dated=dated,h=h)

# ------------------------------------------------------------------ collapses and separate events
def collapses(h,floor):
    """(site, column of the first January) of every collapse: two known Januaries in a row at or below the floor.
    Another one counts only after two Januaries in a row above it. A site below at its first reading has not collapsed on record."""
    out=[]
    for i,(x,f) in enumerate(zip(h,floor)):
        known=np.flatnonzero(np.isfinite(x)); down=bool(len(known) and x[known[0]]<=f)
        for a in range(len(x)-1):
            v,w=x[a],x[a+1]
            if not (np.isfinite(v) and np.isfinite(w)): continue
            if v>f and w>f: down=False
            elif v<=f and w<=f and not down: out.append((i,a)); down=True
    return out

def on_course(x,floor,at):
    """Would a straight line through the five Januaries up to column `at` reach the floor within five years? None where it cannot be read."""
    v=x[max(0,at-COURSE_YEARS+1):at+1]
    if at<0 or not len(v) or not np.isfinite(v[-1]) or np.isfinite(v).sum()<COURSE_KNOWN: return None
    slope,level=theil(v[None]); return bool(v[-1]<=floor or (level[0]+slope[0]*np.arange(1,HORIZON+1)<=floor).any())

def join(n,links):
    """Labels after joining along chains."""
    lab=list(range(n))
    def root(a):
        while lab[a]!=a: a=lab[a]
        return a
    for a,b in links: lab[root(a)]=root(b)
    return np.unique([root(a) for a in range(n)],return_inverse=True)[1] if n else np.zeros(0,int)

def events(p,h,found):
    """The event of each collapse: (ruled count, strictest, largest), protocol section 6. Reads levels and rainfall alone."""
    n=len(found); dry=[None]*n; own=np.zeros(n,bool)
    for k,(i,a) in enumerate(found):
        J=p.first+a; dry[k]=next((d for d in p.droughts if d[0]==p.division[i] and d[1]+1<=J<=d[2]+1),None)
        own[k]=dry[k] is None or on_course(h[i],p.floor[i],dry[k][1]-p.first) is True
    pairs=[(a,b) for a in range(n) for b in range(a)]
    drought=[(a,b) for a,b in pairs if not own[a] and not own[b] and dry[a]==dry[b]]
    miles=lambda a,b:float(np.hypot(*(p.xy[found[a][0]]-p.xy[found[b][0]])))
    beside=[(a,b) for a,b in pairs if own[a] and own[b] and miles(a,b)<=p.range_miles and abs(found[a][1]-found[b][1])<=NEAR_YEARS]
    same=[(a,b) for a,b in pairs if dry[a] is not None and dry[a]==dry[b]]
    return join(n,drought+beside),join(n,drought+beside+same),join(n,drought)

# ------------------------------------------------------------------ stage 3: the counts
def requirement():
    return {float(s):v for s,v in json.loads(NEED.read_text())["decisions"]["requirement"].items()}

def meets(need,sites,hit,n_events,low,high):
    """Is the requirement met at every run share that the share of changing forecasts could stand at? `low` and `high` differ
    where some forecasts have no known status. Nothing is read outside the run shares, 5 to 50%."""
    if n_events<MIN_EVENTS or not (min(SHARES)<=low<=high<=max(SHARES)): return False
    use={max(s for s in SHARES if s<=low),min(s for s in SHARES if s>=high)}|{s for s in SHARES if low<=s<=high}
    return all(any(r["B"]<=sites and r["D"]<=hit and r["G"]<=n_events for r in need[s]) for s in use)

def counts(p,f):
    """Totals alone. Of the forecasts it reads only whether one was made, never what it said."""
    made=np.isfinite(f["flag"][0])&np.isfinite(f["y"]); found=collapses(f["h"],p.floor)
    counted=[(i,a) for i,a in found if any(made[i,j] and 1<=p.first+a-t<=HORIZON for j,t in enumerate(f["years"]))]
    ruled,strict,largest=events(p,f["h"],counted); firsts={}
    for k,(i,a) in enumerate(counted): firsts.setdefault(i,k)
    k=list(firsts.values()); n=int(made.sum()); m=f["moved"][made]; low=float((m==1).sum()/max(n,1)); high=low+float(np.isnan(m).sum()/max(n,1))
    sites=int(made.any(1).sum()); n_events=len(set(ruled[k]))
    return dict(sites=sites,sites_that_collapse=len(k),collapses=len(counted),separate_events=n_events,strictest_count=len(set(strict[k])),largest_count=len(set(largest[k])),
        forecasts=n,forecasts_open_but_not_made=int((f["open"]&~made).sum()),share_changing=round(low,4),share_changing_at_most=round(high,4),share_inactive=round(float((m==2).sum()/max(n,1)),4),
        left_out=p.left_out,go_ahead=meets(requirement(),sites,len(k),n_events,low,high))

# ------------------------------------------------------------------ stage 4: scores
def tallies(flag,y,use):
    """Per site: hits, collapses, false alarms, quiet cases."""
    return np.stack([(use&(y==1)&(flag==1)).sum(1),(use&(y==1)).sum(1),(use&(y==0)&(flag==1)).sum(1),(use&(y==0)).sum(1)],-1).astype(float)

def J(c):
    with np.errstate(invalid="ignore",divide="ignore"): return c[...,0]/c[...,1]-c[...,2]/c[...,3]

def squares_of(xy,side):
    """The four grids: as they stand, and moved by half a side east, north and both. Lower edges belong to a square."""
    out=[]
    for east,north in ((0,0),(.5,0),(0,.5),(.5,.5)):
        c=np.floor(xy/side-[east,north]).astype(int); out.append(np.unique(c,axis=0,return_inverse=True)[1].ravel())
    return out

def interval(xy,side,parts,resamples=RESAMPLES):
    """95% intervals of statistics of J, whole squares drawn, widest ends over the four grids.
    parts: {name: list of per-site tallies}; one entry gives J, two give the first less the second.
    The same draws serve every part. A draw without a collapse or without a quiet case takes J = 0 for all, and is counted."""
    ends={k:[] for k in parts}; fewest=10**9; empty=0; any_=sum(x[0][:,1]+x[0][:,3] for x in parts.values())>0
    for n,grid in enumerate(squares_of(xy[any_],side)):
        m=grid.max()+1; fewest=min(fewest,m); W=stream("squares",n).multinomial(m,np.full(m,1/m),resamples).astype(float)
        for k,x in parts.items():
            j=[J(W@np.stack([np.bincount(grid,c[any_][:,a],m) for a in range(4)],1)) for c in x]; bad=np.any(~np.isfinite(j),0); empty=max(empty,int(bad.sum()))
            d=np.where(bad,0,j[0]-(j[1] if len(j)>1 else 0)); ends[k].append(np.percentile(d,[2.5,97.5]))
    return {k:(min(e[0] for e in v),max(e[1] for e in v)) for k,v in ends.items()},int(fewest),empty

def leads(f):
    """The tracker's J less that of each comparator, on the site-years both can score; nan without a collapse and a quiet case."""
    y=f["y"]; out={}
    for i,n in enumerate(NAMES[1:],1):
        use=np.isfinite(f["flag"][0])&np.isfinite(f["flag"][i])&np.isfinite(y); a,b=(tallies(f["flag"][k],y,use) for k in (0,i)); out[n]=(float(J(a.sum(0))),float(J(b.sum(0))),a,b)
    return out

def rerun_check(pairs):
    """Protocol 4.5: leads over R7 and R7L in every rerun. Passed if both lower medians are above zero, fired if either
    upper median is zero or less, and otherwise not evaluable. A lead that is undefined takes -2 below and +2 above."""
    x=np.asarray(pairs,float)
    if x.ndim!=2 or not len(x): return "not evaluable"
    low,high=np.median(np.where(np.isfinite(x),x,-2),0),np.median(np.where(np.isfinite(x),x,2),0)
    return "passed" if (low>0).all() else "fired" if (high<=0).any() else "not evaluable"

def verdict(p,f,c,pumping=None,bedrock=None,resamples=RESAMPLES):
    """Protocol section 8, in its order: not enough evidence, fail, incomplete, pass."""
    if not c["go_ahead"]: return dict(verdict="not enough evidence",counts=c)       # nothing is scored
    y=f["y"]; use=np.isfinite(f["flag"][0])&np.isfinite(y); own=tallies(f["flag"][0],y,use); t=own.sum(0); both=t[1]>0 and t[3]>0
    S,F=(t[0]/t[1],t[2]/t[3]) if both else (np.nan,np.nan); L=leads(f)
    ends,fewest,empty=interval(p.xy,p.side,{"tracker":[own],**{n:[a,b] for n,(_,_,a,b) in L.items()}},resamples)
    enough=both and fewest>=LEAST_SQUARES; none="not evaluable"; say=lambda ok,bad:none if not ok else "fired" if bad else "passed"
    checks=dict(R1=say(enough,ends["tracker"][0]<=0),R2=say(both,S<.5),R3=say(both,F>.3),R6=none,
        **{n:say(np.isfinite([a,b]).all(),b>=a) for n,(a,b,_,_) in L.items()},pumping_corrections=rerun_check(pumping if pumping is not None else []),bedrock=rerun_check(bedrock if bedrock is not None else []))
    fired=[k for k,v in checks.items() if v=="fired"]; open_=[k for k,v in checks.items() if v==none]
    r=lambda x:None if not np.isfinite(x) else round(float(x),4)
    return dict(verdict="fail" if fired else "incomplete" if open_ else "pass",fired=fired,not_evaluable=open_,checks=checks,counts=c,hit_rate=r(S),false_alarm_rate=r(F),tracker=r(S-F),tracker_interval=[r(x) for x in ends["tracker"]],
        comparators={n:dict(tracker_on_the_same=r(a),score=r(b),lead=r(a-b),interval=[r(x) for x in ends[n]],wording="outperformed" if enough and ends[n][0]>0 else "scored above" if a>b else "did not score above") for n,(a,b,_,_) in L.items()},
        squares=fewest,interval_may_be_too_narrow=bool(2*p.range_miles>p.side or 4*p.radius>p.side),resamples_without_a_collapse_or_quiet_case=empty)

# ------------------------------------------------------------------ the disturbed reruns
def states(q,force):
    """0 an amount, 1 a zero, 2 missing, -1 not in force: the order of calibration.STATES."""
    return np.where(~force,-1,np.where(~np.isfinite(q),2,np.where(q>0,0,1)))

def disturb_reports(q,force,donors,g):
    """Protocol 4.5: every corrected right-year put back, with twice the correction measured in the dated copies.

    donors: early and late, each rights by years (nan missing), and `there`, where both copies hold a report or its absence.
    An amount is divided by r^2, r being the donor's late figure over its early one. A change of state is taken from the
    first donor, or else from the second, so that one found in 10% of reports occurs in 19%. Each right keeps its two donors
    for all its years; where a donor has no year of the same late state, one is drawn from all that have."""
    early,late,there=donors["early"],donors["late"],donors["there"]; se,sl=(states(x,there) for x in (early,late)); s=states(q,force); R,T=q.shape
    who=g.integers(0,len(late),(2,R)); out=q.copy()
    def usual(x):
        k=np.isfinite(x)&(x>0); n=k.sum(1); return np.divide(np.where(k,x,0).sum(1),n,out=np.full(len(x),np.nan),where=n>0)
    mine,theirs=usual(q),usual(late); row=np.tile(who[:,:,None],(1,1,T)); col=np.tile(np.arange(T),(2,R,1))
    for state in range(3):
        pool=np.argwhere(sl==state); need=(s==state)[None]&(sl[row,col]!=state)
        if len(pool) and need.any(): k=pool[g.integers(0,len(pool),int(need.sum()))]; row[need],col[need]=k[:,0],k[:,1]
        elif need.any(): row[need]=-1                                        # no donor of this state anywhere: left as it is
    has=row>=0; a=np.where(has,se[row,col],-9); change=has&(a!=s[None])&(s>=0)[None]
    pick=np.where(change[0],0,np.where(change[1],1,-1)); i,j=np.nonzero(pick>=0); d,e=row[pick[i,j],i,j],col[pick[i,j],i,j]; to=se[d,e]
    scale=np.where(np.isfinite(mine[i]),mine[i],theirs[d])/theirs[d]; amount=early[d,e]*np.where(np.isfinite(scale),scale,1)
    out[i,j]=np.where(to==0,amount,np.where(to==1,0.,np.nan))
    i,j=np.nonzero((pick<0)&(s==0)&has[0]); d,e=row[0,i,j],col[0,i,j]; r=late[d,e]/early[d,e]; out[i,j]=q[i,j]/r**2
    return out

def donors_from(p):
    """Each right-year of the dated copies, earliest against latest."""
    if len(p.copies)<2: return None
    c=sorted(p.copies,key=lambda x:x[0]); T=p.q.shape[1]; held=np.array([[y>p.first+t for t in range(T)] for y,_ in c])     # a copy made in year y holds the years before it
    a=held.argmax(0); two=held.sum(0)>=2; early=np.stack([c[k][1][:,t] for t,k in enumerate(a)],1); late=c[-1][1]
    return dict(early=early,late=late,there=p.force&two[None])

def disturb_bedrock(p,errors,g,by_square=False):
    """Protocol 5: the height of the rock in a log less that on the map, drawn for each site and added to its map for all years."""
    n=len(p.name); k=squares_of(p.xy,p.side)[0] if by_square else np.arange(n); e=g.choice(np.asarray(errors,float),k.max()+1)[k]
    return replace(p,bed=p.bed+e)

def rerun_leads(p,kind,which,errors=None,draws=DRAWS):
    """Leads over R7 and R7L in the reruns numbered in `which`; pieces run apart and are then put together."""
    out=[]; donors=donors_from(p) if kind=="pumping" else None
    if kind=="pumping" and donors is None: return out
    for n in which:
        g=stream("rerun",kind,n)
        f=forecasts(p,draws,f"pumping {n}",disturb_reports(p.q,p.force,donors,g),False) if kind=="pumping" else forecasts(disturb_bedrock(p,errors,g,kind=="bedrock by square"),draws,f"{kind} {n}",None,False)
        L=leads(f); out.append([L["R7"][0]-L["R7"][1],L["R7L"][0]-L["R7L"][1]])
    return out
