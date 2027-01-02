"""The registered test, from histories to a verdict. Registration protocol, draft 13, sections 3 and 4.5 to 8.

Not registered, and tried on made-up places only. It reads no file: converters from the agencies' tables will hand it
one Place, once their layouts are known. Two stages, in this order:
  stage_three(p)          sites, collapses, separate events and changing forecasts, without any warning, and a seal
  stage_four(p,sealed)    refused unless the seal fits the same inputs, code and settings and the counts meet the requirement
Every step takes its sites from one list (`keep`), and its floors and dates from src/site_floors.py.

Still to write: R6, which needs the dated list of official instruments (until then it is reported as not evaluable, and no
verdict can be better than "incomplete"). The reports beside the verdict are in src/beside.py.
Each January's level carries its own measurement error, from its accuracy code (`errors_of`). The error of each code is a
setting of the registration, and is not filled in until the Survey's own list of codes is at hand.
"""
from __future__ import annotations
import ast, hashlib, importlib, json, platform
from dataclasses import dataclass, field, fields, replace
from pathlib import Path
import numpy as np, scipy
from calibration import ACRES, STATES, block_members, block_use, distances
from final_rules import bridge
from materials import TOGETHER, VALUE, WIDE, drawn
from site_floors import may_be_forecast
from well_model import changing, fit, outcomes, risk_set, theil, tracker, trend
from well_power import MIN_EVENTS, SHARES

SEED=20261218; DRAWS=500; LEAST=8; FIRST_FORECAST=1998; HORIZON=5; RESAMPLES=10000; RERUNS=500
LEAST_SQUARES=20; NEAR_YEARS=2; COURSE_YEARS=5; COURSE_KNOWN=3; LEAST_OTHERS=3; LEAST_SILENT=10; AHEAD=3; THIRDS=3; LEAST_DONORS=200; MOST_UNSUPPORTED=.025; USUAL_YEARS=5
NAMES=("tracker","R7","R7L","R5","R4"); SURROGATES=1000; R4_YEARS=10; NEED=Path(__file__).resolve().parents[1]/"data/simulation/well_site_count.json"

REGISTERED=Path(__file__).resolve().parents[1]/"data/registration/recipe.json"      # written at registration: the mark of the code and settings that were registered
REACHING=THIRDS; FASTER=THIRDS+1      # kinds of future beyond the thirds of the fall

@dataclass
class Copy:
    """One dated copy of the pumping reports. A report that was missing is covered; a year, right or district that the copy does not hold is not."""
    year: int                   # the year in which it was made
    q: np.ndarray               # rights by years, nan where a report was missing
    force: np.ndarray           # in force, as this copy has it
    covered: np.ndarray         # rights by years: the copy says something of this right and year, be it only that no report came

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
    holds: object = None        # sites by Januaries by entries of src/materials.py: the share of each material in the ground that s_mean was read from; all zero where no log stands behind it
    droughts: tuple = ()        # (division, first dry year, last dry year)
    range_miles: float = 50.
    side: float = 36.
    sigma: object = .1          # measurement error in feet: one for all, or sites by Januaries, from errors_of
    copies: tuple = ()          # dated copies of the reports, each a Copy
    ground: object = None       # (change of the rock at each site) -> s_mean, s_error, floor, since, from the logs: src/ground.py
    rock_errors: object = None  # calibration: height of the rock in a log less that on the map, one figure for each log; what the bedrock check draws from
    fill: bool = True           # calibration, section 3: may missing reports be filled in?
    bridged: bool = True        # may a single missing January be bridged in the ledger? False in the run beside the result
    table: object = None        # a rerun's fixed value for each entry of src/materials.py, in place of a draw in every draw; None in the headline
    left_out: dict = field(default_factory=dict)

def problems(p):
    """What is wrong with a Place, in words. Nothing is guessed: a bad table stops the run."""
    B,N=p.level.shape; R,T=p.q.shape; r=np.asarray(p.points["right"]); w=np.asarray(p.points["share"],float); bad=[]
    def need(ok,text):
        if not ok: bad.append(text)
    need(T==N-1 and p.force.shape==p.q.shape and all(np.shape(getattr(p,k))[0]==B for k in ("name","xy","division","district","bed","floor","since")) and all(np.shape(getattr(p,k))==(B,N) for k in ("s_mean","s_error")) and (p.holds is None or np.shape(p.holds)==(B,N,len(VALUE))),"tables of different sizes")
    need(np.isfinite(p.radius) and p.radius>0 and np.isfinite(p.side) and p.side>0 and np.isfinite(p.range_miles) and p.range_miles>=0,"a distance that is none"); need(r.ndim==1 and (not len(r) or r.dtype.kind in "iu") and w.shape==(len(r),T),"points that are no table of rights by years")
    if bad: return bad
    need(len(set(p.name))==B,"a site is listed twice"); need(not np.isinf(p.level).any() and not np.isinf(p.q).any(),"a level or a report without end")
    need(np.isfinite(p.xy).all() and np.isfinite(p.points["xy"]).all(),"a place without coordinates"); need(not (p.q<0).any(),"a report below zero")
    need(p.force.dtype==bool,"in force is neither yes nor no"); need(not np.isfinite(p.q[~p.force]).any(),"a report of a right not in force")
    s=np.asarray(p.since,float); need(np.isfinite(s).all() and (s==np.round(s)).all() and ((s==-1)|((s>=1900)&(s<=2100))).all(),"a date that is no calendar year")
    need(len(r)==len(w)==len(p.points["xy"]) and (not len(r) or (r.min()>=0 and r.max()<R)),"a point without its right")
    if not bad:
        total=np.stack([np.bincount(r,w[:,t],R) for t in range(T)],1); need((w>=0).all() and ((abs(total-1)<1e-9)|(total==0)).all(),"shares of a right's points that do not add up to one"); need(not ((total==0)&p.force&(p.q>0)).any(),"a report without a point to assign it to")
    e=np.broadcast_to(np.asarray(p.sigma,float),p.level.shape); need((np.isfinite(e)&(e>0))[np.isfinite(p.level)].all(),"a level without a measurement error above zero")
    s,e=np.asarray(p.s_mean,float),np.asarray(p.s_error,float); k=np.isfinite(s); need((s[k]>0).all() and (s[k]<1).all() and not np.isinf(s).any(),"a yield that is no share of the ground"); need((np.isfinite(e[k])&(e[k]>=0)).all(),"a yield without an error, or with one below zero")
    if p.table is not None: need(np.shape(p.table)==VALUE.shape and np.isfinite(np.asarray(p.table,float)).all() and p.holds is not None,"a table of other values that fits no material")
    if p.holds is not None:
        total=p.holds.sum(2); need((abs(total-1)<1e-6)[k].all() and not (total>0)[~k].any(),"a yield without its materials, or materials without a yield"); need((p.holds>=0).all() and ((abs(total-1)<1e-6)|(total==0)).all(),"shares of materials that do not add up to one"); k=(total>0)&np.isfinite(p.s_mean); need((abs(p.holds@VALUE-p.s_mean)[k]<1e-6).all(),"a yield that is not that of its materials")
    placed=np.stack([np.bincount(r,w[:,t],R) for t in range(T)],1)>0 if not bad else np.ones(p.q.shape,bool)
    for c in p.copies: need(c.q.shape==placed.shape and c.force.shape==placed.shape and c.covered.shape==placed.shape and not (c.covered&c.force&(c.q>0)&~placed).any(),f"the copy of {c.year} holds a report without a point to assign it to")
    for c in p.copies: need(c.q.shape==c.force.shape==c.covered.shape==p.q.shape and not (c.q<0).any() and not np.isfinite(c.q[~(c.covered&c.force)]).any() and not c.covered[:,np.arange(T)+p.first>=c.year].any(),f"the copy of {c.year} contradicts itself")
    need(len({c.year for c in p.copies})==len(p.copies),"two copies of one year")
    if p.rock_errors is not None: need(np.ndim(p.rock_errors)==1 and len(p.rock_errors)>0 and np.isfinite(np.asarray(p.rock_errors,float)).all(),"errors of the rock that are no list of heights")
    return bad

def keep(p):
    """The one list of sites: those with a floor and the year since which it is known. Nothing later sees the others."""
    bad=problems(p)
    if bad: raise ValueError("; ".join(bad))
    k=np.isfinite(p.floor)&(p.floor>0)&(p.since>=0)&np.isfinite(p.bed)
    out=dict(without_floor_or_need=int((~(np.isfinite(p.floor)&(p.floor>0)&(p.since>=0))).sum()),without_bedrock=int((~np.isfinite(p.bed)).sum()))
    cut={f:getattr(p,f)[k] for f in ("name","xy","division","district","level","bed","floor","since","s_mean","s_error")}
    if p.holds is not None: cut["holds"]=p.holds[k]
    if np.ndim(p.sigma): cut["sigma"]=p.sigma[k]
    if p.ground is not None:
        def ground(change,old=p.ground):                                     # the same sites as the list
            e=np.zeros(len(k)); e[k]=change; return {n:v[k] for n,v in old(e).items()}
        if getattr(p.ground,"mark",""): ground.mark=p.ground.mark+hashlib.sha256(k.tobytes()).hexdigest()          # a ground that does not say what it was made from stays one that does not
        cut["ground"]=ground
    placed=np.stack([np.bincount(np.asarray(p.points["right"]),p.points["share"][:,t],len(p.q)) for t in range(p.q.shape[1])],1)>0; now=p.force&~np.isfinite(p.q)&~placed; once=np.zeros(p.q.shape,bool)          # nobody can say which block they belong to
    for c in p.copies: once|=c.covered&c.force&~np.isfinite(c.q)&~placed
    out["right_years_without_a_report_or_a_place"]=int(now.sum()); out["the_same_in_a_dated_copy_alone"]=int((once&~now).sum())          # as of a right that is gone today; each right-year once, however many copies hold it
    return replace(p,**cut,left_out=out)

def ready(p):
    """Every way into the test goes through here: a whole Place, of sites on the one list alone, whose ground gives at no change of the rock just what the headline reads."""
    bad=problems(p)
    if not bad and not (np.isfinite(p.floor)&(p.floor>0)&(np.asarray(p.since)>=0)&np.isfinite(p.bed)).all(): bad=["a site that is not on the list; src/scoring.py keep makes it"]
    if not bad and p.ground is not None:
        g=p.ground(np.zeros(len(p.name))); want={"s_mean","s_error","floor","since"}|({"holds"} if p.holds is not None else set())
        if set(g)!=want: bad.append(f"the ground gives {sorted(g)} where {sorted(want)} are read"); g={}
        for k,v in g.items():
            x=getattr(p,k); ok=x is not None and np.shape(x)==np.shape(v) and np.allclose(np.asarray(x,float),np.asarray(v,float),rtol=0,atol=1e-9,equal_nan=True)
            if not ok: bad.append(f"the ground as it stands gives another {k} than the headline reads")
    if bad: raise ValueError("; ".join(bad))

def errors_of(codes,table):
    """Measurement error in feet of each level, from its accuracy code. A level without a code takes the largest error of
    the table, since nothing vouches for it. A code that the table does not know stops the run."""
    codes=np.asarray(codes,object); blank=np.array([c is None or c!=c or str(c).strip()=="" for c in codes.ravel()],bool).reshape(codes.shape)       # c != c: not a number, one way of leaving a cell empty
    unknown=sorted({str(c).strip() for c in codes[~blank]}-set(table))
    if unknown: raise ValueError(f"accuracy codes without an error: {unknown}")
    if not table or not all(np.isfinite(v) and v>0 for v in table.values()): raise ValueError("every code needs an error above zero")
    out=np.full(codes.shape,max(table.values()),float); out[~blank]=[table[str(c).strip()] for c in codes[~blank]]; return out

# ------------------------------------------------------------------ forecasts
def stream(*names):
    """A random stream of its own for each site and year, so that no result hangs on the order of work. Headline and reruns
    draw the same numbers for the same site and year: what differs between them is what was disturbed, never the luck of a draw."""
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
    other reference sites. Regions with fewer than three other sites are pooled by adding up their sites. h: nan at a site
    whose need or floor is not known yet, which is no reference site before that year."""
    seen=np.isfinite(h); low=seen&(h<=floor); out=np.full(len(h),np.nan)
    n={d:seen[district==d].sum() for d in np.unique(district)}
    for i in range(len(h)):
        others=lambda d:n[d]-(seen[i] and district[i]==d)
        small={d for d in n if others(d)<LEAST_OTHERS}; mine=small if district[i] in small else {district[i]}
        a=np.isin(district,list(mine)); a[i]=False; b=~np.isin(district,list(mine)); b[i]=False
        x,y=seen[a].sum(),seen[b].sum()
        if x>=LEAST_OTHERS and y>0: out[i]=float(low[a].sum()/x>low[b].sum()/y)       # no other site to compare with: no answer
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

def held_by(p,c,members):
    """Blocks by years: does this copy hold every right-year of the block from the first year on? Only then is it read there.
    A right-year is looked for if today's record or any dated copy has it in force: a right that is gone today was pumping once."""
    ever=np.any([p.force,*(x.force&x.covered for x in p.copies)],0); s,at=members; r=p.points["right"][at]; gap=(p.points["share"][at]>0)&(ever[r]&~c.covered[r]); B=len(p.name)
    return np.cumsum(np.stack([np.bincount(s,gap[:,t],B) for t in range(p.q.shape[1])],1),1)==0

LOST=("need or floor not known yet","record too short","no level in the forecast January","no pumping for the last year","at or below the floor, or not recovered","warning cannot be computed","outcome not known")

def yields(p,c,z):
    """Specific yield, sites by draws, for a forecast that may read the logs of column c. The value of each material is drawn once in each
    draw, the same for every site that holds it, every year and every rerun (protocol 4.4); the error of reading a site from logs is its own.
    In a rerun with another table (p.table) every draw reads that one table, and only the site's own error is left to vary."""
    S=p.s_mean[:,c,None]+p.s_error[:,c,None]*z
    if p.holds is not None: S=S+p.holds[:,c]@((drawn(z.shape[1],stream) if p.table is None else np.asarray(p.table,float)[:,None])-VALUE[:,None])
    return np.clip(S,.01,.45)

def forecasts(p,draws=DRAWS,corrected=None,with_R4=True,shares=None):
    """Warnings of the five forecasters (R4 is left out of the reruns, which do not read it), the outcome, whether pumping has
    changed, whether the pumping read was that of a dated copy, and why a forecast was lost.

    A forecast of year t reads Januaries up to t and pumping up to t - 1. For each block, the latest dated copy made by the end
    of t that holds all its reports up to t - 1 is read as a whole; where there is none, the corrected reports are, as a whole.
    corrected, shares: in a rerun, other corrected reports, and how each is divided among its points; the dated copies keep their own."""
    h=p.level-p.bed[:,None]; B=len(h); years=forecast_years(p) if B else np.zeros(0,int); C=len(years); feet=np.pi*p.radius**2*ACRES
    flag=np.full((len(NAMES),B,C),np.nan); y=np.full((B,C),np.nan); moved=y.copy(); open_=np.zeros((B,C),bool); dated=open_.copy(); lost=np.full((B,C),-1); filled=open_.copy()
    out=dict(flag=flag,y=y,moved=moved,open=open_,years=years,dated=dated,filled=filled,lost=lost,h=h)
    if not B or not C: return out
    members=block_members(p.xy,p.points,p.radius); book={}; copies=sorted(p.copies,key=lambda c:c.year)
    def read(k):
        if k not in book:
            q,force=((p.q if corrected is None else corrected),p.force) if k<0 else (copies[k].q,copies[k].force)
            raw,full,_=block_use(members,p.points if k>=0 or shares is None else dict(p.points,share=shares),dict(q=q,force=force),B); full=full if p.fill else raw; book[k]=(raw/feet,full/feet,None if k<0 else held_by(p,copies[k],members))
        return book[k]
    def use(t):
        c=t-p.first; raw,full,_=read(-1); at=np.full(B,-1)
        for k,v in enumerate(copies):
            if v.year<=t:
                a,b,held=read(k); here=held[:,c-1]; raw=np.where(here[:,None],a,raw); full=np.where(here[:,None],b,full); at[here]=k
        return raw,full,at>=0
    on_time=may_be_forecast(p.since,years)
    for j,t in enumerate(years):
        c=t-p.first; raw,full,dated[:,j]=use(t); hh=h[:,:c+1]; raw,full=raw[:,:c],full[:,:c]; filled[:,j]=(np.isfinite(full)&~np.isfinite(raw)).any(1)
        z=np.stack([stream(n,t).standard_normal((3,draws)) for n in p.name]); u=np.stack([stream(n,t,"u").random(draws) for n in p.name])
        S=yields(p,c,z[:,0])
        # Filled-in years enter the fit of renewal (ruled December 27); a bridged January serves the ledger alone.
        f=fit(hh,full,p.sigma[:,:c+1] if np.ndim(p.sigma) else p.sigma,(u,z[:,1]),draws=draws,minimum=LEAST,s_draws=S)
        a=tracker(bridge(hh) if p.bridged else hh,full,f["S"],f["E"],floor=p.floor)["tracker"]["flag"]
        steps=(~on_time[:,j],~entered(hh,full)[:,-1],~np.isfinite(hh[:,-1]),~np.isfinite(full[:,-1]),~risk_set(hh,full,p.floor)[:,-1]); ok=~np.any(steps,0)
        near=np.where(on_time[:,j],hh[:,-1],np.nan)                          # reference sites of R5: need and floor known by now
        for i,v in enumerate((a,trend(hh,False,p.floor)["flag"],trend(hh,True,p.floor)["flag"],region_warning(near,p.floor,p.district))): flag[i,:,j]=np.where(ok,v,np.nan)
        if with_R4:
            for i in np.flatnonzero(ok): flag[4,i,j]=slowing_down(full[i],stream(p.name[i],t,"R4"))
        y[:,j]=np.where(ok,outcomes(h,c,p.floor),np.nan); moved[:,j]=np.where(ok,changing(full)[0],np.nan); open_[:,j]=ok
        for k,x in reversed(list(enumerate((*steps,~np.isfinite(flag[0,:,j]),~np.isfinite(y[:,j]))))): lost[x,j]=k          # the first reason counts
    return out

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

def between(m):
    """Lowest and highest share of changing forecasts, those of unknown status taken as unchanged and as changed."""
    n=max(len(m),1); low=float((m==1).sum()/n); return low,low+float(np.isnan(m).sum()/n)

def counts(p,f):
    """Totals alone. Of the forecasts it reads only whether one was made, never what it said."""
    made=np.isfinite(f["flag"][0])&np.isfinite(f["y"]); found=collapses(f["h"],p.floor)
    counted=[(i,a) for i,a in found if any(made[i,j] and 1<=p.first+a-t<=HORIZON for j,t in enumerate(f["years"]))]
    ruled,strict,largest=events(p,f["h"],counted); firsts={}
    for k,(i,a) in enumerate(counted): firsts.setdefault(i,k)
    k=list(firsts.values()); n=int(made.sum()); m=f["moved"][made]; low,high=between(m); r4=lambda x:[round(v,4) for v in x]; part=lambda k:r4(between(f["moved"][k])) if k.any() else None        # no case, no share
    sites=int(made.any(1).sum()); n_events=len(set(ruled[k])); alone=events(p,f["h"],[counted[a] for a in k])[0]
    return dict(sites=sites,sites_that_collapse=len(k),collapses=len(counted),separate_events=n_events,strictest_count=len(set(strict[k])),largest_count=len(set(largest[k])),
        events_of_first_collapses_alone=len(set(alone)),forecasts=n,forecasts_open_but_not_made=int((f["open"]&~made).sum()),share_changing=round(low,4),share_changing_at_most=round(high,4),share_inactive=round(float((m==2).sum()/max(n,1)),4),
        forecasts_by_status=dict(changing=int((m==1).sum()),steady=int((m==0).sum()),inactive=int((m==2).sum()),unknown=int(np.isnan(m).sum())),
        share_changing_before_collapses=part(made&(f["y"]==1)),share_changing_in_quiet_cases=part(made&(f["y"]==0)),
        forecasts_lost={w:int((f["lost"]==a).sum()) for a,w in enumerate(LOST)},forecasts_from_dated_pumping=int((made&f["dated"]).sum()),forecasts_with_a_filled_in_year=int((made&f["filled"]).sum()),
        left_out=p.left_out,go_ahead=bool(n and meets(requirement(),sites,len(k),n_events,low,high)))

def fingerprint(p,draws=DRAWS):
    """One mark for the inputs, the settings and the code: a change in any of them gives another. The settings are all constants
    of this script as they stand when it runs, the bar of the go-ahead and its table among them. The code is every script that
    this one or src/ground.py leads to. The errors of the rock are inputs like any other."""
    d=hashlib.sha256(f"{draws} {recipe()}".encode()); add=lambda name,x:d.update(f"|{name}|".encode()+plain(x))
    for f in fields(p):
        v=getattr(p,f.name)
        if f.name in ("ground","left_out"): continue
        for n,x in (sorted(v.items()) if isinstance(v,dict) else [(f"{c.year} {w}",getattr(c,w)) for c in sorted(v,key=lambda c:c.year) for w in ("year","q","force","covered")] if f.name=="copies" else [("",v)]): add(f"{f.name} {n}",x)
    if p.ground is not None:                                                 # a function: known by what it returns
        d.update(getattr(p.ground,"mark","").encode())                       # and by the logs and settings it was made from
        for n,v in sorted(p.ground(np.ones(len(p.name))).items()): add(f"ground {n}",v)
    return d.hexdigest()

def plain(x):
    """The same bytes for the same content, whatever machine or order it was written in."""
    x=np.asarray(x); k=x.dtype.kind
    if k in "OUS": return f"{x.shape} {x.tolist()!r}".encode()
    x=x.astype("<i8" if k in "iub" else "<f8"); x=np.where(x==x,x+0,np.nan) if k=="f" else x; return f"{x.shape} {k}".encode()+np.ascontiguousarray(x).tobytes()

def settings(start=("scoring.py","ground.py")):
    """{script: its constants}, as they stand in memory now, for every script that the test runs through. Paths are left out, since they differ from machine to machine; what the files hold is marked by itself."""
    out={}
    for m in scripts(start):
        here=globals() if m.name=="scoring.py" else vars(importlib.import_module(m.stem)); out[m.name]={k:hashlib.sha256(plain(v)).hexdigest() if isinstance(v,np.ndarray) else repr(v) for k,v in sorted(here.items()) if k.isupper() and not callable(v) and not isinstance(v,Path) and k!="LOADED"}
    return out

def recipe():
    """One mark for all that is not an input: settings in memory, scripts, the table of required counts, and the versions of Python and the numerical libraries.
    A script changed on disk since it was brought in stops the run, since its text would no longer be what runs."""
    now={m.name:hashlib.sha256(m.read_bytes()).hexdigest() for m in scripts()}
    if now!=LOADED: raise ValueError("a script was changed after it was loaded")
    return hashlib.sha256(json.dumps([now,settings(),hashlib.sha256(Path(NEED).read_bytes()).hexdigest(),platform.python_version(),np.__version__,scipy.__version__],sort_keys=True).encode()).hexdigest()

def scripts(start=("scoring.py","ground.py")):
    """Every script of this folder that the test runs through, found by following what each one brings in. src/beside.py asks the same of itself."""
    here=Path(__file__).resolve().parent; found=set(); wait=[here/n for n in start]
    while wait:
        m=wait.pop()
        if m in found: continue
        found.add(m)
        for node in ast.walk(ast.parse(m.read_text())):
            names=[a.name for a in node.names] if isinstance(node,ast.Import) else [node.module] if isinstance(node,ast.ImportFrom) and node.module else []
            wait+=[here/(n+".py") for n in names if (here/(n+".py")).exists()]
    return sorted(found)

LOADED={m.name:hashlib.sha256(m.read_bytes()).hexdigest() for m in scripts()}

def mask_of(f): return hashlib.sha256((np.isfinite(f["flag"][0])&np.isfinite(f["y"])).tobytes()).hexdigest()

def stage_three(p,draws=DRAWS):
    """The counts and a seal. The warnings are computed, since a forecast counts only if one can be made, and are dropped here:
    nothing that is returned depends on what any of them said."""
    ready(p); f=forecasts(p,draws,with_R4=False); return dict(counts=counts(p,f),inputs=fingerprint(p,draws),made=mask_of(f),draws=draws)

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
    The same draws serve every part, and a draw without a collapse or without a quiet case takes J = 0 and is counted.
    What supports an interval is counted for each part by itself: a comparison that rests on two squares has two, however many
    the tracker has. Without 20 squares on every grid, or without a collapse and a quiet case at all, there is no interval."""
    ends={k:[] for k in parts}; about={k:dict(squares=10**9,squares_with_a_collapse=10**9,draws_without_a_value=0) for k in parts}; any_=sum(x[0][:,1]+x[0][:,3] for x in parts.values())>0
    if not any_.any(): return {k:dict(ends=None,squares=0,squares_with_a_collapse=0,draws_without_a_value=0) for k in parts}
    for n,grid in enumerate(squares_of(xy[any_],side)):
        m=grid.max()+1; W=stream("squares",n).multinomial(m,np.full(m,1/m),resamples).astype(float)
        for k,x in parts.items():
            c=[np.stack([np.bincount(grid,v[any_][:,a],m) for a in range(4)],1) for v in x]; j=[J(W@v) for v in c]; bad=np.any(~np.isfinite(j),0); a=about[k]
            a.update(squares=min(a["squares"],int(((c[0][:,1]+c[0][:,3])>0).sum())),squares_with_a_collapse=min(a["squares_with_a_collapse"],int((c[0][:,1]>0).sum())),draws_without_a_value=max(a["draws_without_a_value"],int(bad.sum())))
            d=np.where(bad,0,j[0]-(j[1] if len(j)>1 else 0)); ends[k].append(np.percentile(d,[2.5,97.5]))
    both=lambda x:x[0][:,1].sum()>0 and x[0][:,3].sum()>0
    return {k:dict(about[k],ends=(min(e[0] for e in v),max(e[1] for e in v)) if about[k]["squares"]>=LEAST_SQUARES and both(parts[k]) else None) for k,v in ends.items()}

def leads(f):
    """The tracker's J less that of each comparator, on the site-years both can score; nan without a collapse and a quiet case."""
    y=f["y"]; out={}
    for i,n in enumerate(NAMES[1:],1):
        use=np.isfinite(f["flag"][0])&np.isfinite(f["flag"][i])&np.isfinite(y); a,b=(tallies(f["flag"][k],y,use) for k in (0,i)); out[n]=(float(J(a.sum(0))),float(J(b.sum(0))),a,b)
    return out

EXPECTED={"pumping":RERUNS,"pumping lean":1,"bedrock":RERUNS}; BESIDE={"pumping doubled":RERUNS,"pumping lean once":1,"bedrock by square":RERUNS,"materials":100,"materials wide":100,"materials together":100}       # reported, deciding nothing

READ_BY={"not_put_back":"reports_read_as_corrected","not_put_back_of_the_headline":"reports_read_in_the_headline","not_put_back_of_the_rerun":"reports_read_in_the_rerun"}          # the three sets over which a hole is measured, and the size of each
PUT_BACK=("age_at_first_sight",*READ_BY,*READ_BY.values(),"reports_read_in_the_rerun_alone","not_put_back_of_all","donors_found"); LEANED=("age_at_first_sight","kinds_of_future","januaries_to_come_alone","january_missing_alone","both_to_come_and_missing","settled_futures_alone"); ROCK=("sites_that_collapse","separate_events","sites_unscored","forecasts_without_yield")
MUST_HOLD={"pumping":PUT_BACK,"pumping doubled":PUT_BACK,"pumping lean":LEANED,"pumping lean once":LEANED,"bedrock":ROCK,"bedrock by square":ROCK,"materials":(),"materials wide":(),"materials together":()}
whole_number=lambda n:isinstance(n,(int,np.integer)) and not isinstance(n,bool)
count=lambda n:whole_number(n) and n>=0
number=lambda v:isinstance(v,(int,float,np.integer,np.floating)) and not isinstance(v,bool) and bool(np.isfinite(v))
share=lambda v:number(v) and 0<=v<=1
FOUND=("same donor","another right, same year","another year","none")
told_of_a_kind={**{w:count for w in ("reports","rights","years","zero_to_amount","amount_to_zero","missing_at_first","missing_later")},"late_over_early":lambda v:number(v) and v>0,"lean":number,"share_of_the_largest_right":share,"lean_without_it":lambda v:v is None or number(v),"lean_without_one_year":lambda v:isinstance(v,(list,tuple)) and all(map(number,v))}
def groups(x):
    """Are these the kinds of future that `matching` can give: the thirds, with or without those that reach the floor, as one group or halved? A file turns their numbers into words, which is no fault."""
    try: k=sorted(int(c) for c in x)
    except (TypeError,ValueError): return False
    return k in [list(range(m)) for m in (THIRDS,REACHING+1,FASTER+1)] and {str(c) for c in x}=={str(c) for c in k}
def kinds_told(x):
    """What about_leans says of each kind, whole: every figure there, none impossible, and enough reports to measure by."""
    return isinstance(x,dict) and groups(x) and all(isinstance(v,dict) and set(v)==set(told_of_a_kind) and all(ok(v[w]) for w,ok in told_of_a_kind.items()) and v["reports"]>=LEAST_DONORS and 0<v["rights"]<=v["reports"] and 0<v["years"]<=v["reports"] for v in x.values())
def settled_told(x):
    """What settled_futures says: a lean and a number of reports for each kind, or why there is none."""
    if not isinstance(x,dict) or "lean" not in x: return False
    L,n=x["lean"],x.get("reports")
    if n is None: return L is None and isinstance(x.get("reason"),str)
    return isinstance(n,dict) and groups(n) and all(map(count,n.values())) and (L is None or isinstance(L,dict) and set(L)==set(n) and all(map(number,L.values())))
sound={"age_at_first_sight":lambda n:whole_number(n) and n>0,**{w:count for w in (*ROCK,*READ_BY.values(),"reports_read_in_the_rerun_alone","januaries_to_come_alone","january_missing_alone","both_to_come_and_missing")},**{w:share for w in (*READ_BY,"not_put_back_of_all")},
    "kinds_of_future":kinds_told,"settled_futures_alone":settled_told,"donors_found":lambda x:isinstance(x,dict) and set(x)==set(FOUND) and all(map(share,x.values())) and abs(sum(x.values())-1)<1e-6}          # what a row may say, checked wherever it says it
def agree(r):
    """Do the three sets of a pumping rerun fit one another? Each share is a whole number of reports of its set, 0 where the set is empty; together the headline's reports and those of the rerun alone make up the whole."""
    a,h,m=(r[v] for v in READ_BY.values()); lost=[r[w]*r[v] for w,v in READ_BY.items()]
    return a==h+r["reports_read_in_the_rerun_alone"] and max(h,m)<=a<=h+m and all(abs(x-round(x))<1e-6 and (r[v]>0 or r[w]==0) for x,(w,v) in zip(lost,READ_BY.items())) and max(lost[1:])<=lost[0]+1e-6 and lost[0]<=sum(lost[1:])+1e-6

def gathered(rows,kind,expected,inputs=None):
    """The rows of one kind of rerun, put together from pieces and checked: each number once, two leads each, one setting.
    A malformed row stops the run; a set that is not complete, or reports that could not be put back, give no answer."""
    for r in rows or []:
        if r.get("kind") not in {**EXPECTED,**BESIDE}: raise ValueError(f"no such rerun: {r.get('kind')}")
    rows=[r for r in rows or [] if r["kind"]==kind]; at=[r["number"] for r in rows]
    if not all(whole_number(n) for n in at): raise ValueError(f"{kind}: a rerun without a whole number")
    if len(set(at))<len(at): raise ValueError(f"{kind}: a rerun appears twice")
    if not set(at)<=set(range(expected)): raise ValueError(f"{kind}: a rerun that was not asked for")
    for r in rows:
        x=np.asarray(r["leads"],float)
        if x.shape!=(2,) or (np.isfinite(x)&(abs(x)>2)).any() or np.isinf(x).any(): raise ValueError(f"{kind}: rerun {r['number']} does not hold two leads")
        if inputs is not None and r["inputs"]!=inputs: raise ValueError(f"{kind}: rerun {r['number']} was made from other inputs, code or settings")
        for w in MUST_HOLD[kind]:
            if r.get(w) is None: raise ValueError(f"{kind}: rerun {r['number']} does not say {w}")
        for w,ok in sound.items():
            if w in r and not ok(r[w]): raise ValueError(f"{kind}: rerun {r['number']} gives an impossible {w}")
        if MUST_HOLD[kind] is PUT_BACK and not agree(r): raise ValueError(f"{kind}: the reports read in rerun {r['number']} do not add up")
    if len(rows)<expected: return None,f"{len(rows)} of {expected} reruns at hand"
    worst=max([r[w] for r in rows for w in READ_BY if w in r],default=0.)          # of the headline, of the rerun and of both together: many sound reports in one of them hide no hole in another
    if worst>MOST_UNSUPPORTED: return None,f"{worst:.1%} of the reports could not be put back"
    return np.array([r["leads"] for r in sorted(rows,key=lambda r:r["number"])],float),None

def rerun_check(x):
    """Protocol 4.5: leads over R7 and R7L in every rerun. Passed if both lower medians are above zero, fired if either
    upper median is zero or less, and otherwise not evaluable. A lead that is undefined takes -2 below and +2 above."""
    if x is None or not len(x): return "not evaluable"
    low,high=np.median(np.where(np.isfinite(x),x,-2),0),np.median(np.where(np.isfinite(x),x,2),0)
    return "passed" if (low>0).all() else "fired" if (high<=0).any() else "not evaluable"

def about_reruns(rows,kind,expected,inputs=None):
    x,why=gathered(rows,kind,expected,inputs)
    mine=[a for a in rows or [] if a["kind"]==kind]; holes={}
    for w,v in READ_BY.items():                                              # shown where it stops the check as well
        if mine and w in mine[0]: a=max(mine,key=lambda a:a[w]); holes["most_"+w]=dict(share=round(float(a[w]),4),reports=round(a[w]*a[v]),of=int(a[v]),rerun=int(a["number"]))
    if x is None: return dict(check="not evaluable",reason=why,**holes)
    r=lambda v:[round(float(a),4) for a in v]; k=np.isfinite(x); out=dict(check=rerun_check(x),reruns=len(x),lower_medians=r(np.median(np.where(k,x,-2),0)),upper_medians=r(np.median(np.where(k,x,2),0)),undefined=(~k).sum(0).tolist(),share_leading_both=round(float((np.where(k,x,-2)>0).all(1).mean()),4))
    for name in ("sites_that_collapse","separate_events","sites_unscored","forecasts_without_yield",*READ_BY.values()):
        v=[a[name] for a in rows if a["kind"]==kind and name in a]
        if v: out[name]=[int(min(v)),float(np.median(v)),int(max(v))]
    how=[a["donors_found"] for a in mine if "donors_found" in a]
    if how: out["donors_found"]={w:round(float(np.mean([h[w] for h in how])),4) for w in how[0]}
    out.update({w:mine[0][w] for w in ("age_at_first_sight","kinds_of_future","januaries_to_come_alone","january_missing_alone","both_to_come_and_missing","settled_futures_alone") if w in mine[0]}); return {**out,**holes}

def verdict(p,f,c,rows=(),resamples=RESAMPLES,inputs=None,expected=None):
    """Protocol section 8, in its order: not enough evidence, fail, incomplete, pass. rows: the reruns, from rerun_leads."""
    if not c["go_ahead"]: return dict(verdict="not enough evidence",counts=c)       # nothing is scored
    y=f["y"]; use=np.isfinite(f["flag"][0])&np.isfinite(y); own=tallies(f["flag"][0],y,use); t=own.sum(0); both=t[1]>0 and t[3]>0; expected={**EXPECTED,**BESIDE,**(expected or {})}
    S,F=(t[0]/t[1],t[2]/t[3]) if both else (np.nan,np.nan); L=leads(f)
    ends=interval(p.xy,p.side,{"tracker":[own],**{n:[a,b] for n,(_,_,a,b) in L.items()}},resamples)
    none="not evaluable"; say=lambda ok,bad:none if not ok else "fired" if bad else "passed"; about={k:about_reruns(rows,k,n,inputs) for k,n in expected.items()}; e=ends["tracker"]["ends"]
    checks=dict(R1=say(e is not None,e is not None and e[0]<=0),R2=say(both,S<.5),R3=say(both,F>.3),R6=none,
        **{n:say(np.isfinite([a,b]).all(),b>=a) for n,(a,b,_,_) in L.items()},pumping_corrections=about["pumping"]["check"],pumping_lean=about["pumping lean"]["check"],bedrock=about["bedrock"]["check"])
    fired=[k for k,v in checks.items() if v=="fired"]; open_=[k for k,v in checks.items() if v==none]
    r=lambda x:None if not np.isfinite(x) else round(float(x),4); two=lambda n:None if ends[n]["ends"] is None else [r(x) for x in ends[n]["ends"]]; rest=lambda n:{k:v for k,v in ends[n].items() if k!="ends"}
    def words(n,a,b):
        if not np.isfinite([a,b]).all(): return none
        if a<=b: return "did not score above"
        return "scored above; its interval cannot be evaluated" if two(n) is None else "outperformed" if ends[n]["ends"][0]>0 else "scored above"
    return dict(verdict="fail" if fired else "incomplete" if open_ else "pass",fired=fired,not_evaluable=open_,checks=checks,counts=c,hit_rate=r(S),false_alarm_rate=r(F),tracker=r(S-F),tracker_interval=two("tracker"),what_supports_it=rest("tracker"),
        comparators={n:dict(tracker_on_the_same=r(a),score=r(b),lead=r(a-b),interval=two(n),forecasts=int((x[:,1]+x[:,3]).sum()),collapsing=int(x[:,1].sum()),**rest(n),wording=words(n,a,b)) for n,(a,b,x,_) in L.items()},
        reruns={k:about[k] for k in EXPECTED},reported_beside={k:about[k] for k in BESIDE},interval_may_be_too_narrow=bool(2*p.range_miles>p.side or 4*p.radius>p.side))

def stage_four(p,sealed,rows=(),resamples=RESAMPLES,expected=None,trial=False):
    """The scores. Refused unless stage 3 was run on the very same inputs, code and settings. Whether the counts suffice is
    worked out again here from the counts themselves, and never taken from the caller's word. Nor can the caller ask for fewer draws,
    resamples or reruns than are registered, unless it is a trial, and then the result says so."""
    if not trial and (sealed["draws"]!=DRAWS or resamples!=RESAMPLES or expected): raise ValueError("not the registered number of draws, resamples or reruns; a trial must be called one")
    if not trial: registered(p)
    out=dict(scored(p,sealed,rows,resamples,expected),stage=4,inputs=sealed["inputs"],seal=seal_mark(sealed),**(dict(trial="made-up numbers of draws, resamples or reruns are allowed; no result of the registered test") if trial else {})); return dict(out,mark=content_mark(out))

VERDICTS=("not enough evidence","fail","incomplete","pass")
def content_mark(x): return hashlib.sha256(json.dumps({k:v for k,v in x.items() if k!="mark"},sort_keys=True).encode()).hexdigest()
def seal_mark(sealed):
    """One mark for the whole seal of stage 3: inputs, counts, draws and which forecasts were made."""
    return content_mark({k:sealed[k] for k in ("counts","inputs","made","draws")})

def result_of(result,sealed,trial):
    """Is this what stage 4 gave for this very seal, unchanged since? A seal of stage 3, a result put together by hand or one altered on the way is refused.
    The mark keeps one file from being taken for another. It is no proof against somebody who sets out to forge one."""
    if not isinstance(result,dict) or result.get("stage")!=4 or result.get("verdict") not in VERDICTS or "mark" not in result: raise ValueError("this is no result of stage 4")
    if result.get("inputs")!=sealed["inputs"] or result.get("seal")!=seal_mark(sealed) or ("trial" in result)!=trial: raise ValueError("the result of stage 4 is that of another test")
    if result["mark"]!=content_mark(result): raise ValueError("the result of stage 4 was changed after it was given")
    return result

def registered(p):
    """What a figure of the registered test needs before it may be seen, whether it decides or is reported beside the verdict."""
    if p.holds is None: raise ValueError("the materials behind the yields are not given")
    if p.table is not None: raise ValueError("a rerun's own table in the place of the registered one")
    if p.ground is not None and not getattr(p.ground,"mark",""): raise ValueError("the ground does not say what it was made from")
    if not REGISTERED.exists() or json.loads(REGISTERED.read_text())["recipe"]!=recipe(): raise ValueError("the code and settings are not those that were registered")

def scored(p,sealed,rows,resamples,expected):
    ready(p)
    if fingerprint(p,sealed["draws"])!=sealed["inputs"]: raise ValueError("stage 3 was run on other inputs, code or settings")
    f=forecasts(p,sealed["draws"]); c=counts(p,f)                            # counted again in either case, so that a false "too few" is refused like a false "enough"
    if mask_of(f)!=sealed["made"] or c!=sealed["counts"]: raise ValueError("the counts of stage 3 are not those of these inputs")
    return verdict(p,f,c,rows,resamples,sealed["inputs"],expected)

# ------------------------------------------------------------------ the disturbed reruns
def states(q,force):
    """0 an amount, 1 a zero, 2 missing, -1 not in force: the order of calibration.STATES."""
    return np.where(~force,-1,np.where(~np.isfinite(q),2,np.where(q>0,0,1)))

def stretches(fresh):
    """Years in runs as many as the fresh years, next to one another or not. Each right takes new donors for each run: errors that
    persist are kept as far as the copies can show them, and no longer, since one short history repeated for all years would cancel out."""
    return np.arange(len(fresh))//max(int(np.sum(fresh)),1)

def usual_before(q):
    """Rights by years: a right's mean in the known years of the five before, years without pumping among them; nan if it pumped in none. Never a later one: the size of a report put back
    may not depend on what the right went on to pump."""
    out=np.full(q.shape,np.nan); x=q
    for t in range(1,q.shape[1]):
        a=x[:,max(0,t-USUAL_YEARS):t]; k=np.isfinite(a); n=k.sum(1); s=np.where(k,a,0).sum(1); out[:,t]=np.divide(s,n,out=np.full(len(a),np.nan),where=s>0)
    return out

def donors_from(p):
    """Each right-year held by two versions of the reports: the earliest dated copy that covers it against the figure that is
    corrected today, which is what the test reads. Fresh are those first seen at the youngest age that at least 200
    right-years have, one year where a copy was made in the year after. Older ones were partly corrected before they were
    first seen, and would make corrections look smaller than they are."""
    if not p.copies: return None
    c=sorted(p.copies,key=lambda x:x.year); R,T=p.q.shape; cover=np.stack([x.covered for x in c]); a=cover.argmax(0); i,t=np.indices((R,T))
    early=np.stack([x.q for x in c])[a,i,t]; then=np.stack([x.force for x in c])[a,i,t]; pair=cover.any(0)&then&p.force; age=np.array([x.year for x in c])[a]-(p.first+t)
    n={k:int((pair&(age==k)).sum()) for k in np.unique(age[pair])}; ages=[k for k,v in n.items() if v>=LEAST_DONORS]
    if not ages: return None
    there=pair&(age==ages[0]); return dict(early=early,late=p.q,there=there,fresh=there.any(0),age=int(ages[0]),pairs_by_age={int(k):v for k,v in n.items()})

def disturb_reports(q,force,donors,g,times=1):
    """Protocol 4.5: every corrected right-year put back, with the correction measured in the dated copies.

    donors: early and late, each rights by years (nan missing), and `there`, the fresh right-years, whose early figure was seen
    before it had been corrected; only these show the size of a correction.
    times: 1 gives back what was known at the time (it decides, ruled December 30); 2 doubles it, and is reported beside it.
    A fresh year stands for itself. Every other year is given one fresh year, the same for all rights, so that errors shared
    by a whole year stay shared.
    An amount is divided by r^times, r being the donor's late figure over its early one. A change of state is taken from the
    first donor and, where doubled, else from the second, so that one found in 10% of reports then occurs in 19%. Each right
    keeps its donors for a stretch of years. Where a donor's late state is another one, a donor with the right state is drawn
    from the same fresh year, and only failing that from any. An amount put in place of a zero or a gap is the donor's, scaled
    by what the two rights had pumped in the years before it. Returns the reports and the cells by how a donor was found;
    `none`: no donor, or nothing pumped before to scale by. These stay as they are, and are counted."""
    early,late,there=donors["early"],donors["late"],donors["there"]; fresh=there.any(0); se,sl=(states(x,there) for x in (early,late)); s=states(q,force); R,T=q.shape
    out=q.copy(); part=stretches(fresh); who=g.integers(0,len(late),(2,R,part.max()+1)); mine,theirs=usual_before(q),usual_before(late); found={}
    row=who[:,:,part]; col=np.tile(np.where(fresh,np.arange(T),g.choice(np.flatnonzero(fresh),T)),(2,R,1)); way=np.zeros(row.shape,int)
    for state in range(3):
        need=(s==state)[None]&(sl[row,col]!=state)
        for e in np.flatnonzero(fresh):
            pool=np.flatnonzero(sl[:,e]==state); here=need&(col==e)
            if len(pool) and here.any(): row[here]=pool[g.integers(0,len(pool),int(here.sum()))]; way[here]=1; need&=~here
        pool=np.argwhere(sl==state)
        if len(pool) and need.any(): k=pool[g.integers(0,len(pool),int(need.sum()))]; row[need],col[need]=k[:,0],k[:,1]; way[need]=2
        elif need.any(): row[need]=-1; way[need]=3                           # no donor of this state anywhere
    has=row>=0; a=np.where(has,se[row,col],-9); change=has&(a!=s[None])&(s>=0)[None]
    pick=np.where(change[0],0,np.where(change[1]&(times>1),1,-1)); i,j=np.nonzero(pick>=0); d,e=row[pick[i,j],i,j],col[pick[i,j],i,j]; to=se[d,e]
    amount=early[d,e]*mine[i,j]/theirs[d,e]; stuck=(to==0)&~np.isfinite(amount)
    out[i,j]=np.where(to==0,np.where(stuck,q[i,j],amount),np.where(to==1,0.,np.nan)); way[0,i[stuck],j[stuck]]=3
    i,j=np.nonzero((pick<0)&(s==0)&has[0]); d,e=row[0,i,j],col[0,i,j]; r=late[d,e]/early[d,e]; out[i,j]=q[i,j]/r**times
    n=max(int((s>=0).sum()),1)
    for k,w in enumerate(("same donor","another right, same year","another year","none")): found[w]=float(((way[0]==k)&(s>=0)).sum()/n)
    found["cells"]=(way[0]==3)&(s>=0) if times==1 else ((way[0]==3)|(way[1]==3))&(s>=0); return out,found

def read_as_corrected(p,f):
    """Rights by years: the reports that at least one forecast read in their corrected form, each counted once. A forecast made from a dated copy reads none of them."""
    s,at=block_members(p.xy,p.points,p.radius); T=p.q.shape[1]; mine=f["open"]&~f["dated"]; last=np.where(mine.any(1),np.array([*f["years"],0])[np.where(mine,np.arange(mine.shape[1]),-1).max(1)],0) if mine.size else np.zeros(len(p.name),int)
    seen=(p.points["share"][at]>0)&(p.first+np.arange(T)[None]<last[s][:,None]); out=np.zeros(p.q.shape,bool); np.logical_or.at(out,p.points["right"][at],seen); return out&p.force

def ahead_of(p):
    """Points by years: the kind of future that the site nearest to a point went on to have, seen from the report of that year.
    The newest report a forecast reads is that of the year before it. For a report of year k the forecast is therefore made at
    the end of k + 1, and the six Januaries that its outcome can read are those of k + 2 to k + 7.
    REACHING or FASTER where one of these six is known to be at or below the floor, FASTER for the half of them that falls more
    in the three years after the report. Otherwise 0, 1 or 2, the third that this fall belongs to, with no January of the six
    known to be below. -1 where the fall is unknown, the point is not in use or no site lies within a block's radius.
    Returns the kinds and, for reports with a kind and no low, where some of the six are still to come and where one is missing from the record; a report may be both."""
    h=p.level; low=np.where(np.isfinite(h),h-p.bed[:,None]<=p.floor[:,None],False); T=p.q.shape[1]; N=h.shape[1]; xy,share=p.points["xy"],p.points["share"]
    f=np.full((len(h),T),np.nan); reach=np.zeros(f.shape,bool); tail=reach.copy(); gap=reach.copy()
    for t in range(T):
        six=slice(t+2,t+3+HORIZON); reach[:,t]=low[:,six].any(1); tail[:,t]=~reach[:,t]&(t+3+HORIZON>N); gap[:,t]=~reach[:,t]&~np.isfinite(h[:,six]).all(1)
        if t+1+AHEAD<N: f[:,t]=(h[:,t+1]-h[:,t+1+AHEAD])/AHEAD
    k=np.isfinite(f); out=np.full(f.shape,-1); rest=f[k&~reach]
    if len(rest): out=np.where(k&~reach,np.digitize(f,np.quantile(rest,np.arange(1,THIRDS)/THIRDS)),out)
    fast=f[k&reach]; out=np.where(reach&k,REACHING+(f>(np.median(fast) if len(fast) else np.inf)),out)
    if not len(xy) or not len(h): return np.full(share.shape,-1),np.zeros(share.shape,bool),np.zeros(share.shape,bool)
    d=distances(xy,p.xy); near=d.argmin(1); off=(d.min(1)>p.radius)[:,None]|(share<=0); kinds=np.where(off,-1,out[near]); return kinds,tail[near]&(kinds>=0),gap[near]&(kinds>=0)

def exposure(p,kinds):
    """{kind: rights by years, the share of the report pumped at points of that kind}. A report is divided among its points as in
    the blocks; its parts add up to no more than one, and nothing is counted twice."""
    out={}
    for c in np.unique(kinds[kinds>=0]): w=np.zeros(p.q.shape); np.add.at(w,p.points["right"],np.where(kinds==c,p.points["share"],0.)); out[int(c)]=w
    return out

def paired(donors): return donors["there"]&np.isfinite(donors["early"])&np.isfinite(donors["late"])

def matching(p,donors,kinds=None):
    """The kinds of future used, points by years, and the same as exposures, or None where a third holds too few fresh reports to measure. Counted are right-years
    with both figures on record, one of them above zero. If too few reports lead to the floor they are read as one group, and
    then with the third that falls most."""
    kinds=(ahead_of(p)[0] if kinds is None else kinds).copy(); W=exposure(p,kinds); ok=paired(donors)&((donors["early"]>0)|(donors["late"]>0)); zero=np.zeros(p.q.shape); n=lambda c:float(W.get(c,zero)[ok].sum())
    if min(n(REACHING),n(FASTER))<LEAST_DONORS:
        kinds[kinds==FASTER]=REACHING; W=exposure(p,kinds)
        if n(REACHING)<LEAST_DONORS: kinds[kinds==REACHING]=THIRDS-1; W=exposure(p,kinds)
    return (kinds,W) if min(n(c) for c in range(THIRDS))>=LEAST_DONORS else None

def leans(donors,W):
    """How far each kind of future was corrected away from all matched reports together: the logarithm of its late total over its
    early total, less the same for all. Zeros count in the totals, so that a zero turned into an amount is seen as well.
    None where a total is zero, since such a ratio does not exist."""
    ok=paired(donors); total={c:[float((w*np.where(ok,donors[k],0)).sum()) for k in ("early","late")] for c,w in W.items()}
    if not total or min(min(v) for v in total.values())<=0: return None
    ratio=lambda v:float(np.log(v[1]/v[0])); whole=ratio(np.sum(list(total.values()),0)); return {c:ratio(v)-whole for c,v in total.items()}

def remove_leans(q,points,kinds,lean,times=2):
    """The second check of corrections (ruled December 30): each kind of future loses its own lean, twice, and nothing else is
    touched. Honest corrections have no lean, so that they are left as they are; the contrast that a hint gave the kinds is
    turned round. A report pumped at points of several kinds is changed point by point, and each block then receives what its own
    points make of it: changed as a whole and divided again, one kind would be given part of the other's correction.
    Returns the reports and the new shares of their points, which serve this strain alone."""
    factor=np.ones(kinds.shape); share=points["share"]
    for c,x in lean.items(): factor[kinds==c]=np.exp(-times*x)
    part=share*factor; whole=np.zeros(q.shape); np.add.at(whole,points["right"],part); old=np.zeros(q.shape); np.add.at(old,points["right"],share); whole=np.where(old>0,whole,1.)
    return q*whole,part/whole[points["right"]]

def settled_futures(p,donors):
    """The lean once more from reports whose kind no later January can change: all six on record, or one of them already known to stand at or below the floor, whatever the others say. Reported beside the check: a hint at a fall still to come hides among the others until that January is read."""
    kinds,tail,gap=ahead_of(p); m=matching(p,donors,np.where(tail|gap,-1,kinds))
    if m is None: return dict(lean=None,reason="too few fresh reports whose future is settled")
    L=leans(donors,m[1]); return dict(lean=None if L is None else {c:round(x,4) for c,x in L.items()},reports={c:int((paired(donors)&(w>0)).sum()) for c,w in m[1].items()})

def about_leans(p,donors,W):
    """What the lean rests on, for the report beside the result: totals, zeros and gaps by kind, and how far one right or year carries it."""
    ok=paired(donors); L=leans(donors,W); out={}; e,l=donors["early"],donors["late"]; there=donors["there"]
    for c,w in W.items():
        k=ok&(w>0); v=w*np.where(ok,np.maximum(e,l),0); by=v.sum(1); drop=dict(donors,there=there&(np.arange(len(e))!=by.argmax())[:,None]); year=[leans(dict(donors,there=there&(np.arange(e.shape[1])!=t)),W) for t in np.flatnonzero(there.any(0))] if there.any(0).sum()>1 else []; one=leans(drop,W)
        out[c]=dict(reports=int(k.sum()),rights=int(k.any(1).sum()),years=int(k.any(0).sum()),late_over_early=round(float((w*np.where(ok,l,0)).sum()/max((w*np.where(ok,e,0)).sum(),1e-300)),4),lean=None if L is None else round(L[c],4),
            share_of_the_largest_right=round(float(by.max()/max(by.sum(),1e-300)),4),lean_without_it=None if one is None else round(one[c],4),lean_without_one_year=[round(x[c],4) for x in year if x],
            zero_to_amount=int((k&(e==0)&(l>0)).sum()),amount_to_zero=int((k&(e>0)&(l==0)).sum()),missing_at_first=int((there&(w>0)&~np.isfinite(e)&np.isfinite(l)).sum()),missing_later=int((there&(w>0)&np.isfinite(e)&~np.isfinite(l)).sum()))
    return out

def disturb_bedrock(p,errors,g,by_square=False):
    """Protocol 5: the height of the rock in a log less that on the map, drawn for each site and added to its map for all years.
    Specific yield, an individual floor and its date are worked out again from the logs over the changed rock. The shared floor,
    the learned coefficients, the radius and every other setting stay. A site whose floor or yield can no longer be had is not scored."""
    if p.ground is None: raise ValueError("the rock cannot be disturbed without the logs that yield and floor rest on")
    n=len(p.name); k=squares_of(p.xy,p.side)[0] if by_square else np.arange(n); e=g.choice(np.asarray(errors,float),k.max()+1)[k]; new=p.ground(e); lost=~(np.isfinite(new["floor"])&(new["floor"]>0))
    return replace(p,bed=p.bed+e,**{**new,"since":np.where(lost,-1,new["since"])})

MATERIALS={"materials":{},"materials wide":dict(weight=WIDE),"materials together":dict(together=TOGETHER)}

def move_materials(p,g,weight=None,together=0.):
    """The table of yields replaced by another one that its ranges allow, the same at every site. The outcomes stay, since the ground is what it is;
    only the tracker reads yields, so that this asks how far its lead hangs on the middle values of the table. One stream of the rerun serves all lines in the order of
    the table, which the seal holds; only the headline's draws go by the name of a line."""
    return replace(p,table=drawn(1,lambda *a:g,weight,together)[:,0])

def rerun_leads(p,kind,which,draws=DRAWS):
    """Leads over R7 and R7L in the reruns numbered in `which`, one row each; pieces run apart and are then put together by `gathered`.
    kind: 'pumping' (corrections undone once), 'pumping doubled' (reported beside it), 'pumping lean' (one run, nothing is drawn),
    'pumping lean once' (beside it), 'bedrock', 'bedrock by square', both drawn from the errors that the Place holds,
    'materials', 'materials wide', 'materials together' (beside it: one other table for the whole rerun, by the registered prior, by one with more weight
    near the ends of the ranges, and with all materials leaning the same way). Each row carries the mark of the
    inputs it was made from, worked out here. What could not be put back is counted over the corrected reports that a forecast of the headline reads, over those of the rerun, and over both together. An empty list: the evidence for this check does not exist."""
    allowed={**EXPECTED,**BESIDE}; which=list(which)
    if kind not in allowed: raise ValueError(f"no such rerun: {kind}")
    if not all(whole_number(n) and 0<=n<allowed[kind] for n in which) or len(set(which))<len(which): raise ValueError("reruns are numbered from 0, each once, up to the registered number")
    ready(p); out=[]; pumped=kind.startswith("pumping"); lean=kind.startswith("pumping lean"); donors=donors_from(p) if pumped else None; inputs=fingerprint(p,draws)
    if (pumped and donors is None) or (kind.startswith("bedrock") and p.rock_errors is None) or (kind in MATERIALS and p.holds is None) or not which: return out
    if lean:
        m=matching(p,donors); L=None if m is None else leans(donors,m[1])
        if L is None: return out
        q,shares=remove_leans(p.q,p.points,m[0],L,1 if kind=="pumping lean once" else 2); which=[0]; _,tail,gap=ahead_of(p); kinds=dict(kinds_of_future=about_leans(p,donors,m[1]),januaries_to_come_alone=int((tail&~gap).sum()),january_missing_alone=int((gap&~tail).sum()),both_to_come_and_missing=int((tail&gap).sum()),settled_futures_alone=settled_futures(p,donors))
    first=read_as_corrected(p,forecasts(p,2,with_R4=False)) if pumped and not lean else None                # whether a forecast is open hangs on levels and reports and on no draw, so that two draws tell it
    for n in which:
        g=stream("rerun",kind.replace(" doubled",""),n); row=dict(kind=kind,number=int(n),inputs=inputs)
        if pumped: row.update(age_at_first_sight=donors["age"])                 # above one year: part of the correction had been made before the copies saw it
        if lean: row.update(kinds); f=forecasts(p,draws,q,False,shares)
        elif pumped: x,how=disturb_reports(p.q,p.force,donors,g,2 if kind=="pumping doubled" else 1); cells=how.pop("cells"); f=forecasts(p,draws,x,False); now=read_as_corrected(p,f); read=first|now; part=lambda k:float((cells&k).sum()/max(k.sum(),1)); row.update(not_put_back=part(read),not_put_back_of_the_headline=part(first),not_put_back_of_the_rerun=part(now),reports_read_in_the_rerun_alone=int((now&~first).sum()),not_put_back_of_all=float(cells.sum()/max(p.force.sum(),1)),reports_read_as_corrected=int(read.sum()),reports_read_in_the_headline=int(first.sum()),reports_read_in_the_rerun=int(now.sum()),donors_found=how)
        elif kind in MATERIALS: f=forecasts(move_materials(p,g,**MATERIALS[kind]),draws,None,False)
        else: b=disturb_bedrock(p,p.rock_errors,g,kind=="bedrock by square"); f=forecasts(b,draws,None,False); c=counts(b,f); row.update(sites_that_collapse=c["sites_that_collapse"],separate_events=c["separate_events"],sites_unscored=int(((b.since<0)|(np.isfinite(p.s_mean).any(1)&~np.isfinite(b.s_mean).any(1))).sum()),forecasts_without_yield=int(((np.isfinite(p.s_mean)&~np.isfinite(b.s_mean))[:,[t-p.first for t in f["years"]]]&f["open"]).sum()))
        L2=leads(f); row["leads"]=[L2["R7"][0]-L2["R7"][1],L2["R7L"][0]-L2["R7L"][1]]; out.append(row)
    return out
