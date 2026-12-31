"""Stage 2 of the registration protocol: real measurements turned into the test's settings.

Six scripts in one file. Each reads tables of a fixed layout and writes pooled figures only.
No single well, right or place is printed or written; a cell with fewer than 20 members is
reported as a count alone. January levels after 1998 are dropped on reading and never used.

  python src/calibration.py all FOLDER [--out FILE]     every step, in the order below
  python src/calibration.py {logs,radius,filled,together,corrections,bedrock} FOLDER

  logs         4.4  how far a neighbouring log may be
  radius       4.2  the size of a block
  filled       3    whether missing pumping reports may be filled in
  together     4.3  the distance over which wells move together, and the side of the squares
  corrections  4.5  how often and how much pumping reports are corrected
  bedrock      5    the error of the bedrock map

FOLDER holds these tables (comma separated, first line the column names):
  sites.csv        site, longitude, latitude, division                  January network wells
  levels.csv       site, year, level_feet                               elevation of the water, each January
  reports.csv      right, year, state, acre_feet                        state: amount, zero, missing or none (not in force)
  points.csv       right, point, longitude, latitude, first_year, last_year     blank year: no limit
  logs.csv         log, longitude, latitude, town, year, specific_yield, rock_elevation, map_elevation
  copies.csv       copy_year, right, year, state, acre_feet             dated copies of the reports, stacked; the download in use is the last of them
Converters from the agencies' own files are separate, and are written once their layout is known.
"""
from __future__ import annotations
import argparse, csv, hashlib, json, sys
from pathlib import Path
import numpy as np
from measured_floor import number, rising

SEED=20261229; FIRST_DATA_YEAR=1990; LAST_JANUARY=1998; SMALL=20
RADII=(1.,1.5,2.,3.,4.); KEPT_RADIUS=2.; RADIUS_SQUARE=16.
BANDS=(0,2,4,6,10,15,20,30,50); PAIR_YEARS=5; PAIR_SQUARE=25.; LINE=.10; NOT_ESTABLISHED=50.
LOG_STEPS=tuple(np.r_[0,np.arange(.5,6.01,.5),np.arange(7,20.1)]); LOGS_USED=5; ROUNDS=10
COVER=.80; WINDOW=5; LEAST_KNOWN=3; FILL_LIMIT=.38; HIDE=.02; HIDE_REPEATS=20
LEAST_TESTS=200; LEAST_TEST_TOWNS=20; OWN_LOG=.5; LARGEST_SQUARE=36.; RESAMPLES=2000; ACRES=640.

# ------------------------------------------------------------------ reading
def table(folder,name,columns):
    with open(Path(folder)/name,newline="",encoding="utf-8-sig") as f:
        r=csv.DictReader(f); lost=[c for c in columns if c not in (r.fieldnames or [])]
        if lost: raise SystemExit(f"{name}: missing columns {lost}")
        rows=[[x[c] for c in columns] for x in r]
    if not rows: raise SystemExit(f"{name}: empty")
    return [np.array(c,dtype=object) for c in zip(*rows)]
floats=lambda c:np.array([number(x) for x in c])

def miles(lon,lat):
    """UTM zone 14 north (GRS 80) in miles: the one projection used for every distance and square."""
    a,f,k0=6378137.,1/298.257222101,.9996; e2=f*(2-f); ep=e2/(1-e2); p=np.radians(lat); l=np.radians(lon+99)
    N=a/np.sqrt(1-e2*np.sin(p)**2); T=np.tan(p)**2; C=ep*np.cos(p)**2; A=l*np.cos(p)
    M=a*((1-e2/4-3*e2**2/64-5*e2**3/256)*p-(3*e2/8+3*e2**2/32+45*e2**3/1024)*np.sin(2*p)+(15*e2**2/256+45*e2**3/1024)*np.sin(4*p)-35*e2**3/3072*np.sin(6*p))
    x=k0*N*(A+(1-T+C)*A**3/6+(5-18*T+T**2+72*C-58*ep)*A**5/120)
    y=k0*(M+N*np.tan(p)*(A**2/2+(5-T+9*C+4*C**2)*A**4/24+(61-58*T+T**2+600*C-330*ep)*A**6/720))
    return np.c_[x+500000,y]/1609.344

def read_sites(folder):
    s,lon,lat,div=table(folder,"sites.csv",("site","longitude","latitude","division"))
    if len(set(s))<len(s): raise SystemExit("sites.csv: a site appears twice")
    xy=miles(floats(lon),floats(lat))
    if not np.isfinite(xy).all(): raise SystemExit("sites.csv: a coordinate is missing")
    return dict(name=s,xy=xy,division=np.unique(div.astype(str),return_inverse=True)[1])

def read_levels(folder,sites):
    """Site by January, 1990 to 1998. Later Januaries are dropped here, before anything is computed."""
    s,y,h=table(folder,"levels.csv",("site","year","level_feet")); y=floats(y); keep=(y>=FIRST_DATA_YEAR)&(y<=LAST_JANUARY)
    at={n:i for i,n in enumerate(sites["name"])}; out=np.full((len(at),LAST_JANUARY-FIRST_DATA_YEAR+1),np.nan)
    for a,b,c in zip(s[keep],y[keep].astype(int),floats(h[keep])):
        if a in at:
            if np.isfinite(out[at[a],b-FIRST_DATA_YEAR]): raise SystemExit("levels.csv: two levels for one site and January")
            out[at[a],b-FIRST_DATA_YEAR]=c
    return out,int((y>LAST_JANUARY).sum())

STATES=("amount","zero","missing","none")
def state_of(text,value):
    bad=[t for t in set(text) if t not in STATES]
    if bad: raise SystemExit(f"unknown state of a report: {bad}")
    code=np.array([STATES.index(t) for t in text])
    if (~np.isfinite(value[code==0])|(value[code==0]<=0)).any(): raise SystemExit("an amount is absent, zero or negative")
    return code

def read_reports(folder,last=None):
    """Right by year from 1990: use in acre-feet, nan where missing, and whether the right was in force."""
    r,y,s,v=table(folder,"reports.csv",("right","year","state","acre_feet")); y=floats(y).astype(int); v=floats(v); code=state_of(s,v)
    last=y.max() if last is None else last; keep=(y>=FIRST_DATA_YEAR)&(y<=last); names,at=np.unique(r.astype(str),return_inverse=True)
    q=np.full((len(names),last-FIRST_DATA_YEAR+1),np.nan); force=np.zeros(q.shape,bool); i,j=at[keep],y[keep]-FIRST_DATA_YEAR
    if len(np.unique(i*10000+j))<len(i): raise SystemExit("reports.csv: two reports for one right and year")
    q[i,j]=np.where(code[keep]==0,v[keep],np.where(code[keep]==1,0.,np.nan)); force[i,j]=code[keep]!=3
    return dict(name=names,q=q,force=force)

def read_points(folder,rights,years):
    r,p,lon,lat,a,b=table(folder,"points.csv",("right","point","longitude","latitude","first_year","last_year"))
    at={n:i for i,n in enumerate(rights["name"])}; keep=np.array([str(x) in at for x in r]); a,b=floats(a[keep]),floats(b[keep]); y=np.arange(FIRST_DATA_YEAR,FIRST_DATA_YEAR+years)
    on=(np.where(np.isfinite(a),a,-9999)[:,None]<=y)&(np.where(np.isfinite(b),b,9999)[:,None]>=y); i=np.array([at[str(x)] for x in r[keep]]); xy=miles(floats(lon[keep]),floats(lat[keep]))
    n=np.zeros((len(at),years)); np.add.at(n,i,on)
    return dict(right=i,xy=xy,share=np.where(on,1/np.maximum(n[i],1),0.))     # a report is divided equally among the right's points

def read_logs(folder):
    k,lon,lat,town,y,s,rock,mp=table(folder,"logs.csv",("log","longitude","latitude","town","year","specific_yield","rock_elevation","map_elevation"))
    y=floats(y); keep=y<LAST_JANUARY                                           # logs of wells drilled before the first forecast
    return dict(xy=miles(floats(lon),floats(lat))[keep],town=np.unique(town[keep].astype(str),return_inverse=True)[1],s=floats(s)[keep],rock=floats(rock)[keep],map=floats(mp)[keep])

# ------------------------------------------------------------------ shared tools
def distances(a,b): return np.sqrt(((a[:,None,:]-b[None,:,:])**2).sum(-1))
def squares(xy,side):
    c=np.floor(xy/side).astype(int); return np.unique(c,axis=0,return_inverse=True)[1].ravel()
def draw(g,n,times=RESAMPLES): return g.multinomial(n,np.full(n,1/n),times).astype(float)
def r3(x): return None if x is None or not np.isfinite(x) else round(float(x),3)
def shares(x,levels=(5,25,50,75,95)): return {str(p):r3(np.percentile(x,p)) for p in levels} if len(x)>=SMALL else None

# ------------------------------------------------------------------ 4.4, logs
def reach(logs):
    """Greatest distance to the nearest log at which the mean of the nearest five still beats the mean of all logs."""
    ok=np.isfinite(logs["s"]); xy,v,town=logs["xy"][ok],logs["s"][ok],logs["town"][ok]; n=len(v)
    if n<200: raise SystemExit(f"too few logs with a specific yield: {n}")
    names,t=np.unique(town,return_inverse=True); g=np.random.default_rng([SEED,1]); part=(g.permutation(len(names))%ROUNDS)[t]
    E=np.full((len(LOG_STEPS),n),np.nan); near=E.copy(); fifth=E.copy(); base=np.empty(n)
    for f in range(ROUNDS):
        te,tr=np.flatnonzero(part==f),np.flatnonzero(part!=f)
        if len(tr)<LOGS_USED: base[te]=np.nan; continue          # nothing to learn from: no answer in this round
        base[te]=(v[te]-v[tr].mean())**2
        for block in np.array_split(te,max(1,len(te)//500)):
            d=distances(xy[block],xy[tr])
            for a,h in enumerate(LOG_STEPS):
                q=np.where(d<h,np.inf,d); i=np.argpartition(q,LOGS_USED-1,1)[:,:LOGS_USED]; w=np.take_along_axis(q,i,1); full=np.isfinite(w).all(1)
                # A hidden log is never used: a test with fewer than five visible logs has no answer.
                k=block[full]; E[a,k]=(v[k]-v[tr][i[full]].mean(1))**2; near[a,k]=w[full].min(1); fifth[a,k]=w[full].max(1)
    # Mean squared errors on the same logs, one over the other. Distances count up to the first with too few tests.
    ok=np.isfinite(E); enough=[o.sum()>=LEAST_TESTS and len(np.unique(t[o]))>=LEAST_TEST_TOWNS for o in ok]; m=next((a for a,e in enumerate(enough) if not e),len(enough))
    size=np.array([base[o].mean() if o.any() else np.nan for o in ok[:m]]); flat=m==0 or not (size>1e-12*v.mean()**2).all()
    if flat: return dict(logs=int(n),townships=len(names),distance_miles=None,evaluable=False,neighbours_help=None,reason="too few tests" if m==0 else "the logs do not differ",mean_specific_yield=r3(v.mean()),spread_of_logs=r3(v.std()))
    ratio=np.array([E[a][ok[a]].mean() for a in range(m)])/size; smooth=rising(ratio,np.ones(m)); heavy=rising(ratio,np.array([base[o].sum() for o in ok[:m]])); good=np.flatnonzero(smooth<1); at=int(good[-1]) if len(good) else None; D=float(LOG_STEPS[at]) if len(good) else None
    return dict(rule="protocol 4.4, draft 9: logs nearer than each distance are hidden",logs=int(n),townships=len(names),distance_miles=D,evaluable=True,farthest_distance_with_enough_tests=float(LOG_STEPS[m-1]),
        neighbours_help=D is not None,spread_of_logs=r3(v.std()),mean_specific_yield=r3(v.mean()),error_at_the_distance_chosen=None if at is None else r3(np.sqrt(E[at][ok[at]].mean())),error_with_no_log_hidden=r3(np.sqrt(E[0][ok[0]].mean())),error_of_regional_mean=r3(np.sqrt(base.mean())),
        ratio_of_mean_squared_errors={str(float(h)):[r3(a),r3(b)] for h,a,b in zip(LOG_STEPS,ratio,smooth)},
        tests_and_townships={str(float(h)):[int(ok[a].sum()),len(np.unique(t[ok[a]]))] for a,h in enumerate(LOG_STEPS[:m])},
        distance_if_weighted_by_error=float(LOG_STEPS[np.flatnonzero(heavy<1)[-1]]) if (heavy<1).any() else None,       # shown beside it, decides nothing
        true_distance_of_first_and_fifth_log={str(float(h)):[r3(np.median(near[a][ok[a]])),r3(np.median(fifth[a][ok[a]]))] for a,h in enumerate(LOG_STEPS[:m])})

def site_yield(xy,logs,D):
    """Specific yield at each site: the mean of the nearest five logs if the nearest lies within D, or else the regional mean.
    Places are approximate, so a log within half a mile counts as the site's own whatever D is; only if no distance helps are none used."""
    ok=np.isfinite(logs["s"]); L,v=logs["xy"][ok],logs["s"][ok]; out=np.full(len(xy),v.mean()); own=np.zeros(len(xy),bool)
    if D is not None and len(v)>=LOGS_USED:          # the rule was tried with five logs, never with fewer
        d=distances(xy,L); i=np.argsort(d,1)[:,:LOGS_USED]; own=np.take_along_axis(d,i,1)[:,0]<=max(D,OWN_LOG); out[own]=v[i].mean(1)[own]
    return out,own

# ------------------------------------------------------------------ blocks and filling in
def block_members(sites_xy,points,radius):
    """Which points lie in which block."""
    out=[]
    for a in range(0,len(sites_xy),200):
        i,j=np.nonzero(distances(sites_xy[a:a+200],points["xy"])<=radius); out.append((i+a,j))
    return tuple(np.concatenate(x) for x in zip(*out))

def block_use(members,points,rights,n,q=None):
    """Block totals: with every report present, and with missing ones filled in by the protocol's section 3."""
    s,p=members; q=rights["q"] if q is None else q; T=q.shape[1]; r=points["right"][p]; w=points["share"][p]
    # one row for each right in each block
    key,at=np.unique(s*len(q)+r,return_inverse=True); share=np.zeros((len(key),T)); np.add.at(share,at,w); site,right=key//len(q),key%len(q)
    force=rights["force"][right]&(share>0); have=np.isfinite(q[right]); x=np.where(force,share*np.where(have,q[right],0),0.); gone=force&~have
    total=lambda z:np.stack([np.bincount(site,z[:,t],n) for t in range(T)],1)
    whole=total(gone.astype(float))==0; raw=np.where(whole,total(x),np.nan); full=raw.copy(); usual=np.full((n,T),np.nan)
    for t in range(LEAST_KNOWN,T):
        a=slice(max(0,t-WINDOW),t); k=(rights["force"][right][:,a]&have[:,a]); c=k.sum(1); m=np.where(c>=LEAST_KNOWN,np.where(k,np.nan_to_num(q[right][:,a]),0).sum(1)/np.maximum(c,1),np.nan)*share[:,t]
        m=np.where(force[:,t],m,0.); lost=np.bincount(site,~np.isfinite(m),n)>0; m0=np.nan_to_num(m); u=np.bincount(site,m0,n); u[lost]=np.nan; usual[:,t]=u
        with np.errstate(invalid="ignore",divide="ignore"): ok=~whole[:,t]&(u>0)&(np.bincount(site,np.where(gone[:,t],0,m0),n)/u>=COVER)
        full[ok,t]=(np.bincount(site,x[:,t],n)+np.bincount(site,np.where(gone[:,t],m0,0),n))[ok]
    return raw,full,usual

# ------------------------------------------------------------------ 4.2, radius
def demean(z,site,group):
    """Site means and division-year means removed jointly, on whatever site-years are present."""
    z=z.copy()
    for _ in range(500):
        old=z.copy()
        for k in (site,group): z-=(np.bincount(k,z)/np.maximum(np.bincount(k),1))[k]
        if np.abs(z-old).max()<1e-9: break
    return z

def radius(sites,H,rights,points,S,filled=True,radii=RADII):
    n=len(H); T=H.shape[1]-1; dh=np.diff(H,axis=1); X=[]
    for R in radii:
        raw,full,_=block_use(block_members(sites["xy"],points,R),points,rights,n); X.append(-(full if filled else raw)[:,:T]/(S[:,None]*np.pi*R*R*ACRES))
    X=np.stack(X); ok=np.isfinite(dh)&np.isfinite(X).all(0); ok&=(ok.sum(1)>=2)[:,None]; i,t=np.nonzero(ok)
    if len(np.unique(i))<SMALL: return dict(radius_miles=KEPT_RADIUS,chosen=False,reason="too few sites with levels and pumping",sites=int(len(np.unique(i))))
    grp=np.unique(sites["division"][i]*1000+t,return_inverse=True)[1]; site=np.unique(i,return_inverse=True)[1]
    y=demean(dh[ok],site,grp); P=[demean(x[ok],site,grp) for x in X]; E=np.stack([(y-p)**2 for p in P]); null=(y**2).mean(); m=E.mean(1); best=int(m.argmin())
    sq=squares(sites["xy"],RADIUS_SQUARE)[i]; sq=np.unique(sq,return_inverse=True)[1]; k=sq.max()+1; g=np.random.default_rng([SEED,2]); W=draw(g,k); cnt=np.bincount(sq,minlength=k)
    se=[float(((W@np.bincount(sq,E[a]-E[best],k))/np.maximum(W@cnt,1)).std()) for a in range(len(radii))]
    part=(g.permutation(k)%ROUNDS)[sq]; fitted=[]                               # the coefficient fitted, reported beside it
    for p in P:
        e=np.empty(len(y))
        for f in range(ROUNDS):
            out=part==f; b=max(0.,(p[~out]*y[~out]).sum()/max((p[~out]**2).sum(),1e-300)); e[out]=(y[out]-b*p[out])**2
        fitted.append(e.mean())
    chosen=bool(m[best]<null); pick=next(a for a in range(len(radii)) if m[a]-m[best]<=se[a]+1e-15)
    return dict(radius_miles=float(radii[pick]) if chosen else KEPT_RADIUS,chosen=chosen,reason=None if chosen else "no candidate beats predicting no difference",
        years_filled_in_used=filled,sites=int(site.max()+1),site_years=int(len(y)),squares=int(k),error_over_no_difference={str(R):r3(a/null) for R,a in zip(radii,m)},
        standard_error_of_difference={str(R):r3(a/null) for R,a in zip(radii,se)},fitted_version_would_choose=float(radii[int(np.argmin(fitted))]),fitted_error_over_no_difference={str(R):r3(a/null) for R,a in zip(radii,fitted)})

# ------------------------------------------------------------------ section 3, filled-in reports
def filled(sites,rights,points,R,shortfall=None):
    """Hide real reports, fill them in, compare. One pooled error: 95% of filled-in block totals lie within it."""
    mem=block_members(sites["xy"],points,R); n=len(sites["xy"]); raw,_,_=block_use(mem,points,rights,n); q=rights["q"]; has=rights["force"]&np.isfinite(q)
    here=np.unique(points["right"][mem[1]]); inside=np.zeros(len(q),bool); inside[here]=True; f=rights["force"][inside]; out={}; g=np.random.default_rng([SEED,3])
    lost=float((f&~np.isfinite(q[inside])).sum()/max(f.sum(),1))
    for kind in ("random years","runs of three years","dry years"):
        if kind=="dry years" and shortfall is None: continue
        err=[]
        for _ in range(HIDE_REPEATS):
            if kind=="random years": hide=g.random(q.shape)<HIDE
            elif kind=="dry years": w=np.where(shortfall>0,3.,1.); hide=g.random(q.shape)<HIDE*w/w.mean()
            else:
                a=g.random(q.shape)<HIDE/3; hide=a.copy(); hide[:,1:]|=a[:,:-1]; hide[:,2:]|=a[:,:-2]
            r2,f2,u=block_use(mem,points,rights,n,np.where(hide&has,np.nan,q)); k=np.isfinite(raw)&~np.isfinite(r2)&np.isfinite(f2)&(u>0); err.append(np.abs(f2-raw)[k]/u[k])
        out[kind]=np.concatenate(err)
    pooled=np.concatenate(list(out.values())); enough=len(pooled)>=200; e=float(np.percentile(pooled,95)) if enough else None
    # The pattern with the largest error decides: which one the real gaps follow is unknown.
    worst=max((float(np.percentile(v,95)) for v in out.values() if len(v)>=200),default=None)
    return dict(error95_of_usual_pumping=r3(e),error95_worst_pattern=r3(worst),limit=FILL_LIMIT,filling_in_allowed=bool(worst is not None and worst<=FILL_LIMIT),block_years_tested=int(len(pooled)),
        by_pattern={k:r3(np.percentile(v,95)) if len(v)>=200 else None for k,v in out.items()},share_of_reports_missing=r3(lost),headline_rests_on_incomplete_records=bool(lost>.02))

# ------------------------------------------------------------------ 4.3, wells moving together
def together(sites,H,R):
    dh=np.diff(H,axis=1); use=np.isfinite(dh).sum(1)>=PAIR_YEARS; x=dh[use]; xy=sites["xy"][use]; n=len(x); edge=np.array(BANDS,float); B=len(edge)-1
    if n<50: raise SystemExit(f"too few wells with five yearly changes: {n}")
    has=np.isfinite(x); local=np.where(has,x-np.nanmean(x,0),0.); shared=np.where(has,x-np.nanmean(x),0.); H1=has.astype(float); i,j=np.triu_indices(n,1); d=np.sqrt(((xy[i]-xy[j])**2).sum(1)); k=d<edge[-1]; i,j,d=i[k],j[k],d[k]
    k=(has[i]&has[j]).sum(1)>=PAIR_YEARS; i,j,d=i[k],j[k],d[k]; b=np.digitize(d,edge)-1; blk=squares((xy[i]+xy[j])/2,PAIR_SQUARE); m=blk.max()+1; W=draw(np.random.default_rng([SEED,4]),m); res={}
    for name,z in (("before",shared),("after",local)):
        num=(z[i]*z[j]).sum(1); a=(z[i]**2*H1[j]).sum(1); c=(z[j]**2*H1[i]).sum(1); half=((z[i]-z[j])**2*H1[i]*H1[j]).sum(1)/2; cnt=(H1[i]*H1[j]).sum(1)
        S=[np.bincount(blk*B+b,v,m*B).reshape(m,B) for v in (num,(a+c)/2,half,cnt)]; t=[s.sum(0) for s in S]
        with np.errstate(invalid="ignore",divide="ignore"):
            rho=t[0]/t[1]; dr=(W@S[0])/(W@S[1]); res[name]=(rho,np.nanpercentile(dr,2.5,axis=0),np.nanpercentile(dr,97.5,axis=0),t[2]/t[3])
    pairs=np.bincount(b,minlength=B); up=res["after"][2]; below=np.where((pairs>0)&np.isfinite(up),up<LINE,False)
    first=next((a for a in range(B) if below[a:].all()),None); D=NOT_ESTABLISHED if first is None else float(edge[first])
    side=max(2*D,4*R); show=lambda v,a:None if pairs[a]<SMALL else r3(v[a])
    return dict(range_miles=D,established=first is not None,wells=int(n),pairs=int(len(i)),square_side_miles=float(min(side,LARGEST_SQUARE)),side_limited=bool(side>LARGEST_SQUARE),
        bands=[dict(miles=f"{BANDS[a]} to {BANDS[a+1]}",pairs=int(pairs[a]),correlation_before=show(res["before"][0],a),correlation_after=show(res["after"][0],a),lower=show(res["after"][1],a),upper=show(res["after"][2],a),half_mean_squared_difference=show(res["after"][3],a)) for a in range(B)])

# ------------------------------------------------------------------ 4.5, corrections
def corrections(folder):
    """Each right-year once: its earliest dated copy against its latest, by the age of the report at the first."""
    c,r,y,s,v=table(folder,"copies.csv",("copy_year","right","year","state","acre_feet")); c,y=floats(c).astype(int),floats(y).astype(int); v=floats(v); code=state_of(s,v); copies=np.unique(c)
    if len(copies)<2: return dict(possible=False,reason="fewer than two dated copies",copies=len(copies))
    right=np.unique(r.astype(str),return_inverse=True)[1]; key=right.astype(np.int64)*10000+y; o=np.lexsort((c,key)); key,c,y,v,code=key[o],c[o],y[o],v[o],code[o]
    if ((key[1:]==key[:-1])&(c[1:]==c[:-1])).any(): raise SystemExit("copies.csv: a right-year appears twice in one copy")
    first=np.flatnonzero(np.r_[True,key[1:]!=key[:-1]]); last=np.r_[first[1:],len(key)]-1; k=(last>first)&(code[first]!=3)&(code[last]!=3); a,b=first[k],last[k]; age=c[a]-y[a]; n=len(a)
    if n<SMALL: return dict(possible=False,reason="too few right-years in more than one copy",right_years=int(n))
    both=(code[a]==0)&(code[b]==0); ratio=np.where(both,v[b]/np.where(both,v[a],1),np.nan); moved=both&(np.abs(ratio-1)>1e-9)
    def show(m):
        k=m&both; q=m&moved; few=m.sum()<SMALL
        return dict(right_years=int(m.sum()),amounts=int(k.sum()),share_changed=None if k.sum()<SMALL else r3(q.sum()/k.sum()),share_raised=None if q.sum()<SMALL else r3((ratio[q]>1).mean()),
            ratio_late_to_early=shares(ratio[q]),share_changing_state=None if few else r3((code[a][m]!=code[b][m]).mean()),
            from_state_to_state={STATES[f]:({STATES[t]:r3((code[b][m&(code[a]==f)]==t).mean()) for t in range(3)} if (m&(code[a]==f)).sum()>=SMALL else int((m&(code[a]==f)).sum())) for f in range(3)})
    ages={("4 or more" if g==4 else str(g)):show((age==g) if g<4 else (age>=4)) for g in range(5)}
    return dict(possible=True,copies=[int(x) for x in copies],all=show(np.ones(n,bool)),by_age_of_report_in_first_copy=ages)

# ------------------------------------------------------------------ section 5, bedrock map
def bedrock(logs):
    """Height of the rock in a log less its height on the map. Added to the map in the disturbed rerun."""
    ok=np.isfinite(logs["rock"])&np.isfinite(logs["map"]); e=(logs["rock"]-logs["map"])[ok]; xy=logs["xy"][ok]; n=len(e)
    if n<200: return dict(possible=False,reason="too few logs that reach rock",logs=int(n))
    i,j=np.triu_indices(min(n,3000),1); p=np.random.default_rng([SEED,5]).permutation(n)[:3000]; d=np.sqrt(((xy[p][i]-xy[p][j])**2).sum(1)); x=np.clip(e,*np.percentile(e,[1,99])); x=(x-x.mean())[p]; b=np.digitize(d,BANDS)-1; near={}
    for a in range(len(BANDS)-1):
        k=b==a; near[f"{BANDS[a]} to {BANDS[a+1]} miles"]=r3((x[i[k]]*x[j[k]]).mean()/(x**2).mean()) if k.sum()>=SMALL else int(k.sum())
    return dict(possible=True,logs=int(n),mean_feet=r3(e.mean()),standard_deviation_feet=r3(e.std()),feet_by_percent=shares(e,tuple(range(5,100,5))),share_within_10_feet=r3((np.abs(e)<=10).mean()),likeness_of_errors_by_distance=near)

# ------------------------------------------------------------------ the run
def run(what,folder):
    folder=Path(folder); all_=what=="all"; out={}
    logs=read_logs(folder) if what!="corrections" and what!="together" else None
    if what in ("all","logs","radius","filled"): out["logs"]=reach(logs)
    if what in ("all","radius","filled","together"):
        sites=read_sites(folder); H,late=read_levels(folder,sites); out["januaries_after_1998_dropped_unread"]=late
    R=KEPT_RADIUS
    if what in ("all","radius","filled"):
        S,own=site_yield(sites["xy"],logs,out["logs"]["distance_miles"]); out["sites_with_logs_near_enough"]=int(own.sum()); out["sites"]=len(S)
        rights=read_reports(folder); points=read_points(folder,rights,rights["q"].shape[1]); early=dict(rights,q=rights["q"][:,:LAST_JANUARY-FIRST_DATA_YEAR],force=rights["force"][:,:LAST_JANUARY-FIRST_DATA_YEAR]); pe=dict(points,share=points["share"][:,:LAST_JANUARY-FIRST_DATA_YEAR])
        out["radius"]=radius(sites,H,early,pe,S); R=out["radius"]["radius_miles"]
        if what!="radius":
            dry=folder/"dry_years.csv"; w=None
            if dry.exists():
                y,x=table(folder,"dry_years.csv",("year","dry")); d=dict(zip(floats(y).astype(int),floats(x))); w=np.array([d.get(FIRST_DATA_YEAR+t,0.) for t in range(rights["q"].shape[1])])
            out["filled"]=filled(sites,rights,points,R,w)
            if not out["filled"]["filling_in_allowed"]:
                out["radius"]=radius(sites,H,early,pe,S,filled=False); R=out["radius"]["radius_miles"]; out["note"]="filling in was not allowed, so the radius was chosen again from complete years alone"
    if what in ("all","together"): out["together"]=together(sites,H,R); out["together"]["radius_used"]=R
    if what in ("all","corrections"): out["corrections"]=corrections(folder)
    if what in ("all","bedrock"): out["bedrock"]=bedrock(logs)
    out["files"]={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(folder.glob("*.csv"))}
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument("what",choices=("all","logs","radius","filled","together","corrections","bedrock")); p.add_argument("folder"); p.add_argument("--out")
    a=p.parse_args(); text=json.dumps(run(a.what,a.folder),indent=1)
    if a.out: Path(a.out).write_text(text+"\n")
    print(text)
if __name__=="__main__": main()
