"""The reports beside the verdict, registration protocol section 8. They decide nothing, and no figure here can change a check.

Tried on made-up places only. Everything opens with the seal of stage 3, since each of these figures is a score:
  report(raw,sealed,...)      the headline's own forecasts read in parts: by drought, period, pumping, group of need and the like
  run(raw,sealed,name,...)    the whole test once more with one thing changed, one name of `variants` at a time
  climate_run(raw,sealed,rain,...)          src/climate.py beside the tracker, on the same site-years
  satellite(raw,sealed,land,rain,...)       src/watered_land.py; reads a failure only where stage 4 has found one
Outside trials all four ask for the registered recipe of the test, that of the reports (REPORTS), the registered draws and resamples, and the
result of stage 4 for the same inputs. Each says which inputs of its own it read, by their mark.
raw: the Place as the converters give it, before X.keep. The seal must be that of X.keep(raw).
A part with fewer than 20 sites is given as a count alone (protocol 11). Many parts are looked at, so that some will lead or
trail by luck; the intervals are not widened for that, and no part is a finding by itself."""
from __future__ import annotations
import csv, hashlib, json
from dataclasses import replace
from pathlib import Path
import numpy as np
import climate as C, scoring as X, watered_land as L
from find_droughts import FOLDER, droughts, load
from well_model import med

LEAST_SITES=20; TEN=10; RIVALS=("R7","R7L"); OFFICIAL_LINE=30.; LOWER=-10.; HIGHER=10.
NEAR_LIMIT=((81,99),(162,198))                          # acres within a tenth of a limit between groups of need
POINTS=("r1_50_20","r1_60_30"); POWER=X.NEED.with_suffix(".csv")
NOTE="beside the verdict; decides nothing"; REPORTS=X.REGISTERED.with_name("report_recipe.json"); OWN=("beside.py",)
r4=lambda x:None if x is None or not np.isfinite(x) else round(float(x),4)

# ------------------------------------------------------------------ opened by the seal alone
LOADED={m.name:hashlib.sha256(m.read_bytes()).hexdigest() for m in X.scripts(OWN)}

def recipe():
    """One mark for the reports: that of the test, every script and setting that they run through, and the files these read."""
    if {m.name:hashlib.sha256(m.read_bytes()).hexdigest() for m in X.scripts(OWN)}!=LOADED: raise ValueError("a script was changed after it was loaded")
    return hashlib.sha256(json.dumps([X.recipe(),LOADED,X.settings(OWN),[hashlib.sha256(Path(f).read_bytes()).hexdigest() for f in (FOLDER/"kansas_division_precipitation.csv",POWER)]],sort_keys=True).encode()).hexdigest()

def marked(x):
    """The mark of an input that only a report reads: the same for the same content."""
    d=hashlib.sha256()
    def add(x):
        if isinstance(x,dict):
            for k in sorted(x,key=str): d.update(f"|{k}|".encode()); add(x[k])
        else: d.update(X.plain(x))
    add(x); return d.hexdigest()

class Opened:
    """The headline's forecasts once a seal has let them be seen, bound to that whole seal and to what they said then. `opened` alone makes one."""
    def __init__(self,p,f,extra,sealed,trial): self.p,self.f,self.extra,self.inputs,self.seal,self.trial=p,f,extra,sealed["inputs"],X.seal_mark(sealed),trial; self.held=self.content()
    def content(self): return marked(dict(f=self.f,extra=self.extra,place=X.fingerprint(self.p)))

def allowed(p,sealed,resamples,trial,result):
    """Outside a trial: nothing but the registered test, scored already. A result that is handed in must be that of stage 4 for this seal, in a trial too."""
    if result is not None: X.result_of(result,sealed,trial)
    if trial: return
    if sealed["draws"]!=X.DRAWS or resamples!=X.RESAMPLES: raise ValueError("not the registered number of draws or resamples; a trial must be called one")
    X.registered(p)
    if not REPORTS.exists() or json.loads(REPORTS.read_text())["recipe"]!=recipe(): raise ValueError("the scripts and settings of the reports are not those that were registered")
    if result is None: raise ValueError("the reports come after stage 4, and its result is not given")

def enter(raw,sealed,resamples,trial,ready,result):
    """The one door of every report. ready: what `opened` gave for the same place and seal, to spare a second computation of the headline; anything else is refused."""
    if ready is None: return opened(raw,sealed,trial,resamples,result)
    p=X.keep(raw); allowed(p,sealed,resamples,trial,result)
    if not isinstance(ready,Opened) or ready.trial!=trial or ready.seal!=X.seal_mark(sealed) or not ready.inputs==sealed["inputs"]==X.fingerprint(p,sealed["draws"]): raise ValueError("the forecasts at hand were not opened by this seal")
    if ready.content()!=ready.held: raise ValueError("the forecasts at hand were changed after they were opened")
    return ready

def opened(raw,sealed,trial=False,resamples=X.RESAMPLES,result=None):
    """The headline's forecasts and the extra versions of the tracker, once stage 3 allows a score to be seen; None where the counts fall short."""
    p=X.keep(raw); allowed(p,sealed,resamples,trial,result)
    if X.fingerprint(p,sealed["draws"])!=sealed["inputs"]: raise ValueError("stage 3 was run on other inputs, code or settings")
    X.ready(p); f,extra=with_versions(p,sealed["draws"]); c=X.counts(p,f)
    if X.mask_of(f)!=sealed["made"] or c!=sealed["counts"]: raise ValueError("the forecasts and counts of stage 3 are not those of these inputs")
    return Opened(p,f,extra,sealed,trial) if c["go_ahead"] else None

def with_versions(p,draws,with_R4=True):
    """The forecasts, and from the same draws: the margin-only version, the one that credits unexpected water, the sum of what the
    balance leaves unexplained since the crossing, whether that crossing may lie before the record, and R4 started again after a gap."""
    kept=X.tracker; seen=[]
    def watch(h,q,S,E,**k):
        a=kept(h,q,S,E,**k); b=a["tracker"]["book"]; T=q.shape[1]; known=np.isfinite(b["coverage"]).any(1); start=np.where(known.any(1),known.argmax(1),T)[:,None]
        on=b["active"]&~b["unknown"]; left=np.where(on.any(1),(on&(b["cross"]<=start+1)).sum(1)>on.sum(1)/2,False)          # most draws date the crossing to the first years in which one can be seen
        seen.append((a["margin"]["flag"],a["credit"]["flag"],med(np.where(on,b["residual"],np.nan),axis=1),left,q)); return a
    X.tracker=watch
    try: f=X.forecasts(p,draws,with_R4=with_R4)
    finally: X.tracker=kept
    shape=f["y"].shape; out={k:np.full(shape,np.nan) for k in ("margin","credit","unexplained","R4 again")}; out["may_begin_before"]=np.zeros(shape,bool)
    for j,(m,c,u,left,q) in enumerate(seen):
        ok=f["open"][:,j]
        for k,v in (("margin",m),("credit",c),("unexplained",u)): out[k][:,j]=np.where(ok,v,np.nan)
        out["may_begin_before"][:,j]=ok&left
        if with_R4:
            for i in np.flatnonzero(ok): out["R4 again"][i,j]=memory_after_a_gap(q[i],X.stream(p.name[i],f["years"][j],"R4"))
    return f,out

def memory_after_a_gap(x,g):
    """R4 from the year after the last gap on. Without a gap it is R4 itself, with the same draws."""
    gap=np.flatnonzero(~np.isfinite(x)); return X.slowing_down(x[gap[-1]+1:] if len(gap) else x,g)

# ------------------------------------------------------------------ one line of a table
def line(p,f,where,flags=None,resamples=X.RESAMPLES):
    """Hits, false alarms and J of the tracker and both trend rivals on the site-years `where`, all on those that every one of them can score.
    flags: {name: warnings} in place of the two rivals."""
    flags=flags or {n:f["flag"][X.NAMES.index(n)] for n in RIVALS}; t=f["flag"][0]; use=where&np.isfinite(t)&np.isfinite(f["y"])
    for v in flags.values(): use=use&np.isfinite(v)
    n=int(use.any(1).sum()); out=dict(sites=n,forecasts=int(use.sum()),forecasts_before_a_collapse=int((use&(f["y"]==1)).sum()))
    if n<LEAST_SITES: return dict(out,scores=f"fewer than {LEAST_SITES} sites: a count alone")
    c={k:X.tallies(v,f["y"],use) for k,v in {"tracker":t,**flags}.items()}; ends=X.interval(p.xy,p.side,{k:[c["tracker"],c[k]] for k in flags},resamples)
    for k,v in c.items(): a=v.sum(0); out[k]=dict(hit_rate=r4(a[0]/a[1]) if a[1] else None,false_alarm_rate=r4(a[2]/a[3]) if a[3] else None,J=r4(X.J(a)))
    for k in flags: e=ends[k]["ends"]; v=X.J(c["tracker"].sum(0))-X.J(c[k].sum(0)); out["lead_over_"+k]=dict(lead=r4(v),exact=[float(x) if np.isfinite(x) else None for x in (v,*((np.nan,np.nan) if e is None else e))],interval=None if e is None else [r4(e[0]),r4(e[1])],squares=ends[k]["squares"])
    return out

# ------------------------------------------------------------------ periods and droughts
def spells(wet=False):
    """(division code, first year, last year) of every drought by the rule of src/find_droughts.py or, with `wet`, of its mirror:
    a run of years in the wettest third of 1901 to 2000 with at least one in the wettest fifth."""
    return [(int(code),r[0],r[-1]) for (code,_),by in load().items() for r in droughts({y:-x for y,x in by.items()} if wet else by)[0]]

def during(p,years,spans):
    """Site-years whose forecast year lies in one of these spells of the site's own division."""
    out=np.zeros((len(p.name),len(years)),bool)
    for d,a,b in spans: out|=(p.division==d)[:,None]&((years>=a)&(years<=b))[None]
    return out

def reaching(p,years,span):
    """Site-years of a drought's division whose five years hold a January that belongs to it, from the one after its first year to the one
    after its last. Collapses and quiet cases go together, so that leaving them out selects nothing by its outcome."""
    d,a,b=span; return (p.division==d)[:,None]&((years+1<=b+1)&(years+X.HORIZON>=a+1))[None]

def causes(p,f):
    """The kind of the first collapse in the horizon of each forecast: 0 outside any drought, 1 in a drought and already on course, 2 in a drought and not on course."""
    out=np.full(f["y"].shape,-1); done=out>=0
    for i,a in X.collapses(f["h"],p.floor):
        J=p.first+a; dry=next((d for d in p.droughts if d[0]==p.division[i] and d[1]+1<=J<=d[2]+1),None); kind=0 if dry is None else 1 if X.on_course(f["h"][i],p.floor[i],dry[1]-p.first) is True else 2
        here=(J-f["years"]>=1)&(J-f["years"]<=X.HORIZON)&~done[i]; out[i,here]=kind; done[i]|=here
    return out

# ------------------------------------------------------------------ wells that vanished
def both_ways(flags,y,open_):
    """Lowest and highest value of the tracker's hit rate, false-alarm rate and J, and of its lead over each other forecaster, over every way
    of filling in the outcomes that are not known, the same for both sides. Exact, by going through how many of them collapse and
    giving the collapses first to the forecasts where they help, or hurt, most. Each window is taken as free of the others. In truth the five-year windows
    of one well share Januaries, and not every combination could have happened: these are outer bounds, and the true range is no wider. The range is that
    of the completions that give a figure; `undefined` says of which figures some completion leaves none, as where every window in question ends in a collapse."""
    t=flags["tracker"]; out={}; undefined={}
    def ends(d,use):
        """d: -1, 0 or 1 for each forecast. The figure is the mean of d where a collapse follows less its mean where none does."""
        k=use&np.isfinite(y); a,b=d[k&(y==1)],d[k&(y==0)]; u=np.sort(d[use&~np.isfinite(y)]); n=len(u); run=np.r_[0,np.cumsum(u)]; m=np.arange(n+1); low,high=run[m],run[n]-run[n-m]
        with np.errstate(invalid="ignore",divide="ignore"): v=[(a.sum()+x)/(len(a)+m)-(b.sum()+run[n]-x)/(len(b)+n-m) for x in (low,high)]
        ok=np.isfinite(v).all(0); return ((float(np.min(v[0][ok])),float(np.max(v[1][ok]))) if ok.any() else (np.nan,np.nan)),bool((~ok).any())
    rate=lambda hit,n,up,down:((hit/(n+down) if n+down else 1. if up else np.nan,(hit+up)/(n+up) if n+up else 0. if down else np.nan),bool(n==0))          # n: known cases of the class; up, down: unknown ones that were warned of, or not
    made=open_&np.isfinite(t); k=made&np.isfinite(y); u=t[made&~np.isfinite(y)]; warned,quiet=int((u==1).sum()),int((u==0).sum()); a,b=((t[k&(y==v)]==1).sum() for v in (1,0)); A,B=((k&(y==v)).sum() for v in (1,0))
    out["hit_rate"],undefined["hit_rate"]=rate(a,A,warned,quiet); out["false_alarm_rate"],undefined["false_alarm_rate"]=rate(b,B,warned,quiet); out["J"],undefined["J"]=ends(t,made)
    for n,v in flags.items():
        if n!="tracker": use=made&np.isfinite(v); out[n],undefined[n]=ends(np.where(use,t-v,0),use)
    return out,undefined

UNSETTLED="cannot be settled from these bounds"
def worst_interval(p,f,resamples):
    """The lower end of the tracker's interval where unknown outcomes are filled in against it: a collapse where it was silent, none where it warned."""
    t=f["flag"][0]; y=f["y"]; use=f["open"]&np.isfinite(t); return X.interval(p.xy,p.side,{"x":[X.tallies(t,np.where(np.isfinite(y),y,1-t),use)]},resamples)["x"]["ends"]

def vanished(p,f,resamples=X.RESAMPLES):
    """Protocol 8 and design 4.8: the checks on the scores, held against every admissible outcome of the windows left unresolved."""
    t,y,h=f["flag"][0],f["y"],f["h"]; lost=f["open"]&np.isfinite(t)&~np.isfinite(y); flags={n:f["flag"][i] for i,n in enumerate(X.NAMES)}; b,undefined=both_ways(flags,y,f["open"]); why=dict(record_ends=0,record_goes_on_after_a_gap=0); last={"up to 5 feet above the floor":0,"5 to 15 feet":0,"more than 15 feet":0}
    for i,j in zip(*np.nonzero(lost)):
        c=f["years"][j]-p.first; why["record_goes_on_after_a_gap" if np.isfinite(h[i,c+X.HORIZON+1:]).any() else "record_ends"]+=1
        m=h[i,c]-p.floor[i]; last["up to 5 feet above the floor" if m<=5 else "5 to 15 feet" if m<=15 else "more than 15 feet"]+=1
    e=worst_interval(p,f,resamples); say=lambda n,lo,hi:"not evaluable" if not np.isfinite([lo,hi]).all() else UNSETTLED if lo<=0<hi or undefined[n] else "passes in every case" if lo>0 else "fires in every case"
    checks=dict(R2=say("hit_rate",b["hit_rate"][0]-.5+1e-12,b["hit_rate"][1]-.5+1e-12),R3=say("false_alarm_rate",.3-b["false_alarm_rate"][1]+1e-12,.3-b["false_alarm_rate"][0]+1e-12),**{n:say(n,*b[n]) for n in X.NAMES[1:]})
    return dict(windows_left_unresolved=int(lost.sum()),sites=int(lost.any(1).sum()),by_reason=why,by_level_at_the_forecast=last,warned={n:int((lost&(v==1)).sum()) for n,v in flags.items()},
        about_the_range="outer bounds, as if every window were free of the others; the true range is no wider",lowest_and_highest={k:[r4(v[0]),r4(v[1])] for k,v in b.items()},some_completion_gives_no_figure=undefined,checks=checks,tracker_interval_with_all_of_them_against_it=None if e is None else [r4(x) for x in e],
        scores_survive=bool(all(v=="passes in every case" for v in checks.values()) and e is not None and e[0]>0),not_examined="the reruns and R6; “robust” is not said on the strength of this table alone")

# ------------------------------------------------------------------ the two older gates
def older_gates(c):
    """The two gates of the design's section 4.5 that no longer decide: ten collapses, and an 80% chance of clearing R1 at the two old settings of
    hits and false alarms. The chance is read from the simulated case that asks for most without asking for more than was found, at the run shares beside the share found."""
    out=dict(ten_collapses=dict(found=c["sites_that_collapse"],met=bool(c["sites_that_collapse"]>=TEN))); rows=[r for r in csv.DictReader(open(POWER,newline="")) if float(r["steady"])==.02 and float(r["rho"])==.3 and r["unequal"]=="False" and float(r["pos_multiplier"])==1 and float(r["qpos"])==float(r["qneg"])==.7]
    low,high=c["share_changing"],c["share_changing_at_most"]; shares={max([s for s in X.SHARES if s<=low],default=min(X.SHARES)),min([s for s in X.SHARES if s>=high],default=max(X.SHARES))}
    fits=[r for r in rows if float(r["share"]) in shares and int(r["B"])<=c["sites"] and int(r["D"])<=c["sites_that_collapse"] and int(r["G"])<=c["separate_events"]]
    for k in POINTS:
        best=[max((float(r[k]) for r in fits if float(r["share"])==s),default=np.nan) for s in shares]; v=min(best); out["chance_of_clearing_"+k]=dict(chance=r4(v),met=None if not np.isfinite(v) else bool(v>=.8))
    return out

# ------------------------------------------------------------------ the report
def report(raw,sealed,group=None,acres=None,wet=(),resamples=X.RESAMPLES,trial=False,ready=None,result=None):
    """group and acres: {site number: name of its group of need, and the acres each well served}. wet: wet spells, as p.droughts holds the dry ones.
    ready: what `opened` gave for the same raw and seal, to spare a second computation of the headline. result: that of stage 4."""
    a=enter(raw,sealed,resamples,trial,ready,result)
    if a is None: return dict(verdict="not enough evidence",note="nothing is scored")
    p,f,extra=a.p,a.f,a.extra; years=f["years"]; all_=np.ones(f["y"].shape,bool); row=lambda w,flags=None:line(p,f,w,flags,resamples); site=lambda x:np.asarray(x,bool)[:,None]&all_
    dry,moist=during(p,years,p.droughts),during(p,years,wet); m=f["moved"]; out=dict(note=NOTE,headline=a.inputs,own_inputs=dict(groups=marked(group),acres=marked(acres),wet_spells=marked(list(wet))),all=row(all_))
    if (dry&moist).any(): raise ValueError("a year both dry and wet")
    out["pumping_read"]={"from a dated copy":row(f["dated"]),"as corrected later":row(~f["dated"])}; out["strictly_historical_forecasts"]=dict(number=0,reason="the bedrock is of one later version for every forecast (protocol 5)")
    out["changing_and_steady"]={k:row(m==v) for k,v in (("changing",1),("steady",0),("inactive",2))}; out["changing_and_steady"]["not known"]=row(np.isnan(m))
    out["filled_in_reports"]={"forecasts with a filled-in year":row(f["filled"]),"forecasts without":row(~f["filled"]),"sites with one at any time":row(site(f["filled"].any(1))),"sites without":row(site(~f["filled"].any(1)))}
    out["periods"]={"in a drought":row(dry),"in a wet spell":row(moist),"in ordinary years":row(~dry&~moist)}
    out["droughts"]=[dict(division=int(d),first_year=int(a),last_year=int(b),forecasts_made_in_it=row(during(p,years,[(d,a,b)])),without_forecasts_made_in_it=row(~during(p,years,[(d,a,b)])),without_forecasts_that_reach_into_it=row(~reaching(p,years,(d,a,b)))) for d,a,b in p.droughts if b>=years[0]]
    k=causes(p,f); y=f["y"]; made=np.isfinite(f["flag"][:3]).all(0)&(y==1)
    out["hits_by_cause"]={w:dict(sites=int((made&(k==v)).any(1).sum()),**({n:r4(float(f["flag"][i][made&(k==v)].mean())) for i,n in enumerate(X.NAMES[:3])} if (made&(k==v)).any(1).sum()>=LEAST_SITES else {})) for v,w in enumerate(("outside any drought","in a drought, already on course","in a drought, not on course"))}
    if group is not None:
        g=np.array([group[n] for n in p.name]); out["groups_of_need"]={str(v):row(site(g==v)) for v in sorted(set(g))}
    if acres is not None:
        near=np.array([any(a<=acres[n]<=b for a,b in NEAR_LIMIT) for n in p.name]); out["near_a_limit_between_groups"]={"near":row(site(near)),"without them":row(site(~near))}
    u=extra["unexplained"]; early=extra["may_begin_before"]; versions={"margin only":extra["margin"],"unexpected water credited":extra["credit"]}; one=lambda w:row(w,versions)
    out["versions_of_the_tracker"]=dict(all=one(all_),**{"no resource debt running":one(~np.isfinite(u)),"more water than the balance explains":one(u>0),"less, or as much":one(u<=0),"crossing may lie before the record":one(early),"crossing on record":one(np.isfinite(u)&~early)})
    out["R7b"]=dict(what_it_is="a check that the figures are passed on rightly; no second evidence",rule="the constant percentage read from the thickness that the margin implies",same_warnings_as_R7=same_as_R7(p,f))
    out["R4_started_again_after_a_gap"]=dict(row(np.isfinite(f["flag"][4]),{"R4":f["flag"][4],"R4 started again":extra["R4 again"]}),answers_only_where_started_again=int((np.isfinite(extra["R4 again"])&~np.isfinite(f["flag"][4])).sum()))
    out["vanished_wells"]=vanished(p,f,resamples); out["older_gates"]=older_gates(sealed["counts"]); return out

def same_as_R7(p,f):
    """R7b, worked out from the stored margin plus the floor, must give R7's warnings: a check that the figures are passed on rightly, by the same rule on both sides. It cannot find a fault in the rule itself;
    src/beside_checks.py holds that against a calculation of its own."""
    for j,t in enumerate(f["years"]):
        h=f["h"][:,:t-p.first+1]; a=X.trend((h-p.floor[:,None])+p.floor[:,None],False,p.floor)["flag"]; k=f["open"][:,j]
        if not np.array_equal(a[k],f["flag"][1][k,j],equal_nan=True): return False
    return True

# ------------------------------------------------------------------ the test once more with one thing changed
def variants(raw,floors=None,yields=None,flagged=None,longer=None):
    """{name: Place}. floors: {name: (floor in feet, year since it was known)}, sites in the order of raw: one-third and two-thirds of the plateau, half of
    each group's own standard, shared and individual floors, the shared floor at sites without a log, a calculated floor for the largest group.
    yields: {name: (s_mean, s_error, holds)}: every log whatever its date, the federal map of 1984 (which names no materials: None). flagged: Januaries that the Survey marked.
    longer: a Place that holds the years before 1990 as well. The ground goes with the headline alone, since no run here moves the rock."""
    raw=replace(raw,ground=None,rock_errors=None); move=lambda by:replace(raw,floor=np.where(raw.floor+by>0,raw.floor+by,np.nan)); known=np.isfinite(raw.floor)
    out={"without filled-in reports":replace(raw,fill=False),"without bridged Januaries":replace(raw,bridged=False),"floor 10 feet lower":move(LOWER),"floor 10 feet higher":move(HIGHER),
        "floor at the official 30 feet (the official line)":replace(raw,floor=np.where(known,OFFICIAL_LINE,np.nan))}
    new={**{k:replace(raw,floor=np.asarray(v[0],float),since=np.asarray(v[1],int)) for k,v in (floors or {}).items()},**{k:replace(raw,s_mean=np.asarray(v[0],float),s_error=np.asarray(v[1],float),holds=v[2]) for k,v in (yields or {}).items()}}
    if flagged is not None: new["flagged readings removed"]=replace(raw,level=np.where(flagged,np.nan,raw.level))
    if longer is not None:
        if longer.first>=raw.first or list(longer.name)!=list(raw.name): raise ValueError("the longer record is not one of the same sites with earlier years")
        new["with the years before 1990"]=replace(longer,ground=None,rock_errors=None)
    if set(new)&set(out): raise ValueError("two runs under one name")
    return {**out,**new}

EXPECTED_RUNS=("without filled-in reports","without bridged Januaries","floor 10 feet lower","floor 10 feet higher","floor at the official 30 feet (the official line)","floor at one-third of the plateau","floor at two-thirds of the plateau","floor at half of each group's standard",
    "shared floors","individual floors","every log, whatever its date","the federal map of 1984","flagged readings removed","with the years before 1990")

def run(raw,sealed,name,changed,resamples=X.RESAMPLES,trial=False,ready=None,result=None):
    """The test on the Place `changed`, beside the headline: its own scores, and both on the site-years that the two have in common, so that a
    change in the readings can be told from a change in who is read. A common site-year may hold another outcome in the two, as where the floor differs."""
    if name not in EXPECTED_RUNS: raise ValueError(f"no run of this name is listed: {name}")
    a=enter(raw,sealed,resamples,trial,ready,result)
    if a is None: return dict(run=name,verdict="not enough evidence",note="nothing is scored")
    p,f=a.p,a.f; b=X.keep(changed); g=X.forecasts(b,sealed["draws"],with_R4=False); c=X.counts(b,g); at={n:i for i,n in enumerate(p.name)}; both=lambda f:np.isfinite(f["flag"][:3]).all(0)&np.isfinite(f["y"])
    k=[(at[n],i) for i,n in enumerate(b.name) if n in at]; i,j=(np.array(x,int) for x in zip(*k)) if k else (np.zeros(0,int),)*2; ty=[int(np.flatnonzero(g["years"]==t)[0]) if t in g["years"] else -1 for t in f["years"]]; here,there=np.zeros(f["y"].shape,bool),np.zeros(g["y"].shape,bool)
    for q,r in enumerate(ty):
        if r>=0: same=both(f)[i,q]&both(g)[j,r]; here[i,q]=same; there[j,r]=same
    return dict(run=name,note=NOTE,inputs=X.fingerprint(b,sealed["draws"]),headline=sealed["inputs"],result=line(b,g,np.ones(g["y"].shape,bool),resamples=resamples),sites_that_collapse=c["sites_that_collapse"],separate_events=c["separate_events"],sites_kept=len(b.name),sites_kept_in_the_headline=len(p.name),
        on_common_forecasts=dict(headline=line(p,f,here,resamples=resamples),this_run=line(b,g,there,resamples=resamples)))

def missing_runs(rows,sealed):
    """Names that section 8 lists and no run has, for the report to say plainly; a run made beside another headline stops the work."""
    for r in rows:
        if r.get("run") not in EXPECTED_RUNS: raise ValueError(f"no run of this name is listed: {r.get('run')}")
        if r.get("headline")!=sealed["inputs"]: raise ValueError(f"{r['run']}: made beside another headline, or it does not say beside which")
    names=[r["run"] for r in rows]
    if len(set(names))<len(names): raise ValueError("a run appears twice")
    return [n for n in EXPECTED_RUNS if n not in names]

# ------------------------------------------------------------------ the climate run and the satellite check, through the same door
def climate_run(raw,sealed,rain,resamples=X.RESAMPLES,trial=False,ready=None,result=None):
    """The tracker beside the three versions of src/climate.py and the straight line, all on the site-years that every one of them can score.
    A gain of `climate` that `rain alone` has as well is no gain from the balance of pumping and inflow."""
    a=enter(raw,sealed,resamples,trial,ready,result)
    if a is None: return dict(verdict="not enough evidence",note="nothing is scored")
    f,new=C.forecasts(a.p,rain,sealed["draws"]); flags={**{n:new[n][0] for n in C.VERSIONS},"R7L":f["flag"][2]}; y=f["y"]; made=np.isfinite(f["flag"][0])&np.isfinite(y); use=made&np.all([np.isfinite(v) for v in flags.values()],0)
    scores=line(a.p,f,np.ones(y.shape,bool),flags,resamples); few="scores" in scores          # the error of a chance is a score like any other
    return dict(note=NOTE,headline=a.inputs,own_inputs=dict(rain=marked(rain)),scores=scores,error_of_the_stated_chance=scores["scores"] if few else {n:r4(float(((new[n][1]-y)[use]**2).mean())) for n in new},forecasts_of_the_headline_without_an_answer_here=int((made&~use).sum()))

def satellite(raw,sealed,land,rain,resamples=X.RESAMPLES,trial=False,ready=None,result=None):
    """The satellite check. One of the three fixed readings is given only where the result of stage 4 is a failure. land: sites in the order of raw."""
    a=enter(raw,sealed,resamples,trial,ready,result)
    if a is None: return dict(verdict="not enough evidence",note="nothing is scored")
    at={n:i for i,n in enumerate(raw.name)}; r=L.report(a.p,a.f,land[[at[n] for n in a.p.name]],rain,lambda p,f,w:line(p,f,w,resamples=resamples),failed=result is not None and result["verdict"]=="fail"); return dict(r,headline=a.inputs,own_inputs=dict(land=marked(land),rain=marked(rain)))
