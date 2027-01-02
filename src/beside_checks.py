"""Checks of beside.py by hand and on made-up places, each also run with an error put in. Run: python src/beside_checks.py (about eight minutes)"""
import csv, itertools, json, warnings
from dataclasses import replace
from pathlib import Path
import numpy as np, beside as B, climate as C, materials as M, scoring as X, scoring_worlds as W, watered_land as L
from scoring_checks import small
n=np.nan; RAW=W.place(3,120,gaps=.03); P=X.keep(RAW); DRAWS=30
class let_through:
    """The counts taken as enough, since a small place never has them."""
    def __enter__(self): self.kept=X.meets; X.meets=lambda *a:True
    def __exit__(self,*a): X.meets=self.kept
with let_through(): SEALED=X.stage_three(P,DRAWS)
F,EXTRA=B.with_versions(P,DRAWS)
def refused(f,*a,**k):
    try: f(*a,**k)
    except ValueError: return True
    return False

def opened_by_the_seal_alone():
    """No score without enough counts, with a forged go-ahead, with other inputs, or with fewer draws than registered."""
    honest=X.stage_three(P,DRAWS); assert refused(B.report,RAW,dict(honest,counts=dict(honest["counts"],go_ahead=True)),trial=True); a=B.report(RAW,honest,trial=True); b=B.run(RAW,honest,B.EXPECTED_RUNS[0],RAW,20,True); assert a["verdict"]==b["verdict"]=="not enough evidence" and "all" not in a and "result" not in b
    with let_through(): assert refused(B.report,RAW,SEALED) and refused(B.opened,replace(RAW,range_miles=11.),SEALED,True) and B.opened(RAW,SEALED,True) is not None
    with let_through():
        a=B.opened(RAW,SEALED,True); assert not refused(B.report,RAW,SEALED,resamples=20,trial=True,ready=a) and B.report(RAW,SEALED,resamples=20,trial=True,ready=a)["headline"]==SEALED["inputs"]
        for bad in ((P,F,EXTRA),B.Opened(P,F,EXTRA,dict(SEALED,inputs="x"),True),B.Opened(P,F,EXTRA,SEALED,False)): assert all(refused(f,RAW,SEALED,*more,resamples=20,trial=True,ready=bad) for f,more in DOORS)          # a tuple, another seal, no trial
        assert refused(B.report,replace(RAW,range_miles=11.),SEALED,resamples=20,trial=True,ready=a) and refused(B.report,RAW,SEALED,resamples=20,trial=True,ready=a,result=dict(inputs="x",verdict="fail",trial=""))
        for other in (dict(SEALED,made="wrong"),dict(SEALED,counts=dict(SEALED["counts"],go_ahead=False)),dict(SEALED,counts=dict(SEALED["counts"],sites=1))): assert all(refused(f,RAW,other,*more,resamples=20,trial=True,ready=a) for f,more in DOORS)          # the same inputs, another seal
        for hold,key in ((a.f,"flag"),(a.f,"y"),(a.extra,"margin")):                                          # one figure changed after the door was passed
            v=hold[key]; i=tuple(np.argwhere(np.isfinite(v))[0]); was=v[i]; v[i]=1-was
            try: assert all(refused(f,RAW,SEALED,*more,resamples=20,trial=True,ready=a) for f,more in DOORS),key
            finally: v[i]=was
        a.p.floor[0]+=1
        try: assert refused(B.report,RAW,SEALED,resamples=20,trial=True,ready=a)
        finally: a.p.floor[0]-=1
        assert not refused(B.report,RAW,SEALED,resamples=20,trial=True,ready=a) and all(refused(B.run,RAW,SEALED,name,RAW,20,True,a) for name in ("mistyped run","",None))
    small_=[0]; keep=X.meets; X.meets=lambda *a:True
    try: assert refused(B.opened,RAW,dict(SEALED,made="other"),True)
    finally: X.meets=keep

def registered_or_a_trial():
    """Outside a trial every door asks for the registered recipe of the test, that of the reports, the registered draws and resamples, the materials, and the result of stage 4 for the same inputs."""
    import tempfile
    h=np.tile(np.eye(len(M.VALUE))[0],(*RAW.s_mean.shape,1)); raw=replace(RAW,holds=h,s_mean=h@M.VALUE,ground=None); p=X.keep(raw); d=Path(tempfile.mkdtemp()); kept=X.REGISTERED,B.REPORTS,X.DRAWS,X.RESAMPLES,C.WIDTH
    def says(seal,result,**k):
        out=set()
        for f,more in DOORS:
            try: f(raw,seal,*more,result=result,**k); out.add("taken")
            except ValueError as e: out.add(str(e))
        assert len(out)==1,out; return out.pop()
    with let_through():
        try:
            X.REGISTERED,B.REPORTS,X.DRAWS,X.RESAMPLES=d/"a.json",d/"b.json",DRAWS,20; seal=X.stage_three(p,DRAWS); k=dict(resamples=20); good={}
            assert "the code and settings" in says(seal,None,**k); X.REGISTERED.write_text(json.dumps(dict(recipe=X.recipe()))); good=X.stage_four(p,seal,resamples=20); assert good["verdict"] in ("fail","incomplete") and "of the reports" in says(seal,good,**k); mark=B.recipe(); B.REPORTS.write_text(json.dumps(dict(recipe=mark)))
            assert "after stage 4" in says(seal,None,**k) and "another test" in says(seal,dict(good,inputs="x"),**k) and "another test" in says(seal,X.stage_four(p,seal,resamples=20,trial=True),**k) and "no result of stage 4" in says(seal,seal,**k) and "no result of stage 4" in says(seal,dict(inputs=seal["inputs"],verdict="fail"),**k) and "changed after" in says(seal,dict(good,verdict="pass"),**k) and "draws or resamples" in says(seal,good,resamples=10) and says(seal,good,**k)=="taken"
            C.WIDTH*=2; assert B.recipe()!=mark and "of the reports" in says(seal,good,**k); C.WIDTH/=2; assert B.recipe()==mark and {"beside.py","climate.py","watered_land.py","find_droughts.py"}<={m.name for m in X.scripts(B.OWN)}
        finally: X.REGISTERED,B.REPORTS,X.DRAWS,X.RESAMPLES,C.WIDTH=kept

def climate_and_satellite_through_the_door():
    """The climate run on common site-years, with its chances; the satellite check reads a failure only where stage 4 found one; each names the inputs it read."""
    with let_through():
        a=B.opened(RAW,SEALED,True); k=dict(resamples=20,trial=True,ready=a); c=B.climate_run(RAW,SEALED,RAIN[0],**k); f,new=C.forecasts(P,RAIN[0],DRAWS); use=np.isfinite(f["flag"][0])&np.isfinite(f["flag"][2])&np.isfinite(f["y"])
        for v in C.VERSIONS: use&=np.isfinite(new[v][0])
        assert c["scores"]["forecasts"]==use.sum()>300 and set(c["error_of_the_stated_chance"])=={"tracker",*C.VERSIONS} and c["error_of_the_stated_chance"]["climate"]==round(float(((new["climate"][1]-f["y"])[use]**2).mean()),4) and "lead_over_rain alone" in c["scores"] and c["own_inputs"]["rain"]!=B.marked({d:{y:v+1 for y,v in r.items()} for d,r in RAIN[0].items()})
        gone={**RAIN[0],1:{y:v for y,v in RAIN[0][1].items() if y%5}}; d=B.climate_run(RAW,SEALED,gone,**k); assert d["forecasts_of_the_headline_without_an_answer_here"]>100 and d["scores"]["forecasts"]+d["forecasts_of_the_headline_without_an_answer_here"]==int((np.isfinite(F["flag"][0])&np.isfinite(F["y"])).sum()) and None not in d["error_of_the_stated_chance"].values(); d=B.climate_run(RAW,SEALED,{**RAIN[0],1:{y:(v if y%5 else n) for y,v in RAIN[0][1].items()}},**k); e=B.climate_run(RAW,SEALED,gone,**k); assert d["scores"]==e["scores"] and d["error_of_the_stated_chance"]==e["error_of_the_stated_chance"]          # a year without a figure is a year that is not there
       
        s=lambda **q:B.satellite(RAW,SEALED,LAND,RAIN[0],**k,**q)["reading_of_the_failure"]; made=X.stage_four(P,SEALED,resamples=20,trial=True); r=lambda verdict:(lambda v:dict(v,mark=X.content_mark(v)))(dict(made,verdict=verdict)); assert "did not fail" in s() and all("did not fail" in s(result=r(v)) for v in ("incomplete","pass")) and s(result=r("fail")) in L.READINGS and refused(s,result=dict(made,verdict="fail" if made["verdict"]!="fail" else "pass"))
        seen=[]; kept=L.report; L.report=lambda p,f,land,*a,**q:seen.append(land) or {}
        try: B.satellite(RAW,SEALED,LAND,RAIN[0],**k)
        finally: L.report=kept
        assert all(np.array_equal(seen[0][i],LAND[int(v.split()[1])],equal_nan=True) for i,v in enumerate(P.name)); json.dumps(c)

def no_score_for_a_handful():
    """With fewer than 20 sites the climate run gives counts alone, the error of its stated chances included; with 20 it gives both."""
    with let_through():
        for sites in (19,20):
            raw=W.place(12,30,truth="unrelated",copies=False,rain=RAIN); p=X.keep(raw); f,new=C.forecasts(p,RAIN[0],8); made=np.isfinite(f["flag"][:3]).all(0)&np.isfinite(f["y"])&np.all([np.isfinite(new[v][0]) for v in C.VERSIONS],0); use=np.flatnonzero(made.any(1))[:sites]; names=set(p.name[use]); k=np.array([v in names for v in raw.name]); raw=replace(raw,floor=np.where(k,raw.floor,n),since=np.where(k,raw.since,-1))
            r=B.climate_run(raw,X.stage_three(X.keep(raw),8),RAIN[0],resamples=10,trial=True); assert r["scores"]["sites"]==sites; few=r["error_of_the_stated_chance"]
            if sites<20: assert isinstance(few,str) and "count alone" in few and "tracker" not in r["scores"]
            else: assert set(few)=={"tracker",*C.VERSIONS} and "tracker" in r["scores"]

def the_percentage_rule_by_itself():
    """R7 from a calculation of its own: the middle slope of all pairs of the last five logarithms, carried five years on. The comparison of R7b cannot see a fault in the rule, since both its sides use it; this one does."""
    assert B.same_as_R7(P,F); seen=0
    for j,t in enumerate(F["years"]):
        for i in np.flatnonzero(F["open"][:,j]):
            v=F["h"][i,t-P.first-4:t-P.first+1]; k=[a for a in range(5) if v[a]==v[a]]; slope=np.median([(np.log(v[b])-np.log(v[a]))/(b-a) for a in k for b in k if b>a]); start=np.median([np.log(v[a])-slope*(a-4) for a in k]); want=any(np.exp(start+slope*m)<=P.floor[i] for m in range(1,6)) or v[4]<=P.floor[i]
            if len(k)==5: seen+=1; assert F["flag"][1][i,j]==want,(i,t)
    assert seen>1000
    kept=X.trend; X.trend=lambda h,*a,**k:dict(flag=np.zeros(len(h)))
    try: assert B.same_as_R7(P,dict(F,flag=np.where(np.isfinite(F["flag"]),0.,n)))
    finally: X.trend=kept

def the_same_forecasts():
    """The warnings read here are the headline's own, and watching the tracker leaves it as it was."""
    g,_=B.with_versions(P,DRAWS); assert X.tracker is KEPT; f=X.forecasts(P,DRAWS); assert all(np.array_equal(f[k],g[k],equal_nan=True) for k in ("flag","y","open"))

def lines_by_loop():
    """One line against plain counting; both rivals and the tracker on the same site-years; under 20 sites a count alone."""
    where=F["moved"]==0; fl=F["flag"].copy(); fl[1][::3]=n; f=dict(F,flag=fl); x=B.line(P,f,where,resamples=30); t,a,b=fl[:3]; got={k:[0]*4 for k in "tab"}; sites=set()
    for i,j in np.argwhere(where):
        v=(t[i,j],a[i,j],b[i,j],F["y"][i,j])
        if any(z!=z for z in v): continue
        sites.add(i)
        for k,w in zip("tab",v): got[k][0 if v[3]==1 else 2]+=w; got[k][1 if v[3]==1 else 3]+=1
    J={k:v[0]/v[1]-v[2]/v[3] for k,v in got.items()}; assert x["sites"]==len(sites) and x["forecasts"]==got["t"][1]+got["t"][3] and x["tracker"]["J"]==round(J["t"],4) and x["lead_over_R7"]["lead"]==round(J["t"]-J["a"],4) and x["lead_over_R7L"]["lead"]==round(J["t"]-J["b"],4)
    few=B.line(P,F,where&(np.arange(len(P.name))<19)[:,None],resamples=30); assert few["sites"]<20 and "tracker" not in few and "lead_over_R7" not in few

def parts_add_up():
    """Every split divides the whole: forecasts and collapses of its parts add up to those of all."""
    ids=RAW.name
    kept=X.changing; X.changing=lambda q:(np.where(np.arange(len(q))%5==0,n,kept(q)[0]),)                                # some forecasts of unknown status, which a small place may lack
    try:
        with let_through(): r=B.report(RAW,X.stage_three(P,DRAWS),group={k:"abc"[i%3] for i,k in enumerate(ids)},acres={k:60+i for i,k in enumerate(ids)},wet=[(0,2015,2016),(1,2006,2007)],resamples=20,trial=True)
    finally: X.changing=kept
    json.dumps(r); assert r["changing_and_steady"]["not known"]["forecasts"]>0; whole=lambda *v:[sum(x[k] for x in v) for k in ("forecasts","forecasts_before_a_collapse")]; all_=whole(r["all"]); assert all_[0]>500 and r["note"]==B.NOTE
    for k in ("pumping_read","changing_and_steady","periods","groups_of_need","near_a_limit_between_groups"): assert whole(*r[k].values())==all_,k
    x=r["filled_in_reports"]; assert whole(x["forecasts with a filled-in year"],x["forecasts without"])==whole(x["sites with one at any time"],x["sites without"])==all_ and x["forecasts with a filled-in year"]["forecasts"]>0
    for d in r["droughts"]: assert whole(d["forecasts_made_in_it"],d["without_forecasts_made_in_it"])==all_ and d["without_forecasts_that_reach_into_it"]["forecasts"]<all_[0]
    x=r["versions_of_the_tracker"]; assert whole(x["no resource debt running"],x["more water than the balance explains"],x["less, or as much"])==whole(x["all"])==whole(x["no resource debt running"],x["crossing may lie before the record"],x["crossing on record"]) and r["R7b"]["same_warnings_as_R7"] is True
    k=B.causes(P,F); assert ((F["y"]==1)<=(k>=0)).all() and not ((k>=0)&(F["y"]==0)).any()

def droughts_by_hand():
    """A drought of 2006 and 2007 owns the Januaries 2007 and 2008; forecasts of 2002 to 2007 reach into it, in its own division alone."""
    y=np.arange(1998,2012); p=small(np.full((2,23),20.),1990,division=np.array([0,1]),droughts=((0,2006,2007),)); d=p.droughts[0]; a,b=B.during(p,y,[d]),B.reaching(p,y,d); assert y[a[0]].tolist()==[2006,2007] and y[b[0]].tolist()==list(range(2002,2008)) and not a[1].any() and not b[1].any()
    flat=[40.]*17; sink=[40.]*12+[37.,34,31,28,25]; h=[flat+[9.]*7,sink+[9.]*7,[40.]*20+[9.]*4,flat+[9.]*7]; p=small(h,1990,division=np.array([0,0,0,1]),droughts=((0,2006,2007),)); f=dict(h=p.level,y=np.full((4,8),n),years=np.arange(2000,2008)); k=B.causes(p,f)            # January 2007 falls in the drought, January 2010 after it
    assert k[0].tolist()==[-1,-1]+[2]*5+[-1] and k[1].tolist()==[-1,-1]+[1]*5+[-1] and k[2].tolist()==[-1]*5+[0]*3 and k[3].tolist()==[-1,-1]+[0]*5+[-1]

def spells_from_rainfall():
    """Dry spells are those of the published list; wet ones are the droughts of a record turned upside down."""
    with open(Path(B.__file__).resolve().parents[1]/"data/rainfall/droughts_found.csv",newline="") as f: assert sorted(B.spells())==sorted((int(r["division_code"]),int(r["first_year"]),int(r["last_year"])) for r in csv.DictReader(f))
    from find_droughts import load
    want=[]
    for (code,_),by in load().items():
        top=sorted((by[y] for y in range(1901,2001)),reverse=True); wet=[y for y in by if by[y]>=top[33]-1e-9]; very=top[19]*.2+top[20]*.8; runs=[[y] for y in wet if y-1 not in wet]         # the 34th wettest year stands exactly on the line and belongs to the third
        for r in runs:
            while r[-1]+1 in wet: r.append(r[-1]+1)
            if max(by[y] for y in r)>=very: want.append((int(code),r[0],r[-1]))
    assert sorted(B.spells(True))==sorted(want) and not {(d,y) for d,a,b in want for y in range(a,b+1)}&{(d,y) for d,a,b in B.spells() for y in range(a,b+1)}

def every_admissible_outcome():
    """The bounds against every one of the 2 to the power of k ways to fill in what is unknown."""
    for s in range(12):
        g=np.random.default_rng(s); m=14; y=(g.random(m)<.4).astype(float); y[:2]=[0,1]; y[-7:]=n; t,a=((g.random(m)<v).astype(float) for v in (.5,.4)); a[g.integers(2,m)]=n; b=B.both_ways(dict(tracker=t,R7=a),y,np.ones(m,bool)); b,no=b; J=lambda v,z,k:v[k&(z==1)].mean()-v[k&(z==0)].mean(); got=[]; assert not any(no.values())
        for fill in itertools.product((0,1),repeat=7): z=np.r_[y[:7],fill]; k=np.isfinite(a); got.append((J(t,z,np.ones(m,bool)),J(t,z,k)-J(a,z,k),t[z==1].mean(),t[z==0].mean()))
        got=np.array(got); np.testing.assert_allclose([b["J"],b["R7"],b["hit_rate"],b["false_alarm_rate"]],np.c_[got.min(0),got.max(0)],atol=1e-12)
    for y0 in ([1.]*3,[0.]*3,[],[1.,0.]):                                                                 # one class known, or none: the range of the completions that give a figure, and a word where some give none
        for s in range(6):
            g=np.random.default_rng([s,len(y0)]); m=len(y0)+5; t,a=((g.random(m)<.5).astype(float) for _ in "ab"); b,no=B.both_ways(dict(tracker=t,R7=a),np.r_[y0,[n]*5],np.ones(m,bool)); got=[]
            for fill in itertools.product((0.,1.),repeat=5): z=np.r_[y0,fill]; p,q=z==1,z==0; mean=lambda v,k:v[k].mean() if k.any() else n; got.append((mean(t,p)-mean(t,q),mean(t-a,p)-mean(t-a,q),mean(t,p),mean(t,q)))
            got=np.array(got); np.testing.assert_allclose([b["J"],b["R7"],b["hit_rate"],b["false_alarm_rate"]],np.c_[np.nanmin(got,0),np.nanmax(got,0)],atol=1e-12); assert [no[k] for k in ("J","R7","hit_rate","false_alarm_rate")]==np.isnan(got).any(0).tolist()
    b,_=B.both_ways(dict(tracker=np.array([1.,0.,1.,0.])),np.array([1.,0.,n,n]),np.ones(4,bool)); assert b["J"]==(0.,1.)               # windows that share Januaries: in truth 2/3 in either case, so that these are outer bounds
    w=lambda *v:tuple(float(X.outcomes(np.array([[20.,20,20,*v,20,20,20]]),c,np.array([10.]))[0]) for c in (0,1)); assert {w(a,b) for a in (5.,20.) for b in (5.,20.)}=={(0.,0.),(1.,1.)}

def vanished_wells_can_undo_it():
    """A lead that outcomes nobody knows could overturn is said to depend on them; one that nothing overturns is said to survive; a single check that depends is enough to refuse the word."""
    m=60; y=np.zeros((m,4)); y[:,1]=1; good=y.copy(); bad=1-y; h=np.full((m,30),20.); p=small(h,1990,xy=np.c_[np.arange(m)*100.,np.zeros(m)]); flag=np.stack([good,bad,bad,bad,bad]); f=dict(flag=flag,y=y,open=y>=0,h=h,years=np.arange(2010,2014)); a=B.vanished(p,f,50); assert a["windows_left_unresolved"]==0 and a["scores_survive"]
    u=y.copy(); u[5:,:]=n; b=B.vanished(p,dict(f,y=u),50); assert b["windows_left_unresolved"]==220 and not b["scores_survive"] and b["checks"]["R7"]==B.UNSETTLED and "outer bounds" in b["about_the_range"] and b["by_reason"]=={"record_ends":0,"record_goes_on_after_a_gap":220} and b["warned"]["tracker"]==55 and b["by_level_at_the_forecast"]["5 to 15 feet"]==220
    u=y.copy(); u[0,0]=n; c=B.vanished(p,dict(f,y=u),50); assert c["scores_survive"] and c["lowest_and_highest"]["J"][0]<1
    h=h.copy(); h[:,24:]=n; assert B.vanished(p,dict(f,h=h,y=np.where(np.arange(4)>1,n,y)),50)["by_reason"]=={"record_ends":120,"record_goes_on_after_a_gap":0}
    u=np.where(np.arange(4)==1,n,y); d=B.vanished(p,dict(f,y=u),50); assert d["some_completion_gives_no_figure"]["J"] and not d["scores_survive"] and d["checks"]["R7"]==B.UNSETTLED and d["lowest_and_highest"]["J"][0] is not None; json.dumps(d)
    same=np.stack([good,bad,good,bad,bad]); assert B.vanished(p,dict(f,flag=same),50)["checks"]["R7L"]=="fires in every case"

def memory_starts_again():
    """R4 without a gap is R4 itself; after a gap only the later years count, and ten of them are needed."""
    g=np.random.default_rng(3); x=np.cumsum(g.standard_normal(24)); one=lambda x:B.memory_after_a_gap(x,np.random.default_rng(5)); assert one(x)==X.slowing_down(x,np.random.default_rng(5))
    y=x.copy(); y[5]=n; assert np.isnan(X.slowing_down(y,np.random.default_rng(5))) and one(y)==X.slowing_down(x[6:],np.random.default_rng(5)); y[15]=n; assert np.isnan(one(y)); y=x.copy(); y[[2,8]]=n; assert one(y)==X.slowing_down(x[9:],np.random.default_rng(5)); k=np.isfinite(F["flag"][4]); assert k.any() and (EXTRA["R4 again"][k]==F["flag"][4][k]).all() and (np.isfinite(EXTRA["R4 again"])&~k).any()

def versions_are_the_models_own():
    """Margin-only and credited warnings against a plain run of the model at one year; the two part ways from the tracker somewhere."""
    q=replace(P,copies=()); f,x=B.with_versions(q,DRAWS,False); j=6; t=f["years"][j]; c=t-q.first; raw,full,_=X.block_use(X.block_members(q.xy,q.points,q.radius),q.points,dict(q=q.q,force=q.force),len(q.name)); feet=np.pi*q.radius**2*X.ACRES; h=f["h"][:,:c+1]; full=full[:,:c]/feet
    z=np.stack([X.stream(a,t).standard_normal((3,DRAWS)) for a in q.name]); u=np.stack([X.stream(a,t,"u").random(DRAWS) for a in q.name]); S=np.clip(q.s_mean[:,c,None]+q.s_error[:,c,None]*z[:,0],.01,.45); r=X.fit(h,full,.1,(u,z[:,1]),draws=DRAWS,minimum=X.LEAST,s_draws=S); a=X.tracker(X.bridge(h),full,r["S"],r["E"],floor=q.floor); k=f["open"][:,j]
    for v in ("margin","credit"): np.testing.assert_array_equal(x[v][k,j],a[v]["flag"][k]); assert np.isnan(x[v][~k,j]).all()
    b=a["tracker"]["book"]; on=b["active"]&~b["unknown"]; off=k&~on.any(1); assert off.any() and np.isnan(x["unexplained"][off,j]).all(); i=int(np.flatnonzero(k&on.any(1))[0]); assert abs(x["unexplained"][i,j]-np.median(b["residual"][i][on[i]]))<1e-12 and (np.isfinite(x["unexplained"])>=x["may_begin_before"]).all() and x["may_begin_before"].any() and (x["credit"]!=f["flag"][0])[f["open"]].any()

def one_thing_changed():
    """Each run changes what its name says and nothing else; the headline against itself gives itself; above a higher floor fewer site-years stand open."""
    lost=np.zeros(RAW.level.shape,bool); lost[0,5]=True; v=B.variants(RAW,floors={"shared floors":(np.full(120,31.),np.full(120,1996))},yields={"every log, whatever its date":(RAW.s_mean*1.1,RAW.s_error,None)},flagged=lost); changed=lambda p:[k for k in ("level","bed","floor","since","q","s_mean","s_error","fill","bridged","sigma","copies") if not (getattr(p,k) is getattr(RAW,k) or np.array_equal(getattr(p,k),getattr(RAW,k),equal_nan=getattr(p,k) is not None and np.asarray(getattr(p,k)).dtype.kind=="f"))]
    assert {k:changed(p) for k,p in v.items()}=={"without filled-in reports":["fill"],"without bridged Januaries":["bridged"],"floor 10 feet lower":["floor"],"floor 10 feet higher":["floor"],"floor at the official 30 feet (the official line)":["floor"],"shared floors":["floor","since"],"every log, whatever its date":["s_mean"],"flagged readings removed":["level"]}
    k=np.isfinite(RAW.floor); assert (v["floor 10 feet lower"].floor[k]==RAW.floor[k]-10).all() and (v["floor 10 feet higher"].floor[k]==RAW.floor[k]+10).all() and np.isnan(v["floor at the official 30 feet (the official line)"].floor[~k]).all() and np.isnan(B.variants(replace(RAW,floor=np.full(120,8.)))["floor 10 feet lower"].floor).all()
    with let_through(): a=B.run(RAW,SEALED,"every log, whatever its date",RAW,20,True); b=B.run(RAW,SEALED,"floor 10 feet higher",v["floor 10 feet higher"],20,True); c=B.run(RAW,SEALED,"individual floors",replace(RAW,floor=np.where(np.arange(120)%2,n,RAW.floor),since=np.where(np.arange(120)%2,-1,RAW.since)),20,True)
    x=a["on_common_forecasts"]; assert x["headline"]==x["this_run"]==a["result"] and a["inputs"]==SEALED["inputs"]==b["headline"]!=b["inputs"] and b["result"]["forecasts"]<a["result"]["forecasts"]
    x=b["on_common_forecasts"]; assert 0<x["headline"]["forecasts"]==x["this_run"]["forecasts"]<=min(a["result"]["forecasts"],b["result"]["forecasts"])
    x=c["on_common_forecasts"]; assert x["headline"]["forecasts"]==x["this_run"]["forecasts"]==c["result"]["forecasts"]<a["result"]["forecasts"] and x["headline"]["tracker"]==x["this_run"]["tracker"]              # half the sites gone, the rest read as before
    assert refused(B.variants,RAW,longer=RAW) and refused(B.variants,RAW,floors={"floor 10 feet lower":(RAW.floor,RAW.since)})

def earlier_years():
    """The years before 1990 enter by a longer record of the same sites, matched by calendar year and by site number."""
    long=replace(W.place(3,60,first=1984),ground=None); short=replace(long,first=1990,level=long.level[:,6:],q=long.q[:,6:],force=long.force[:,6:],s_mean=long.s_mean[:,6:],s_error=long.s_error[:,6:],points=dict(long.points,share=long.points["share"][:,6:]),copies=()); long=replace(long,copies=()); v=B.variants(short,longer=long)["with the years before 1990"]; o=np.random.default_rng(1).permutation(60)
    mixed=replace(v,**{k:getattr(v,k)[o] for k in ("name","xy","division","district","level","bed","floor","since","s_mean","s_error")},ground=None)
    with let_through(): s=X.stage_three(X.keep(short),20); a,b=(B.run(short,s,"with the years before 1990",x,20,True) for x in (v,mixed))
    assert a["on_common_forecasts"]["headline"]["forecasts"]==a["on_common_forecasts"]["this_run"]["forecasts"]>200 and a["on_common_forecasts"]["headline"]==b["on_common_forecasts"]["headline"] and a["result"]["tracker"]==b["result"]["tracker"]

def nothing_left_unsaid():
    """A run that section 8 lists and nobody made is named; one made twice, or beside another headline, stops the work."""
    r=[dict(run=k,headline=SEALED["inputs"]) for k in B.EXPECTED_RUNS]; assert B.missing_runs(r,SEALED)==[] and B.missing_runs(r[1:],SEALED)==[B.EXPECTED_RUNS[0]] and refused(B.missing_runs,r+r[:1],SEALED) and refused(B.missing_runs,[dict(r[0],headline="x")],SEALED) and refused(B.missing_runs,[dict(run=r[0]["run"])],SEALED) and refused(B.missing_runs,[dict(r[0],run="a run of no known name")],SEALED)
    assert set(B.variants(RAW))<=set(B.EXPECTED_RUNS)

def older_gates_by_hand():
    """Ten collapses, and the chance of clearing R1, read from the simulated cases by a plain search."""
    c=dict(sites=1050,sites_that_collapse=85,separate_events=25,share_changing=.12,share_changing_at_most=.13); g=B.older_gates(c); rows=list(csv.DictReader(open(B.POWER,newline=""))); pick=lambda s,k:max(float(r[k]) for r in rows if (r["steady"],r["rho"],r["unequal"],r["qpos"],r["pos_multiplier"])==("0.02","0.3","False","0.7","1.0") and float(r["share"])==s and int(r["B"]) in (200,400,1000) and int(r["D"]) in (20,40,80) and int(r["G"]) in (5,10,20))
    for k in B.POINTS: v=min(pick(.1,k),pick(.2,k)); assert g["chance_of_clearing_"+k]==dict(chance=round(v,4),met=v>=.8)
    assert g["ten_collapses"]==dict(found=85,met=True) and not B.older_gates(dict(c,sites_that_collapse=9))["ten_collapses"]["met"] and B.older_gates(dict(c,sites=100))["chance_of_clearing_r1_50_20"]["met"] is None

KEPT=X.tracker; RAIN=W.weather(3); LAND=.4*np.exp(.08*np.random.default_rng(6).standard_normal((120,RAW.q.shape[1]))); LAND[:,np.arange(LAND.shape[1])+RAW.first<1997]=n; DOORS=((B.report,()),(B.run,(B.EXPECTED_RUNS[0],RAW)),(B.climate_run,(RAIN[0],)),(B.satellite,(LAND,RAIN[0])))
CHECKS=(opened_by_the_seal_alone,registered_or_a_trial,climate_and_satellite_through_the_door,no_score_for_a_handful,the_percentage_rule_by_itself,the_same_forecasts,lines_by_loop,parts_add_up,droughts_by_hand,spells_from_rainfall,every_admissible_outcome,vanished_wells_can_undo_it,memory_starts_again,versions_are_the_models_own,one_thing_changed,earlier_years,nothing_left_unsaid,older_gates_by_hand)
SOURCE=Path(B.__file__).read_text()
def text(old,new):
    if SOURCE.count(old)!=1: raise SystemExit(f"the passage to change is there {SOURCE.count(old)} times: {old}")
    return SOURCE.replace(old,new)
ERRORS=(
    ("scores shown on the word of the caller",text('or c!=sealed["counts"]: raise','or False: raise').replace('if c["go_ahead"] else None','if sealed["counts"]["go_ahead"] else None'),opened_by_the_seal_alone),
    ("other inputs let in",text('if X.fingerprint(p,sealed["draws"])!=sealed["inputs"]:','if False:'),opened_by_the_seal_alone),
    ("fewer draws or resamples let through",text('if sealed["draws"]!=X.DRAWS or resamples!=X.RESAMPLES:','if False:'),registered_or_a_trial),
    ("forecasts at hand taken on the caller's word",text('if not isinstance(ready,Opened) or ready.trial!=trial or ready.seal!=X.seal_mark(sealed) or not ready.inputs==sealed["inputs"]==X.fingerprint(p,sealed["draws"]): raise','if False: raise'),opened_by_the_seal_alone),
    ("a report before registration",text("    X.registered(p)\n",""),registered_or_a_trial),
    ("reports by scripts that were not registered",text('if not REPORTS.exists() or json.loads(REPORTS.read_text())["recipe"]!=recipe(): raise','if False: raise'),registered_or_a_trial),
    ("settings of the reports left out of their mark",text("LOADED,X.settings(OWN),","LOADED,"),registered_or_a_trial),
    ("a report before the scores",text("if result is None: raise","if False: raise"),registered_or_a_trial),
    ("the result of another test taken",text("if result is not None: X.result_of(result,sealed,trial)","pass"),registered_or_a_trial),
    ("any table with the right inputs taken for a result",text("X.result_of(result,sealed,trial)",'(result.get("inputs")==sealed["inputs"] and ("trial" in result)==trial) or X.result_of(result,sealed,trial)'),registered_or_a_trial),
    ("forecasts at hand used under another seal",text("or ready.seal!=X.seal_mark(sealed) ",""),opened_by_the_seal_alone),
    ("forecasts changed after they were opened",text("if ready.content()!=ready.held: raise","if False: raise"),opened_by_the_seal_alone),
    ("the extra versions left out of what is held",text("extra=self.extra,",""),opened_by_the_seal_alone),
    ("the place left out of what is held",text(",place=X.fingerprint(self.p)",""),opened_by_the_seal_alone),
    ("a run made under a name that nobody listed",text("if name not in EXPECTED_RUNS: raise","if False: raise"),opened_by_the_seal_alone),
    ("the error of a chance shown for a handful of sites",text('scores["scores"] if few else ',""),no_score_for_a_handful),
    ("a failure read where there is none",text('failed=result is not None and result["verdict"]=="fail"','failed=True'),climate_and_satellite_through_the_door),
    ("the land of other sites",text("land[[at[n] for n in a.p.name]]","land[:len(a.p.name)]"),climate_and_satellite_through_the_door),
    ("the climate run scored on site-years of its own",text("use=made&np.all([np.isfinite(v) for v in flags.values()],0)","use=made"),climate_and_satellite_through_the_door),
    ("completions without a figure passed over in silence",text("bool((~ok).any())","False"),every_admissible_outcome),
    ("the whole range lost to one completion without a figure",text("if ok.any() else (np.nan,np.nan))","if ok.all() else (np.nan,np.nan))"),every_admissible_outcome),
    ("survival claimed although some completion gives no figure",text("lo<=0<hi or undefined[n]","lo<=0<hi"),vanished_wells_can_undo_it),
    ("a run that does not say beside which headline",text('if r.get("headline")!=sealed["inputs"]','if r.get("headline",sealed["inputs"])!=sealed["inputs"]'),nothing_left_unsaid),
    ("a run of no known name",text('if r.get("run") not in EXPECTED_RUNS: raise','if False: raise'),nothing_left_unsaid),
    ("the tracker left changed after it was watched",text("finally: X.tracker=kept","finally: pass"),the_same_forecasts),
    ("each forecaster on forecasts of its own",text("for v in flags.values(): use=use&np.isfinite(v)","pass"),lines_by_loop),
    ("scores shown for a handful of sites",text("if n<LEAST_SITES:","if n<1:"),lines_by_loop),
    ("forecasts of unknown status dropped",text('out["changing_and_steady"]["not known"]=row(np.isnan(m))','out["changing_and_steady"]["not known"]=row(m>5)'),parts_add_up),
    ("a drought in every division",text("out|=(p.division==d)[:,None]&","out|=(p.division>=0)[:,None]&"),droughts_by_hand),
    ("forecasts that reach the drought from one year earlier",text("years+X.HORIZON>=a+1","years+X.HORIZON>=a"),droughts_by_hand),
    ("only the collapses of a drought left out",text("(years+1<=b+1)","(years+1<=b)"),droughts_by_hand),
    ("every collapse in a drought laid to the drought",text("1 if X.on_course(f[\"h\"][i],p.floor[i],dry[1]-p.first) is True else 2","2"),droughts_by_hand),
    ("wet spells read from the dry end",text("{y:-x for y,x in by.items()} if wet else by","by"),spells_from_rainfall),
    ("only the two extremes tried: all collapse, or none",text("m=np.arange(n+1);","m=np.array([0,n]);"),every_admissible_outcome),
    ("unknown outcomes passed over",text("u=np.sort(d[use&~np.isfinite(y)])","u=np.zeros(0)"),every_admissible_outcome),
    ("rivals judged where they gave no answer",text("use=made&np.isfinite(v); out[n],undefined[n]=ends(np.where(use,t-v,0),use)","out[n],undefined[n]=ends(np.where(np.isfinite(v),t-v,t),made)"),every_admissible_outcome),
    ("survival read from the best case",text('"passes in every case" if lo>0','"passes in every case" if hi>0').replace("UNSETTLED if lo<=0<hi or","UNSETTLED if"),vanished_wells_can_undo_it),
    ("a vanished well told as a gap",text('if np.isfinite(h[i,c+X.HORIZON+1:]).any() else','if True else'),vanished_wells_can_undo_it),
    ("R4 read across the gap",text("x[gap[-1]+1:] if len(gap) else x","x[np.isfinite(x)]"),memory_starts_again),
    ("R4 started after the first gap and not the last",text("gap[-1]+1","gap[0]+1"),memory_starts_again),
    ("the credited version read as margin only",text('a["margin"]["flag"],a["credit"]["flag"]','a["credit"]["flag"],a["margin"]["flag"]'),versions_are_the_models_own),
    ("the unexplained water read at every draw, episode or not",text('np.where(on,b["residual"],np.nan)','b["residual"]*1.'),versions_are_the_models_own),
    ("the floor moved the wrong way",text("LOWER=-10.; HIGHER=10.","LOWER=10.; HIGHER=-10."),one_thing_changed),
    ("the official line given to sites without a floor",text("np.where(known,OFFICIAL_LINE,np.nan)","np.where(known,OFFICIAL_LINE,OFFICIAL_LINE)"),one_thing_changed),
    ("both sides read on forecasts of their own",text("same=both(f)[i,q]&both(g)[j,r]; here[i,q]=same; there[j,r]=same","here[i,q]=both(f)[i,q]; there[j,r]=both(g)[j,r]"),one_thing_changed),
    ("sites matched by their place in the list",text("k=[(at[n],i) for i,n in enumerate(b.name) if n in at]","k=[(i,i) for i in range(min(len(at),len(b.name)))]"),earlier_years),
    ("missing runs passed over",text("return [n for n in EXPECTED_RUNS if n not in names]","return []"),nothing_left_unsaid),
    ("the kinder of the two shares taken",text("v=min(best)","v=max(best)"),older_gates_by_hand),
    ("a chance read from a larger test than was found",text('int(r["D"])<=c["sites_that_collapse"]',"True"),older_gates_by_hand))
def wrong_rule(h,linear=False,floor=30.,**k): return X_TREND(h,True,floor,**k)
X_TREND=X.trend
def main():
    warnings.simplefilter("ignore",RuntimeWarning)
    for c in CHECKS: c(); print("PASS",c.__name__,"-",c.__doc__.split("\n")[0],flush=True)
    whole=dict(B.__dict__)
    for name,change,check in ERRORS:
        exec(compile(change,B.__file__,"exec"),B.__dict__)
        try: check()
        except (AssertionError,AttributeError,IndexError,ValueError,KeyError,TypeError) as e: print("CAUGHT",name,"" if isinstance(e,AssertionError) else f"({type(e).__name__}: {str(e)[:60]})",flush=True)
        else: raise SystemExit(f"NOT CAUGHT: {name}")
        finally: X.tracker=KEPT; B.__dict__.clear(); B.__dict__.update(whole)
    X.trend=wrong_rule; kept=globals()["F"]; globals()["F"]=X.forecasts(P,DRAWS)                          # a fault in the rule, which both sides of R7b would share
    try: the_percentage_rule_by_itself()
    except AssertionError: print("CAUGHT the percentage rule carried on as a straight line")
    else: raise SystemExit("NOT CAUGHT: the percentage rule carried on as a straight line")
    finally: X.trend=X_TREND; globals()["F"]=kept
    print(f"ALL {len(CHECKS)} CHECKS PASSED, ALL {len(ERRORS)+1} ERRORS CAUGHT")
if __name__=="__main__": main()
