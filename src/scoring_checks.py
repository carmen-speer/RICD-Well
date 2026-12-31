"""Checks of scoring.py by hand and on made-up places, each also run with an error put in. Run: python src/scoring_checks.py"""
import json, types, warnings
from dataclasses import replace
from pathlib import Path
import numpy as np, scoring as X, scoring_worlds as W, ground as G
from well_model import TAU_GRID
n=np.nan
def small(h,first=2000,floor=10.,xy=None,division=0,since=1990,droughts=(),**k):
    """A Place with these thicknesses (bedrock at zero) and no rights: enough for outcomes and events."""
    h=np.asarray(h,float); B,N=h.shape
    return X.Place(name=np.array([f"s{i}" for i in range(B)]),xy=np.zeros((B,2)) if xy is None else np.asarray(xy,float),division=np.broadcast_to(division,B),district=np.zeros(B,int),first=first,level=h,bed=np.zeros(B),floor=np.full(B,floor),
        since=np.broadcast_to(since,B),q=np.zeros((0,N-1)),force=np.zeros((0,N-1),bool),points=dict(right=np.zeros(0,int),xy=np.zeros((0,2)),share=np.zeros((0,N-1))),radius=2.,s_mean=np.full((B,N),.15),s_error=np.full((B,N),.02),droughts=droughts,range_miles=10.,side=24.,**k)
BASE=X.keep(W.place(3,60)); F0=X.forecasts(BASE,60)
from scipy.stats import kendalltau

def collapses_by_hand():
    """Two Januaries in a row, dated to the first; another only after two above; a gap never confirms one."""
    f=lambda *x:[a for _,a in X.collapses(np.array([x],float),[10.])]
    assert f(20,9,9,9,20)==[1] and f(20,9,20,9,20)==[] and f(20,9,9,20,9,9)==[1] and f(20,9,9,20,20,9,9)==[1,5] and f(20,9,n,9,20)==[] and f(9,9,9,20,20,8,8)==[5] and f(20,20,10,10)==[2]
    made=np.isfinite(F0["flag"][0]); found=X.collapses(F0["h"],BASE.floor)          # every scored warning year agrees with that list
    for i,j in zip(*np.nonzero(made&np.isfinite(F0["y"]))):
        t=F0["years"][j]-BASE.first; assert (F0["y"][i,j]==1)==any(s==i and 1<=a-t<=5 for s,a in found)

def first_entry():
    """Nine Januaries in a row and the eight years of pumping between them."""
    h=np.full((3,12),20.); q=np.ones((3,11)); h[1,4]=n; q[2,2]=n; e=X.entered(h,q); assert [int(x.argmax()) if x.any() else -1 for x in e]==[8,-1,11] and e[0,8:].all()

def nothing_from_the_future():
    """Levels and reports after the cutoff cannot change a forecast."""
    j=8; t=F0["years"][j]; c=t-BASE.first; g=np.random.default_rng(1); lv=BASE.level.copy(); lv[:,c+1:]+=g.normal(0,30,lv[:,c+1:].shape); q=BASE.q.copy(); q[:,c:]*=5
    f=X.forecasts(replace(BASE,level=lv,q=q,copies=tuple(replace(v,q=np.where(np.arange(q.shape[1])>=c,v.q*7,v.q)) for v in BASE.copies)),60); np.testing.assert_array_equal(f["flag"][:,:,:j+1],F0["flag"][:,:,:j+1])

def order_does_not_matter():
    """The same sites in another order give the same forecasts, site by site."""
    k=np.random.default_rng(2).permutation(len(BASE.name)); cut={a:getattr(BASE,a)[k] for a in ("name","xy","division","district","level","bed","floor","since","s_mean","s_error")}
    f=X.forecasts(replace(BASE,**cut),60); np.testing.assert_array_equal(f["flag"],F0["flag"][:,k])

def known_floor_only():
    """No forecast before need and floor are both known, and none at all without them."""
    p=replace(BASE,since=np.where(np.arange(len(BASE.name))%2,2006,1994)); f=X.forecasts(p,60); early=f["years"]<2006; odd=np.arange(len(p.name))%2==1
    assert np.isnan(f["flag"][:,odd][:,:,early]).all() and np.isfinite(f["flag"][0][~odd][:,early]).any() and np.isfinite(f["flag"][0][odd][:,~early]).any()
    q=W.place(3,60); k=X.keep(q); assert len(k.name)==np.isfinite(q.floor).sum()<60 and np.isfinite(k.floor).all() and k.left_out["without_floor_or_need"]==60-len(k.name)

def dated_copies():
    """A copy counts for a forecast only if it had been made by then and holds the year before it. A year in which no report came is
    held all the same; a right left out of the copy is not, and only the blocks it pumps in are then read from the corrected reports."""
    R,T=BASE.q.shape; year=np.arange(T)+BASE.first; held=np.tile(year<2015,(R,1)); bad=np.where(held,BASE.q*9,n); copy=X.Copy(2015,bad,held.copy(),held); f=X.forecasts(replace(BASE,copies=(copy,)),60); g=X.forecasts(replace(BASE,copies=()),60); at=f["years"]==2015
    assert (f["dated"]==at[None]).all() and np.array_equal(f["flag"][:,:,~at],g["flag"][:,:,~at],equal_nan=True) and not np.array_equal(f["flag"][0][:,at],g["flag"][0][:,at],equal_nan=True)
    silent=X.forecasts(replace(BASE,copies=(replace(copy,q=np.where(year==2014,n,bad)),)),60,with_R4=False); assert silent["dated"][:,at].all() and np.isnan(silent["flag"][0][:,at]).all()      # held, but not one report came: no block can be filled in
    out=held.copy(); out[0,3]=False; part=X.forecasts(replace(BASE,copies=(replace(copy,q=np.where(out,bad,n),force=out.copy(),covered=out),)),60); touched=np.hypot(*(BASE.xy-BASE.points["xy"][0]).T)<=BASE.radius
    assert touched.any() and np.array_equal(part["dated"][:,at].ravel(),~touched) and np.array_equal(part["flag"][:,touched],g["flag"][:,touched],equal_nan=True) and np.array_equal(part["flag"][:,~touched],f["flag"][:,~touched],equal_nan=True)

def events_by_hand():
    """Drought as trigger or cause, own decline, chains of neighbours, and the two counts beside the ruled one."""
    flat=[40.]*8; sink=[40.,37,34,31,28,25,22,19]                        # 2000 to 2007; the drought is 2006 and 2007; floor 10
    d=((0,2006,2007),(1,2006,2007)); end=[9.,9,9]                      # January 2008 is the last that belongs to it
    p=small([flat+end,flat+end,sink+end,flat+end,flat[:8]+[30.]+[9.,9]],xy=[[0,0],[90,0],[91,0],[0,0],[0,1]],division=np.array([0,0,0,1,0]),droughts=d); c=X.collapses(p.level,p.floor); assert c==[(0,8),(1,8),(2,8),(3,8),(4,9)]
    a,s,l=X.events(p,p.level,c); same=lambda x,i,j:x[i]==x[j]
    assert same(a,0,1) and not same(a,1,2) and not same(a,0,3) and not same(a,0,4)       # far apart in one drought; own decline; another division; January 2009 is too late
    assert same(s,0,2) and not same(s,0,3) and len(set(a))==4 and len(set(s))==3 and len(set(l))==4
    p=small([[20.]*k+[9.]*(11-k) for k in (3,5,7,7)],xy=[[0,0],[9,0],[18,0],[30,0]]); a,s,l=X.events(p,p.level,X.collapses(p.level,p.floor)); assert a[0]==a[1]==a[2]!=a[3] and len(set(l))==4     # a chain; and one out of reach
    p=small([[20.]*3+[9.]*8,[20.]*6+[9.]*5]); assert len(set(X.events(p,p.level,X.collapses(p.level,p.floor))[0]))==2                           # three years apart
    assert X.on_course(np.array([n,n,n,20.,18]),10.,4) is None and X.on_course(np.array([40.,n,30,n,20]),10.,4) is True and X.on_course(np.array([40.,40,40,40,n]),10.,4) is None

def left_out_sites_link_nothing():
    """Two collapses joined only through a site that has no floor are two events."""
    p=small([[20.]*3+[9.]*8]*3,xy=[[0,0],[9,0],[18,0]]); one=lambda p:len(set(X.events(p,p.level,X.collapses(p.level,p.floor))[0])); assert one(p)==1
    p=X.keep(replace(p,floor=np.array([10.,n,10.]),since=np.array([1990,-1,1990]))); assert one(p)==2

def counts_are_blind():
    """The counts change if a forecast is missing, never with what it says."""
    a=X.counts(BASE,F0); fl=F0["flag"]; assert X.counts(BASE,dict(F0,flag=np.where(np.isfinite(fl),1-fl,n)))==a
    fewer=X.counts(BASE,dict(F0,flag=np.where(np.arange(len(BASE.name))[None,:,None]<30,n,fl))); assert fewer["sites"]<a["sites"] and a["forecasts"]>0 and "flag" not in str(a) and "score" not in str(a)

def requirement_by_steps():
    """The run shares on both sides of the count, every one between if some statuses are unknown, and nothing outside 5 to 50%."""
    need=X.requirement(); m=lambda *a:X.meets(need,*a); assert m(1000,40,20,.10,.10) and not m(1000,40,20,.15,.15) and m(1000,80,20,.15,.15) and not m(1000,80,19,.15,.15) and not m(5000,900,400,.04,.04) and not m(5000,900,400,.45,.55)
    assert m(1000,40,20,.06,.08) and not m(1000,40,20,.06,.12) and not m(1000,60,39,.15,.25)

def regions_by_hand():
    """The site itself is left out, and sites already below count."""
    h=np.array([20,20,5,5,20,20,20,5.]); d=np.array([0]*4+[1]*4); r=X.region_warning(h,np.full(8,10.),d); assert r.tolist()==[1,1,1,1,0,0,0,0]
    h=np.array([20,5,20,20,20,20,20.]); r=X.region_warning(h,np.full(7,10.),np.array([0,0,1,1,2,2,2])); assert r[0]==1 and np.isnan(X.region_warning(h[:3],np.full(3,10.),np.array([0,0,0]))).all()
    assert np.isnan(X.region_warning(np.array([20,20,5,5.]),np.full(4,10.),np.zeros(4,int))).all()                     # three others here, and nowhere else to compare with

def later_floor_is_no_reference():
    """A site whose floor is learned later is no reference site of R5 before that year, although its level is on record."""
    h=np.full((8,24),20.); h[4]=[20.]*3+[5.]*21; p=small(h,1990,since=np.array([1994]*4+[2006]+[1994]*3)); p=replace(p,district=np.array([0]*5+[1]*3),**one_right_each(8,23)); f=X.forecasts(p,20,with_R4=False); y=f["years"]; r=f["flag"][3,0]
    assert (r[y<2006]==0).all() and (r[y>=2006]==1).all() and np.isnan(X.region_warning(np.array([20,20,20,n]),np.full(4,10.),np.array([0,0,0,0]))).all()

def filled_in_years_enter_the_fit():
    """One missing report, filled in by the rule, neither takes a forecast away nor leaves its year out of renewal; and where calibration forbids filling in, nothing is filled in."""
    p=X.keep(W.place(6,60,gaps=0.,copies=False)); q=p.q.copy(); size=np.where(np.isfinite(q),q,0).mean(1); near=X.block_members(p.xy,p.points,p.radius); col=2002-p.first
    small_=[r[size[r].argmin()] for r in (near[1][near[0]==i] for i in range(len(p.name))) if len(r)]; q[small_,col]=n; p=replace(p,q=q); seen=[]; keep=X.fit
    def watch(h,x,*a,**k): seen.append(np.isfinite(x)); return keep(h,x,*a,**k)
    X.fit=watch
    try: f=X.forecasts(p,30,with_R4=False)
    finally: X.fit=keep
    j=int(np.flatnonzero(f["years"]==2004)[0]); used=seen[j][:,col]; full=f["filled"][:,j]; assert full.sum()>20 and used[full].all()
    g=X.forecasts(replace(p,fill=False),30,with_R4=False); late=f["years"]>2002; made=lambda f:np.isfinite(f["flag"][0][:,late]).sum(); assert made(g)<.2*made(f) and not g["filled"].any()
    c=X.counts(p,f); assert c["forecasts_with_a_filled_in_year"]>0==X.counts(p,g)["forecasts_with_a_filled_in_year"]

def why_forecasts_are_lost():
    """Every site-year is either a scored forecast or lost for one named reason."""
    c=X.counts(BASE,F0); assert sum(c["forecasts_lost"].values())+c["forecasts"]==F0["y"].size and sum(c["forecasts_by_status"].values())==c["forecasts"] and c["forecasts_lost"]["at or below the floor, or not recovered"]>0
    m=F0["moved"]; y=F0["y"]; made=np.isfinite(F0["flag"][0])&np.isfinite(y); assert c["share_changing_before_collapses"][0]==round(float((m[made&(y==1)]==1).mean()),4)
    e=X.keep(replace(BASE,floor=np.full(len(BASE.name),n))); assert X.counts(e,X.forecasts(e,10))["go_ahead"] is False

def memory_by_a_slow_road():
    """R4 step by step against plain loops and scipy; a true rise is seen, and steady memory rings the bell about once in twenty."""
    g=np.random.default_rng(8); x=g.standard_normal(23)+np.arange(23)*.3; b=6; r=[x[i]-sum(np.exp(-(i-j)**2/(2*b*b))*x[j] for j in range(23))/sum(np.exp(-(i-j)**2/(2*b*b)) for j in range(23)) for i in range(23)]; np.testing.assert_allclose(X.smooth_away(x[None])[0],r)
    a=[]
    for k in range(23-11+1): w=np.array(r[k:k+11]); d=w-w.mean(); a.append((d[:-1]*d[1:]).sum()/(d**2).sum())
    assert abs(X.rise_of_memory(np.array(r))-kendalltau(a,range(len(a))).statistic)<1e-12
    assert np.isnan(X.slowing_down(np.ones(20),g)) and np.isnan(X.slowing_down(np.r_[g.random(6),n,g.random(9)],g)) and np.isnan(X.slowing_down(g.random(9),g)) and np.isfinite(X.slowing_down(np.r_[n,n,g.random(12)],g))
    def series(rise,s):
        h=np.random.default_rng([s,9]); y=np.zeros(36)
        for i in range(1,36): y[i]=(-.7+1.65*i/35 if rise else .3)*y[i-1]+h.standard_normal()
        return y
    still,rising=(np.mean([X.slowing_down(series(k,s),np.random.default_rng(s)) for s in range(200)]) for k in (0,1)); assert still<.10 and rising>.4,(still,rising)

def intervals_by_a_slow_road():
    """The interval of a lead, against a loop over the same draws; four grids; an empty draw takes no lead."""
    g=np.random.default_rng(4); B=60; xy=g.uniform(0,150,(B,2)); y=(g.random((B,6))<.08).astype(float); a=np.where(g.random(y.shape)<.15,1-y,y); b=np.where(g.random(y.shape)<.3,1-y,y); use=np.ones(y.shape,bool); A,C=X.tallies(a,y,use),X.tallies(b,y,use)
    got=X.interval(xy,40.,{"d":[A,C]},150)["d"]; ends=[]; lost=[]
    for k,(e,m) in enumerate(((0,0),(20,0),(0,20),(20,20))):
        cell=[(int(np.floor((x-e)/40)),int(np.floor((z-m)/40))) for x,z in xy]; names=sorted(set(cell)); w=X.stream("squares",k).multinomial(len(names),np.full(len(names),1/len(names)),150); d=[]; bad=0
        for r in w:
            t=np.zeros((2,4))
            for i,c in enumerate(cell): t+=r[names.index(c)]*np.array([A[i],C[i]])
            if t[0,1]==0 or t[0,3]==0: d.append(0.); bad+=1
            else: d.append((t[0,0]/t[0,1]-t[0,2]/t[0,3])-(t[1,0]/t[1,1]-t[1,2]/t[1,3]))
        ends.append(np.percentile(d,[2.5,97.5])); lost.append(bad)
    np.testing.assert_allclose(got["ends"],(min(e[0] for e in ends),max(e[1] for e in ends))) if got["squares"]>=20 else None; assert got["draws_without_a_value"]==max(lost) and got["squares"]>=12
    least=X.LEAST_SQUARES; X.LEAST_SQUARES=5
    try: np.testing.assert_allclose(X.interval(xy,40.,{"d":[A,C]},150)["d"]["ends"],(min(e[0] for e in ends),max(e[1] for e in ends)))
    finally: X.LEAST_SQUARES=least

def each_comparison_has_its_own_squares():
    """A comparison that rests on two squares gets no interval, though the tracker has thirty; without a case at all there is none either; and the point scores still decide."""
    B=30; xy=np.c_[np.arange(B)*100.,np.zeros(B)]; y=np.zeros((B,4)); y[:,1]=1; good=y.copy(); two=np.where(np.arange(B)[:,None]<2,0.,n)*np.ones((1,4)); two[0,1]=1; p=small(np.full((B,11),20.),xy=xy); f=dict(flag=np.stack([good,1-good,two,np.full(y.shape,n),1-good]),y=y); v=X.verdict(p,f,dict(go_ahead=True),reruns(),200)
    a,b,c=(v["comparators"][k] for k in ("R7","R7L","R5")); assert a["wording"]=="outperformed" and a["squares"]==30 and b["squares"]==2 and b["interval"] is None and b["wording"]=="scored above; its interval cannot be evaluated" and v["checks"]["R7L"]=="passed" and c["wording"]==v["checks"]["R5"]=="not evaluable"
    assert X.interval(xy,24.,{"none":[y*0]},50)["none"]["ends"] is None

def verdicts_in_order():
    """Counts first; then any check that fires; then what could not be evaluated. A tie with a rival fails."""
    B=100; g=np.random.default_rng(5); y=np.zeros((B,4)); y[:30,1]=1; good=y.copy(); worse=y.copy(); worse[:10]=0; p=small(np.full((B,11),20.),xy=g.uniform(0,200,(B,2))); f=lambda *x:dict(flag=np.stack([*x,worse]),y=y); go=dict(go_ahead=True); bad=[.1,-.1]
    v=X.verdict(p,f(good,worse,worse,worse),dict(go_ahead=False)); assert v["verdict"]=="not enough evidence" and "tracker" not in v
    v=X.verdict(p,f(good,worse,worse,worse),go,reruns(),200); assert v["verdict"]=="incomplete" and v["not_evaluable"]==["R6"] and v["comparators"]["R7"]["wording"]=="outperformed" and v["tracker"]==1
    v=X.verdict(p,f(good,worse,good,worse),go,reruns(),200); assert v["verdict"]=="fail" and v["fired"]==["R7L"]
    v=X.verdict(p,f(good,worse,worse,worse),go,reruns(pumping=bad),200); assert v["fired"]==["pumping_corrections"]
    v=X.verdict(p,f(good,worse,worse,worse),go,reruns(**{"pumping lean":bad}),200); assert v["fired"]==["pumping_lean"]                      # both are required
    v=X.verdict(p,f(good,worse,worse,worse),go,reruns(leave="pumping lean"),200); assert v["verdict"]=="incomplete" and "pumping_lean" in v["not_evaluable"]
    v=X.verdict(p,f(good,worse,worse,np.full(y.shape,n)),go,reruns(leave="bedrock"),200); assert v["verdict"]=="incomplete" and {"R5","bedrock"}<=set(v["not_evaluable"])
    v=X.verdict(p,f(good,worse,worse,worse),go,reruns(**{"pumping doubled":bad,"pumping lean once":bad,"bedrock by square":bad}),200); assert v["fired"]==[] and v["reported_beside"]["pumping doubled"]["check"]=="fired"          # beside the result, deciding nothing
    c=lambda x:X.rerun_check(np.array(x)); assert c([[.1,.1],[n,.1],[.1,.1]])=="passed" and c([[.1,n],[.1,n],[.1,.1]])=="not evaluable" and c([[.1,0.]]*3)=="fired" and X.rerun_check(None)=="not evaluable" and c([[-.1,.2]]*3)=="fired" and c([[n,n]]*3)=="not evaluable"

def reruns(leave=None,**leads):
    """A whole set of made-up reruns, every lead 0.1 unless told otherwise."""
    return [dict(kind=k,number=i,leads=leads.get(k,[.1,.1]),inputs="a") for k,m in {**X.EXPECTED,"pumping doubled":500,"bedrock by square":500,"pumping lean once":1}.items() if k!=leave for i in range(m)]

def whole_sets_alone():
    """One rerun of 500 decides nothing, for or against; a rerun given twice, one never asked for, half a row, an impossible lead or other inputs stop the run."""
    r=reruns(); one=lambda k:[x for x in r if not (x["kind"]=="pumping" and x["number"]!=k)]; a=X.about_reruns(one(3),"pumping",500); assert a["check"]=="not evaluable" and "1 of 500" in a["reason"] and X.about_reruns([dict(x,leads=[-1,-1]) for x in one(3)],"pumping",500)["check"]=="not evaluable"
    assert X.about_reruns(r,"pumping",500,"a")["check"]=="passed" and X.about_reruns(r,"pumping lean",1)["check"]=="passed"
    for bad in (r+[r[0]],[dict(r[0],number=500)],[dict(r[0],leads=[.1])]+r[1:],[dict(r[0],leads=[.1,3.])]+r[1:],[dict(r[0],leads=[.1,np.inf])]+r[1:],[dict(r[0],inputs="b")]+r[1:]):
        try: X.gathered(bad,"pumping",500,"a")
        except ValueError: pass
        else: raise AssertionError("a malformed set of reruns was taken")
    a=X.about_reruns([dict(x,not_put_back=.2) for x in r],"pumping",500); assert a["check"]=="not evaluable" and "20.0%" in a["reason"]

def stages_apart():
    """Stage 3 gives no warning away; stage 4 is refused for other inputs, and works out for itself whether the counts suffice."""
    p=BASE; a=X.stage_three(p,60); assert set(a)=={"counts","inputs","made","draws"} and a["counts"]==X.counts(p,F0) and not a["counts"]["go_ahead"]
    v=X.stage_four(p,dict(a,counts=dict(a["counts"],go_ahead=True)),(),50); assert v["verdict"]=="not enough evidence" and "tracker" not in v                      # a forged go-ahead opens nothing
    lv=p.level.copy(); lv[0,-1]+=1
    for x in (replace(p,level=lv),replace(p,radius=2.5),replace(p,fill=False),replace(p,copies=p.copies[:1]),replace(p,floor=p.floor+1)):
        try: X.stage_four(x,a)
        except ValueError: pass
        else: raise AssertionError("stage 4 ran on other inputs")
    keep=X.meets; X.meets=lambda *b:True
    try:
        b=X.stage_three(p,60); assert X.stage_four(p,b,(),50)["verdict"] in ("incomplete","fail")
        try: X.stage_four(p,dict(b,counts=dict(b["counts"],collapses=1)))
        except ValueError: pass
        else: raise AssertionError("changed counts were taken")
    finally: X.meets=keep

def pair(early,late,there=None):
    e,l=np.asarray(early,float),np.asarray(late,float); return dict(early=e,late=l,there=np.ones(e.shape,bool) if there is None else np.broadcast_to(there,e.shape).copy())

def corrections_doubled():
    """100 corrected to 110 goes back to 100, and doubled to 90.9; a change of state found in 10% of reports occurs in 10%, doubled in 19%; what never changes stays."""
    T=5; q=np.full((300,T),110.); force=np.ones(q.shape,bool); g=np.random.default_rng(6); back=lambda q,d,times=1:X.disturb_reports(q,np.ones(q.shape,bool),d,g,times)[0]; late=np.full((40,T),110.); early=np.full((40,T),100.)
    np.testing.assert_allclose(back(q,pair(early,late),2),110/1.21); np.testing.assert_allclose(back(q,pair(early,late)),100); np.testing.assert_array_equal(back(q,pair(late,late)),q)
    late=np.full((2000,T),50.); early=np.where(g.random(late.shape)<.10,n,late); q=np.full((4000,T),80.); out=back(q,pair(early,late),2); assert abs(np.isnan(out).mean()-.19)<.012 and np.nanmax(abs(out-80))<1e-9
    assert abs(np.isnan(back(q,pair(early,late))).mean()-.10)<.012
    late=np.zeros((2,T)); early=np.full((2,T),30.); late[:,0]=early[:,0]=60.; q=np.zeros((1,T)); q[0,0]=120.; np.testing.assert_allclose(back(q,pair(early,late)),[[120.]+[60.]*4])      # a zero that had been 30 at a right half as large
    d=X.donors_from(BASE); k=d["there"]&np.isfinite(d["early"])&np.isfinite(d["late"]); assert d["late"] is BASE.q and (abs(d["early"]/np.where(d["late"]>0,d["late"],1)-1)[k]>1e-9).any()

def nothing_later_sets_the_size():
    """An amount put in place of a zero is scaled by what was pumped before it: pumping of later years cannot change it. Where nothing was pumped before, or no donor had such a report, it stays and is counted."""
    late=np.array([[60.,0.,60.,60.]]*3); early=np.array([[60.,30.,60.,60.]]*3); d=pair(early,late); at=lambda q:X.disturb_reports(np.array([q],float),np.ones((1,4),bool),d,np.random.default_rng(1)); a,b=at([100,0,100,100])[0],at([100,0,1000,5000])[0]; assert a[0,1]==b[0,1]==50.
    x,how=at([0,100,100,100]); assert x[0,0]==0 and how["none"]==.25                                                    # nothing pumped before
    x,how=at([100,n,100,100]); assert np.isnan(x[0,1]) and how["none"]==.25                                            # no missing report among the donors
    assert at([100,0,100,100])[1]["none"]==0

def shared_year_kept_in_the_fallback():
    """A donor whose state does not fit is replaced by another right in the same year, so that an error shared by a whole year stays shared."""
    late=np.full((40,4),100.); early=late.copy(); early[:,1]=50.; late[::2,1]=0.; early[::2,1]=0.; there=np.array([True,True,False,False]); q=np.full((60,4),100.)
    for s in range(6):
        x,how=X.disturb_reports(q,np.ones(q.shape,bool),pair(early,late,there),np.random.default_rng(s)); assert all(len(set(c))==1 for c in x.T) and how["another year"]==0

def donors_are_what_the_copies_hold():
    """A right that a copy leaves out lends nothing; the youngest age that 200 reports have is the one used; the late figure is the one in use today."""
    d=X.donors_from(BASE); year=np.arange(BASE.q.shape[1])+BASE.first; assert set(year[d["fresh"]])=={2017,2020,2023} and d["age"]==1
    c=[replace(v,covered=v.covered&(np.arange(len(BASE.q))>=100)[:,None]) for v in BASE.copies]; c=[replace(v,q=np.where(v.covered,v.q,n),force=v.force&v.covered) for v in c]; x=X.donors_from(replace(BASE,copies=tuple(c))); assert not x["there"][:100].any() and x["there"][100:].any()
    few=[replace(v,covered=np.where(year[None]==v.year-1,v.covered&(np.arange(len(BASE.q))<30)[:,None],v.covered)) for v in BASE.copies]; few=[replace(v,q=np.where(v.covered,v.q,n),force=v.force&v.covered) for v in few]; x=X.donors_from(replace(BASE,copies=tuple(few))); assert x["age"]==2 and x["pairs_by_age"][1]==90
    assert X.donors_from(replace(BASE,copies=())) is None
    p=X.keep(W.place(4,400,whole_block=True,start=(55,200))); r=X.rerun_leads(p,"pumping lean",[0],draws=20)+X.rerun_leads(p,"pumping",[0,1],draws=20); a,b=(X.about_reruns(r,k,m) for k,m in (("pumping lean",1),("pumping",2)))                      # and the verdict says what the checks rest on
    assert a["age_at_first_sight"]==b["age_at_first_sight"]==1 and set(range(3))<=set(a["kinds_of_future"]) and a["reports_with_januaries_to_come"]>0 and abs(sum(b["donors_found"].values())-1)<1e-3

def nothing_disturbed_nothing_changed():
    """A rerun in which no report changes gives the very same warnings, since headline and reruns draw the same numbers."""
    c=tuple(replace(v,q=np.where(v.covered,BASE.q,n)) for v in BASE.copies); p=replace(BASE,copies=c); L=X.leads(X.forecasts(p,40,with_R4=False)); main=[L[k][0]-L[k][1] for k in ("R7","R7L")]
    assert X.rerun_leads(p,"pumping",[0,7],draws=40)[1]["leads"]==main and X.rerun_leads(p,"bedrock",[3],[0.],40)[0]["leads"]==main
    keep=X.matching; X.matching=lambda p,d:{0:np.ones(p.q.shape)}
    try: assert X.rerun_leads(p,"pumping lean",[0],draws=40)[0]["leads"]==main
    finally: X.matching=keep

def higher_rock_thinner_water():
    """Rock found 2 feet higher than the map makes the water 2 feet thinner, in every year and for every reader."""
    p=X.disturb_bedrock(BASE,[2.],np.random.default_rng(7)); d=(p.level-p.bed[:,None])-(BASE.level-BASE.bed[:,None]); np.testing.assert_allclose(d[np.isfinite(d)],-2); q=X.disturb_bedrock(BASE,[-9.,9.],np.random.default_rng(7),True); s=X.squares_of(BASE.xy,BASE.side)[0]; e=q.bed-BASE.bed
    assert all(len(set(np.round(e[s==k],6)))==1 for k in set(s)) and len(set(np.round(e,6)))==2

def one_right_each(B,T): return dict(q=np.ones((B,T)),force=np.ones((B,T),bool),points=dict(right=np.arange(B),xy=np.c_[np.zeros(B),np.zeros(B)],share=np.ones((B,T))))

def rock_cuts_the_layers():
    """Rock 2 feet higher takes the lowest layer away, and yield and floor follow, by hand; a log that no longer tells enough leaves the site without either."""
    grade=lambda k:np.eye(5)[k]; layers=[(0.,50.,1.,.20,grade(4)),(50.,78.,1.,.10,grade(3)),(78.,80.,1.,.02,grade(0))]         # 50 feet at 20%, 28 at 10%, and 2 of clay on the rock
    L=G.Logs(np.zeros((5,2)),np.full(5,1980),np.full(5,80.),[layers]*5,np.full(5,.15)); k=np.array([0,0,0,.0025,.0025]); at=G.ground(np.zeros((1,2)),L,np.array([60.]),np.arange(1990,1993),1.,.02,.05,[30.],[1994],k,[True])
    a,b=at([0.]),at([2.]); np.testing.assert_allclose(a["s_mean"],(30*.20+28*.10+2*.02)/60); np.testing.assert_allclose(b["s_mean"],(30*.20+28*.10)/58); assert (a["s_error"]==.02).all()
    # C(h) = h * .0025 * (feet of sand and gravel in h). Over the mapped rock h(h-2) >= 400, so 21.5 in half feet; over the higher rock h*h >= 400, so 20.
    assert a["floor"][0]==21.5 and b["floor"][0]==20. and a["since"][0]==b["since"][0]==1994
    c=at([-20.]); assert np.isnan(c["floor"][0]) and c["since"][0]==-1 and (c["s_mean"]==.15).all() and (c["s_error"]==.05).all()          # rock 20 feet lower: a quarter of the depth is described by no log
    far=G.ground(np.zeros((1,2)),replace(L,xy=np.full((5,2),9.)),np.array([60.]),np.arange(1990,1993),1.,.02,.05,[30.],[1994],k,[True])([0.]); assert np.isnan(far["floor"][0]) and (far["s_mean"]==.15).all()
    late=G.ground(np.zeros((1,2)),replace(L,year=np.array([1980]*4+[1991])),np.array([60.]),np.arange(1990,1994),1.,.02,.05,[30.],[1994])([0.]); np.testing.assert_allclose(late["s_mean"][0],[.15,.15,(6+2.8+.04)/60,(6+2.8+.04)/60])      # the fifth log was drilled in 1991: known to forecasts from 1992 on

def rock_reaches_every_reader():
    """In a rerun the moved rock changes thickness, yield, floor and who is scored; the list of sites that lose their floor is counted."""
    def ground(e): a=np.arange(len(e))%3==0; return dict(s_mean=BASE.s_mean+.01*e[:,None],s_error=BASE.s_error,floor=np.where(a,n,BASE.floor+1),since=BASE.since)
    p=replace(BASE,ground=ground); b=X.disturb_bedrock(p,[2.],np.random.default_rng(1)); lost=np.arange(len(BASE.name))%3==0; assert (b.since[lost]==-1).all() and (b.floor[~lost]==BASE.floor[~lost]+1).all(); np.testing.assert_allclose(b.s_mean,BASE.s_mean+.02)
    f=X.forecasts(b,30,with_R4=False); assert not f["open"][lost].any() and f["open"][~lost].any(); r=X.rerun_leads(p,"bedrock",[0],[2.],30)[0]; assert r["sites_unscored"]==lost.sum() and {"sites_that_collapse","separate_events"}<=set(r)
    try: X.disturb_bedrock(replace(BASE,ground=None),[2.],np.random.default_rng(1))
    except ValueError: pass
    else: raise AssertionError("rock disturbed without the logs")
    k=X.keep(replace(W.place(3,60))); assert k.ground(np.zeros(len(k.name)))["s_mean"].shape==k.s_mean.shape and np.array_equal(k.ground(np.zeros(len(k.name)))["floor"],k.floor)

def old_years_are_corrected_too():
    """The dated copies show a correction only in the years they first saw fresh, yet every year of the record is disturbed at that rate."""
    d=X.donors_from(BASE); first,late=(x[d["there"]] for x in (d["early"],d["late"])); k=np.isfinite(first)&np.isfinite(late)&(late>0); rate=(abs(first/np.where(k,late,1)-1)>1e-9)[k].mean()
    q=np.tile(BASE.q,(4,1)); out,_=X.disturb_reports(q,np.tile(BASE.force,(4,1)),d,np.random.default_rng(8)); k=np.isfinite(q)&(q>0)&np.isfinite(out); hit=[(abs(out[:,t]/q[:,t]-1)>1e-9)[k[:,t]].mean() for t in range(q.shape[1])]
    assert rate>.05 and abs(np.array(hit)-rate).max()<.06,(rate,hit)
    same,_=X.disturb_reports(np.full((50,6),80.),np.ones((50,6),bool),pair(np.tile([50.]*5+[40.],(30,1)),np.full((30,6),50.),np.arange(6)>=4),np.random.default_rng(3)); assert all(len(set(c))==1 for c in same.T) and set(same.ravel().round(6))<={80.,64.}     # an error shared by a whole year stays shared
    assert X.rerun_leads(replace(BASE,copies=()),"pumping",[0],draws=20)==[]

def error_of_each_january():
    """Renewal against a plain calculation, one site at a time: covariance by hand, inflow averaged over a fine grid."""
    g=np.random.default_rng(9); T=9; S=.15; q=g.uniform(.1,.4,(4,T)); sd=g.choice([.05,.5,2.],(4,T+1)); h=60+np.c_[np.zeros(4),np.cumsum((.2-q)/S,1)]+sd*g.standard_normal((4,T+1)); h[1,4]=n; u=(g.random((4,50)),g.standard_normal((4,50)))
    f=X.fit(h,q,sd,u,draws=50,minimum=6,s_draws=np.full((4,50),S)); a=np.linspace(-60,60,240001)
    for i in range(4):
        use=[t for t in range(T) if np.isfinite(h[i,t+1]-h[i,t])]; r=np.array([h[i,t+1]-h[i,t]+q[i,t]/S for t in use]); top=[]; total=[]
        for tau in TAU_GRID:
            C=np.array([[(tau**2+sd[i,s]**2+sd[i,s+1]**2) if s==t else -sd[i,max(s,t)]**2 if abs(s-t)==1 else 0. for t in use] for s in use]); A=np.linalg.inv(C); z=r@A@r-2*a*(A@r).sum()+a**2*A.sum(); p=np.exp(-.5*z)/np.sqrt(np.linalg.det(C)); top.append((p*a).sum()); total.append(p.sum())
        np.testing.assert_allclose(f["mean_E"][i],S*sum(top)/sum(total),rtol=1e-6)
    np.testing.assert_allclose(X.fit(h,q,np.full(h.shape,.3),u,draws=50,minimum=6,s_draws=np.full((4,50),S))["E"],X.fit(h,q,.3,u,draws=50,minimum=6,s_draws=np.full((4,50),S))["E"],rtol=1e-9)

def renewal_held_in_its_interval():
    """With one January in four measured badly, 90% intervals for renewal hold the truth in about 90 of 100 made-up sites, at sites with bad Januaries as at the others."""
    g=np.random.default_rng(10); B,T=3000,10; S=.15; E=.2; q=g.uniform(.1,.4,(B,T)); sd=np.where(g.random((B,T+1))<.25,2.,.1); h=60+np.c_[np.zeros(B),np.cumsum((E-q)/S+.3*g.standard_normal((B,T)),1)]+sd*g.standard_normal((B,T+1))
    e=X.fit(h,q,sd,(g.random((B,400)),g.standard_normal((B,400))),draws=400,minimum=8,s_draws=np.full((B,400),S))["E"]; lo,hi=np.percentile(e,[5,95],1); held=(lo<=E)&(E<=hi); ends=(sd[:,[0,-1]]>1).any(1)
    assert all(.86<held[k].mean()<.95 for k in (ends,~ends)),(held[ends].mean(),held[~ends].mean())

def codes_to_errors():
    """Each code its error, no code the largest error, an unknown code a stop; and an error lying in the future changes nothing."""
    t={"A":.01,"B":.1,"C":1.}; np.testing.assert_array_equal(X.errors_of([["A","",None],["C"," B ",n]],t),[[.01,1.,1.],[1.,.1,1.]])
    for c,tab in ((["Z"],t),(["A"],{"A":0.}),([""],{})):
        try: X.errors_of([c],tab)
        except ValueError: pass
        else: raise AssertionError("a bad table or code passed")
    p=X.keep(W.place(3,60,poor=(.2,1.5))); assert p.sigma.shape==p.level.shape; f=X.forecasts(p,40,with_R4=False); j=8; c=f["years"][j]-p.first; e=p.sigma.copy(); e[:,c+1:]*=20; g=X.forecasts(replace(p,sigma=e),40,with_R4=False)
    np.testing.assert_array_equal(f["flag"][:,:,:j+1],g["flag"][:,:,:j+1]); assert not np.array_equal(f["flag"],g["flag"],equal_nan=True)

def futures(h,**k):
    """Sites 20 miles apart with one right each, and what lies ahead of their reports."""
    h=np.asarray(h,float); B,N=h.shape; xy=np.c_[20.*np.arange(B),np.zeros(B)]; p=small(h,xy=xy); return replace(p,q=np.ones((B,N-1)),force=np.ones((B,N-1),bool),points=dict(right=np.arange(B),xy=xy,share=np.ones((B,N-1))),**k)

def kinds_of_future():
    """The six Januaries that the outcome of a forecast can read are the second to the seventh after its newest report."""
    sink=lambda a:[30-a*i for i in range(13)]; others=[sink(.1),sink(.5),sink(.9)]
    for low,kind in ((1,0),(2,3),(7,3),(8,0)):
        x=[30.]*13; x[low]=9.; a=X.ahead_of(futures([x]+others+[[30.]*13]))[0][0,0]; assert (a>=3)==(kind==3),(low,a)
    fall=[60-6.*i for i in range(13)]; a,coming=X.ahead_of(futures([[30.]*13,sink(.5),[40-1.*i for i in range(13)],fall,sink(.1)])); assert a[3,2]>=3 and a[3,1]<3 and a[0,0]==0 and a[2,0]==2 and (a[:3,9:]==-1).all() and coming>0         # reaches 10 or less at January 9, the seventh after report 2
    x=[30.]*13; x[5]=9.; x[4]=n; assert X.ahead_of(futures([x]+others))[0][0,0]==X.HALF_UNKNOWN                 # known to reach the floor, its fall not known
    x=[30.]*13; x[3]=n; a,c1=X.ahead_of(futures([x]+others)); _,c0=X.ahead_of(futures([[30.]*13]+others)); assert a[0,0]>=0 and c1>c0                          # one of the six is missing: counted
    p=futures([[30.]*13]*2+others); far=replace(p,points=dict(p.points,xy=p.points["xy"]+[0,500.])); assert (X.ahead_of(far)[0]==-1).all()

def points_of_that_year():
    """A right with a point at each of two sites belongs half to each; a point drilled later changes nothing before; the order of the points does not matter."""
    p=futures([[30.-.1*i for i in range(13)],[30.-.5*i for i in range(13)],[30-.9*i for i in range(13)]]); T=12; xy=np.array([[0.,0],[40.,0],[20.,0]]); share=np.ones((3,T)); share[0,:6]=1; share[0,6:]=.5; share[1,:6]=0; share[1,6:]=.5
    q=replace(p,q=np.ones((2,T)),force=np.ones((2,T),bool),points=dict(right=np.array([0,0,1]),xy=xy,share=share)); W_=X.exposure(q,X.ahead_of(q)[0]); assert (W_[0][0,:6]==1).all() and W_[0][0,7]==W_[2][0,7]==.5 and (W_[1][1,:8]==1).all()
    o=[2,1,0]; r=replace(q,points=dict(right=q.points["right"][o],xy=xy[o],share=share[o])); V=X.exposure(r,X.ahead_of(r)[0]); assert all(np.array_equal(W_[c],V[c]) for c in W_)
    x=X.remove_leans(np.full((2,T),100.),W_,{0:0.,1:0.,2:np.log(2)},1); assert x[0,0]==100 and x[0,7]==75 and x[1,0]==100                                        # half the report loses half of itself

def leans_are_turned_round():
    """A hint is measured and turned round, in amounts and in zeros; honest corrections are left almost as they are; a farm's points, not its number of reports, carry the weight."""
    d=pair([[100.,100.,0.,50.]]*2,[[130.,100.,50.,50.]]*2); a=np.array([[2,0,2,0]]*2); K={c:(a==c)*1. for c in (0,2)}; L=X.leans(d,K); allof=np.log(330/250)
    np.testing.assert_allclose([L[2],L[0]],[np.log(180/100)-allof,np.log(150/150)-allof]); q=np.full((2,4),10.); np.testing.assert_allclose(X.remove_leans(q,K,L)[0],10*np.exp(-2*np.array([L[2],L[0]]*2)))
    for hint,leak in (("fall",.7),("zeros",.3)):
        p=X.keep(W.place(4,400,whole_block=True,truth="unrelated",leak=leak,hint=hint,start=(55,200))); d=X.donors_from(p); K=X.matching(p,d); L=X.leans(d,K); assert L[2]-L[0]>.15,L; r=X.leans(dict(d,late=X.remove_leans(d["late"],K,L)),K); np.testing.assert_allclose(r[2]-r[0],L[0]-L[2],atol=1e-6)
        once=X.leans(dict(d,late=X.remove_leans(d["late"],K,L,1)),K); assert abs(once[2]-once[0])<1e-6                                                  # once takes the contrast away, twice turns it round
    p=X.keep(W.place(4,400,whole_block=True,wrong=(.3,.3),start=(55,200))); d=X.donors_from(p); K=X.matching(p,d); assert max(abs(v) for v in X.leans(d,K).values())<.05
    assert X.matching(p,dict(d,there=d["there"]&(np.arange(len(p.q))<20)[:,None])) is None and X.rerun_leads(replace(p,copies=()),"pumping lean",[0],draws=20)==[]

def no_lean_without_evidence():
    """Reports without an early figure are no evidence, a total of zero gives no ratio, and units do not matter."""
    p=X.keep(W.place(4,400,whole_block=True,start=(55,200))); d=X.donors_from(p); assert X.matching(p,d) is not None and X.matching(p,dict(d,early=np.full(p.q.shape,n))) is None
    K={0:np.array([[1.,0]]),1:np.array([[0,1.]])}; assert X.leans(pair([[0,1.]],[[1.,1]]),K) is None and X.leans(pair([[1.,1]],[[1.,0]]),K) is None
    e,l=[[3.,1,4]],[[4.,1,5]]; K={0:np.array([[1.,0,0]]),1:np.array([[0,1.,1]])}; a,b=(X.leans(pair(np.array(e)*u,np.array(l)*u),K) for u in (1,1000)); np.testing.assert_allclose(list(a.values()),list(b.values()))
    off=X.leans(pair([[3.,1,4,50]],[[4.,1,5,500]]),{c:np.c_[w,0.] for c,w in K.items()}); np.testing.assert_allclose(list(a.values()),list(off.values()))                              # rights near no site do not shift the rest
    t=X.about_leans(p,d,X.matching(p,d)); assert all(v["reports"]>0 and v["share_of_the_largest_right"]<.1 for v in t.values())

def errors_do_not_cancel():
    """Two fresh years cannot stand for a whole history: a right's undone corrections change from stretch to stretch, and persist inside one where the donor's do."""
    g=np.random.default_rng(13); R,T=400,20; late=np.full((R,T),100.); early=late/np.exp(g.normal(0,.3,(R,1))); r=np.log(X.disturb_reports(late,np.ones((R,T),bool),pair(early,late,np.arange(T)>=T-2),g)[0]/100)
    np.testing.assert_allclose(r[:,0::2],r[:,1::2]); assert abs(np.corrcoef(r[:,0],r[:,2])[0,1])<.2 and abs(r.std()-.3)<.03 and r.mean(1).std()<.15

def bad_tables_are_refused():
    """A report below zero, half a year, a place without coordinates, points that do not add up, an error of zero: each stops the run in words."""
    p=W.place(3,20); q=p.q.copy(); q[0,0]=-1; s=p.since.astype(float); s[0]=1994.5; xy=p.xy.copy(); xy[0]=n; w=p.points["share"].copy(); w[0]=.5; e=np.full(p.level.shape,.1); e[0]=-.1; f=p.force.copy(); f[np.isfinite(p.q)&(p.q>0)]=False; assert X.problems(p)==[]
    for x in (dict(q=q),dict(since=s),dict(xy=xy),dict(points=dict(p.points,share=w)),dict(sigma=e),dict(sigma=0.),dict(force=f),dict(level=p.level[:,:-1]),dict(name=np.repeat("a",20)),dict(copies=(p.copies[0],p.copies[0]))):
        try: X.keep(replace(p,**x))
        except ValueError: pass
        else: raise AssertionError(f"taken: {list(x)}")

def repeats_link_the_first():
    """Two first collapses four years apart are joined only by a second collapse between them; the count of first ones alone is shown beside."""
    a=[20.]*3+[9.,9.]+[20.]*20; b=[20.]*7+[9.,9.]+[20.]*16; c=[9.,9.,20.,20.,20.,9.,9.]+[20.]*18                      # c starts below, so that its collapse in year 5 counts, near both
    p=small([a,b,c],1990,xy=[[0,0],[9,0],[4,0]]); f=X.collapses(p.level,p.floor); assert f==[(0,3),(1,7),(2,5)] and len(set(X.events(p,p.level,f)[0]))==1 and len(set(X.events(p,p.level,f[:2])[0]))==2
    c=[20.,9.,9.]+[20.]*2+[9.,9.]+[20.]*18; p=small([a,b,c],1990,xy=[[0,0],[9,0],[4,0]]); y=np.arange(1991,1998); made=np.zeros((3,7)); made[:,:]=0; d=dict(flag=made[None].repeat(5,0),y=made,moved=made,open=made==0,years=np.arange(1988,1995),h=p.level,dated=made>0,filled=made>0,lost=np.full((3,7),-1)); q=X.counts(p,d)
    assert q["collapses"]==4 and q["sites_that_collapse"]==3 and q["separate_events"]==1 and q["events_of_first_collapses_alone"]==2

CHECKS=(collapses_by_hand,first_entry,nothing_from_the_future,order_does_not_matter,known_floor_only,dated_copies,filled_in_years_enter_the_fit,why_forecasts_are_lost,events_by_hand,left_out_sites_link_nothing,repeats_link_the_first,counts_are_blind,requirement_by_steps,regions_by_hand,later_floor_is_no_reference,memory_by_a_slow_road,intervals_by_a_slow_road,each_comparison_has_its_own_squares,verdicts_in_order,whole_sets_alone,stages_apart,corrections_doubled,nothing_later_sets_the_size,shared_year_kept_in_the_fallback,donors_are_what_the_copies_hold,nothing_disturbed_nothing_changed,higher_rock_thinner_water,rock_cuts_the_layers,rock_reaches_every_reader,old_years_are_corrected_too,error_of_each_january,renewal_held_in_its_interval,codes_to_errors,kinds_of_future,points_of_that_year,leans_are_turned_round,no_lean_without_evidence,errors_do_not_cancel,bad_tables_are_refused)
# ------------------------------------------------ errors put in, one at a time
O={k:getattr(X,k) for k in ("collapses","entered","fit","stream","may_be_forecast","keep","forecasts","events","counts","meets","region_warning","on_course","squares_of","outcomes","smooth_away","errors_of")}
def every_dip(h,floor): return [(i,a) for i,(x,f) in enumerate(zip(h,floor)) for a in range(len(x)-1) if x[a]<=f and x[a+1]<=f]
def one_stream():
    g=np.random.default_rng(1); return lambda *a:g
def whole_record(p,*a,**k): return O["forecasts"](replace(p,q=np.where(np.isfinite(p.q),np.nanmean(p.q,1,keepdims=True),p.q)),*a,**k)
def neighbours_everywhere(p,h,found): return O["events"](replace(p,droughts=()),h,found)
def one_division(p,h,found): return O["events"](replace(p,division=np.zeros(len(p.name),int),droughts=p.droughts[:1]),h,found)
def flagged_only(p,f): return O["counts"](p,dict(f,flag=np.where(f["flag"]==1,1.,n)))
def one_grid(xy,side): return [O["squares_of"](xy,side)[0]]*4
def with_itself(h,floor,district):
    low=(h<=floor)&np.isfinite(h); return np.array([float(low[district==d].mean()>(low[district!=d].mean() if (district!=d).any() else 0)) for d in district])
def one_error(h,q,s,*a,**k): return O["fit"](h,q,np.full(np.shape(h),float(np.mean(s))) if np.ndim(s) else s,*a,**k)
def next_january(h,q,s,*a,**k): return O["fit"](h,q,np.c_[s[:,1:],s[:,-1:]] if np.ndim(s) else s,*a,**k)
def smallest_error(c,t): return np.where([[x is None or x!=x or not str(x).strip() for x in r] for r in c],min(t.values(),default=1),O["errors_of"](c,t))
SOURCE=Path(X.__file__).read_text()
def text(old,new):
    """The scoring script with one passage written as it once was, or as it should not be."""
    if SOURCE.count(old)!=1: raise SystemExit(f"the passage to change is there {SOURCE.count(old)} times: {old}")
    return SOURCE.replace(old,new)
# (what is wrong, functions put in or the changed source, the check that must fail)
ERRORS=(
    # the fifth review
    ("filled-in years kept out of the fit",text("f=fit(hh,full,","f=fit(hh,np.where(filled_in(use,t)[:,:c],np.nan,full),")+"\ndef filled_in(use,t): raw,full,_=use(t); return ~np.isfinite(raw)\n",filled_in_years_enter_the_fit),
    ("filled in although calibration forbids it",text("full=full if p.fill else raw; ",""),filled_in_years_enter_the_fit),
    ("a floor learned later read by R5",text("near=np.where(on_time[:,j],hh[:,-1],np.nan)","near=hh[:,-1]"),later_floor_is_no_reference),
    ("no other region taken as no warning",text("if x>=LEAST_OTHERS and y>0: out[i]=float(low[a].sum()/x>low[b].sum()/y)","if x>=LEAST_OTHERS: out[i]=float(y>0 and low[a].sum()/x>low[b].sum()/max(y,1))"),regions_by_hand),
    ("the six Januaries read one year early",text("six=slice(t+2,t+3+HORIZON)","six=slice(t+1,t+2+HORIZON)"),kinds_of_future),
    ("a fall that is not known taken as the slower half",text("REACHING+(f>(np.median(fast) if len(fast) else np.inf)),HALF_UNKNOWN)","REACHING+(f>(np.median(fast) if len(fast) else np.inf)),REACHING)"),kinds_of_future),
    ("reports without an early figure counted as evidence",text('ok=paired(donors)&((donors["early"]>0)|(donors["late"]>0))','ok=donors["there"]&(donors["late"]>0)'),no_lean_without_evidence),
    ("a ratio made up where a total is zero",text("if not total or min(min(v) for v in total.values())<=0: return None","total={c:[max(x,1e-9) for x in v] for c,v in total.items()}"),no_lean_without_evidence),
    ("rights near no site let into the common ratio",text("whole=ratio(np.sum(list(total.values()),0))",'whole=ratio([np.where(ok,donors[k],0).sum() for k in ("early","late")])'),no_lean_without_evidence),
    ("each rerun draws numbers of its own",text('def forecasts(p,draws=DRAWS,corrected=None,with_R4=True):','TURN=[0]\ndef forecasts(p,draws=DRAWS,corrected=None,with_R4=True):\n    TURN[0]+=1; own=TURN[0]; return forecasts_(p,draws,corrected,with_R4,lambda *a:stream(own,*a))\ndef forecasts_(p,draws,corrected,with_R4,stream):'),nothing_disturbed_nothing_changed),
    ("one rerun enough for a verdict",text('if len(rows)<expected: return None,f"{len(rows)} of {expected} reruns at hand"',"if not rows: return None,''"),whole_sets_alone),
    ("a rerun counted twice",text('if len(set(at))<len(at): raise ValueError(f"{kind}: a rerun appears twice")',"pass"),whole_sets_alone),
    ("reports that could not be put back passed over",text("if worst>MOST_UNSUPPORTED:","if worst>1:"),whole_sets_alone),
    ("the caller's go-ahead believed",text('go=bool(c["forecasts"] and meets(','go=c["go_ahead"] or bool(c["forecasts"] and meets('),stages_apart),
    ("other inputs let into stage 4",text('if fingerprint(p,sealed["draws"])!=sealed["inputs"]:','if False:'),stages_apart),
    ("squares of the tracker taken for those of the comparison",text('int(((c[0][:,1]+c[0][:,3])>0).sum())','m'),each_comparison_has_its_own_squares),
    ("no cases read as a lead of nothing",text('if about[k]["squares"]>=LEAST_SQUARES and both(parts[k]) else None','if True else None').replace('if not any_.any(): return {k:dict(ends=None,','if not any_.any(): return {k:dict(ends=(0,0),'),each_comparison_has_its_own_squares),
    ("a year in which no report came taken as not in the copy",text("held[:,c-1]; raw=","held[:,c-1]&np.isfinite(copies[k].q[:,c-1]).any(); raw="),dated_copies),
    ("a copy that leaves a right out read all the same",text("held[:,c-1]; raw=","copies[k].covered[:,c-1].any()|held[:,c-1]; raw="),dated_copies),
    ("a report put back by what was pumped later",text("a=x[:,max(0,t-USUAL_YEARS):t]","a=x"),nothing_later_sets_the_size),
    ("a report without a donor passed over in silence",text("row[need]=-1; way[need]=3","row[need]=-1"),nothing_later_sets_the_size),
    ("any year taken where the donor's state does not fit",text("if len(pool) and here.any():","if False:"),shared_year_kept_in_the_fallback),
    ("donors taken where the copy holds nothing",text("pair=cover.any(0)&then&p.force","pair=(np.array([x.year for x in c])[:,None]>p.first+np.arange(T)).any(0)[None]&p.force"),donors_are_what_the_copies_hold),
    ("the youngest age taken from a handful",text("if v>=LEAST_DONORS]; ages","if v]; ages") if "if v>=LEAST_DONORS]; ages" in SOURCE else text("ages=[k for k,v in n.items() if v>=LEAST_DONORS]","ages=[k for k,v in n.items() if v]"),donors_are_what_the_copies_hold),
    ("yield and floor left as they were when the rock moves",text("new=p.ground(e)","new=p.ground(0*e)"),rock_reaches_every_reader),
    ("a site that lost its floor scored all the same",text('"since":np.where(lost,-1,new["since"])','"since":p.since,"floor":np.where(lost,p.floor,new["floor"])'),rock_reaches_every_reader),
    ("a right placed whole at its last point",text("np.add.at(w,p.points[\"right\"],np.where(kinds==c,p.points[\"share\"],0.))","w[p.points[\"right\"]]=np.where(kinds==c,1.,w[p.points[\"right\"]])"),points_of_that_year),
    ("a report counted whole at each of its points",text('np.where(kinds==c,p.points["share"],0.)','np.where(kinds==c,1.,0.)'),points_of_that_year),
    ("bad tables let in",text('if bad: raise ValueError("; ".join(bad))',"pass"),bad_tables_are_refused),
    ("the first collapses alone make the events",text("ruled,strict,largest=events(p,f[\"h\"],counted)","ruled,strict,largest=events(replace(p,range_miles=0.),f[\"h\"],counted)"),repeats_link_the_first),
    # earlier errors
    ("the lean passed over",{"remove_leans":lambda q,W,L,times=2:q.copy()},leans_are_turned_round),("zeros left out of the lean",text('np.isfinite(donors["early"])&np.isfinite(donors["late"])','(donors["early"]>0)&(donors["late"]>0)'),leans_are_turned_round),
    ("one short history for all years",{"stretches":lambda f:np.zeros(len(f),int)},errors_do_not_cancel),("corrections doubled where once decides",text("out[i,j]=q[i,j]/r**times","out[i,j]=q[i,j]/r**2"),corrections_doubled),("corrections taken once where doubled is asked",text("out[i,j]=q[i,j]/r**times","out[i,j]=q[i,j]/r"),corrections_doubled),
    ("the second check left out of the verdict",text('pumping_lean=about["pumping lean"]["check"]','pumping_lean="passed"'),verdicts_in_order),("the floor passed over in the kind of future",text("reach[:,t]=low[:,six].any(1)","reach[:,t]=False"),kinds_of_future),
    ("old years taken as never corrected",text("there=pair&(age==ages[0])","there=pair"),old_years_are_corrected_too),("each right given a year of its own",text("g.choice(np.flatnonzero(fresh),T)),(2,R,1))","0),(2,R,1)); col=np.where(fresh[None,None],col,g.choice(np.flatnonzero(fresh),(2,R,T)))"),old_years_are_corrected_too),
    ("one measurement error for all levels, against the plain calculation",{"fit":one_error},error_of_each_january),("one measurement error for all levels, against the truth",{"fit":one_error},renewal_held_in_its_interval),("the error of the wrong January",{"fit":next_january},error_of_each_january),
    ("no code taken as the smallest error",{"errors_of":smallest_error},codes_to_errors),("an empty cell read as an unknown code",text("c is None or c!=c or","c is None or"),codes_to_errors),
    ("every year below the floor a new collapse",{"collapses":every_dip},collapses_by_hand),("nine Januaries asked, wherever they lie",{"entered":lambda h,q:np.cumsum(np.isfinite(h),1)>=9},first_entry),
    ("pumping of the whole record read at every forecast",{"forecasts":whole_record},nothing_from_the_future),("one random stream used in turn",{"stream":one_stream()},order_does_not_matter),
    ("the date of the floor passed over",{"may_be_forecast":lambda s,y:np.ones((len(s),len(y)),bool)},known_floor_only),("a site without a floor given another one",{"keep":lambda p:replace(p,floor=np.where(np.isfinite(p.floor),p.floor,10.))},left_out_sites_link_nothing),
    ("droughts passed over in the count of events",{"events":neighbours_everywhere},events_by_hand),("one drought for every division",{"events":one_division},events_by_hand),("a course that cannot be read taken as a decline",{"on_course":lambda *a:O["on_course"](*a) is not False},events_by_hand),
    ("counts that read the warnings",{"counts":flagged_only},counts_are_blind),("a share below 5% read as 5%",{"meets":lambda need,s,h,e,lo,hi:O["meets"](need,s,h,e,max(lo,.05),max(hi,.05))},requirement_by_steps),("unknown statuses passed over",{"meets":lambda need,s,h,e,lo,hi:O["meets"](need,s,h,e,lo,lo)},requirement_by_steps),
    ("a site judged by itself in R5",{"region_warning":with_itself},regions_by_hand),("R4 without taking the trend away",{"smooth_away":lambda x:x},memory_by_a_slow_road),("one grid in place of four",{"squares_of":one_grid},intervals_by_a_slow_road),
    ("a rerun without a value left out",text("low,high=np.median(np.where(np.isfinite(x),x,-2),0),np.median(np.where(np.isfinite(x),x,2),0)","low=high=np.nanmedian(x,0)"),verdicts_in_order),
    ("the error of the rock with the wrong sign",text("return replace(p,bed=p.bed+e,","return replace(p,bed=p.bed-e,"),higher_rock_thinner_water),("outcomes one year late",{"outcomes":lambda h,t,f:O["outcomes"](np.c_[h[:,1:],h[:,-1:]],t,f)},collapses_by_hand))
def main():
    global F0
    warnings.simplefilter("ignore",RuntimeWarning)
    for c in CHECKS: c(); print("PASS",c.__name__,"-",c.__doc__.split("\n")[0],flush=True)
    good,whole=F0,dict(X.__dict__)
    for name,change,check in ERRORS:
        if isinstance(change,str): exec(compile(change,X.__file__,"exec"),X.__dict__)
        else: X.__dict__.update(change)
        try:
            if name.startswith("outcomes"): F0=X.forecasts(BASE,60)
            check()
        except (AssertionError,IndexError,ValueError,KeyError,TypeError) as e: print("CAUGHT",name,"" if isinstance(e,AssertionError) else f"({type(e).__name__})",flush=True)
        else: raise SystemExit(f"NOT CAUGHT: {name}")
        finally: F0=good; X.__dict__.clear(); X.__dict__.update(whole)
    print(f"ALL {len(CHECKS)} CHECKS PASSED, ALL {len(ERRORS)} ERRORS CAUGHT")
if __name__=="__main__": main()
