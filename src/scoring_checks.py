"""Checks of scoring.py by hand and on made-up places, each also run with an error put in. Run: python src/scoring_checks.py"""
import json, types, warnings
from dataclasses import replace
from pathlib import Path
import numpy as np, scoring as X, scoring_worlds as W, ground as G, materials as M
from well_model import TAU_GRID
n=np.nan; ONLY=lambda code:np.eye(len(M.ENTRIES))[M.CODE[code]]            # ground of this material alone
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
    return [dict(kind=k,number=i,leads=leads.get(k,[.1,.1]),inputs="a",**{w:SAYS[w] for w in X.MUST_HOLD[k]}) for k,m in {**X.EXPECTED,**X.BESIDE}.items() if k!=leave for i in range(m)]

KIND=dict(reports=300,rights=40,years=3,late_over_early=1.02,lean=.01,share_of_the_largest_right=.05,lean_without_it=.01,lean_without_one_year=[.01,.02],zero_to_amount=0,amount_to_zero=1,missing_at_first=2,missing_later=0)
SAYS=dict(not_put_back=0.,not_put_back_of_the_headline=0.,not_put_back_of_the_rerun=0.,reports_read_as_corrected=100,reports_read_in_the_headline=90,reports_read_in_the_rerun=95,reports_read_in_the_rerun_alone=10,not_put_back_of_all=0.,donors_found=dict(zip(X.FOUND,(.9,.1,0.,0.))),age_at_first_sight=1,
    kinds_of_future={c:KIND for c in range(3)},januaries_to_come_alone=0,january_missing_alone=0,both_to_come_and_missing=0,settled_futures_alone=dict(lean=None,reason="too few"),sites_that_collapse=90,separate_events=30,sites_unscored=0,forecasts_without_yield=0)
def taken(rows,kind,expected=1):
    try: X.gathered(rows,kind,expected)
    except ValueError: return False
    return True

def holes_are_not_thinned_out():
    """Reports that cannot be put back stop the check where they are too many for the headline, for the rerun or for both together, whichever way the leads point; sound reports read in one of them hide no hole in another."""
    T=20; q=np.full((6,T),100.); q[1:,7]=q[1:,13]=n; p=X.keep(replace(small([np.maximum(40-3.*np.arange(21),4),[50.]*21],1990,xy=[[0,0],[100,0]],fill=False),q=q,force=np.ones((6,T),bool),radius=1.,points=dict(right=np.arange(6),xy=np.array([[0.,0]]+[[100.,0]]*5),share=np.ones((6,T)))))
    kept=X.donors_from,X.disturb_reports; X.donors_from=lambda p:dict(age=1)
    def row(hole,back):                                                                                     # one report of the falling site cannot be put back; `back` gives the other site's two lost years, which opens its windows
        cells=np.zeros(q.shape,bool); cells[hole]=True; X.disturb_reports=lambda *a:(back,dict(cells=cells,**SAYS["donors_found"])); return X.rerun_leads(p,"pumping",[0],20)[0]
    try: opens=row((0,0),np.where(np.isfinite(q),q,100.)); shut=np.full(q.shape,100.); shut[0]=n; closes=row((0,0),shut); late=row((1,13),np.where(np.isfinite(q),q,100.))
    finally: X.donors_from,X.disturb_reports=kept
    assert [opens[k] for k in X.READ_BY.values()]==[79,9,79] and opens["not_put_back"]==1/79<X.MOST_UNSUPPORTED<1/9==opens["not_put_back_of_the_headline"] and closes["not_put_back_of_the_rerun"]==0 and closes["reports_read_in_the_headline"]==9 and late["not_put_back_of_the_headline"]==0
    for leads in ([.1,.2],[-.1,.2]):
        for r in (opens,closes): a=X.about_reruns([dict(r,leads=leads)],"pumping",1); assert a["check"]=="not evaluable" and "11.1%" in a["reason"] and a["most_not_put_back_of_the_headline"]==dict(share=.1111,reports=1,of=9,rerun=0),a
        assert X.about_reruns([dict(late,leads=leads)],"pumping",1)["check"]==("passed" if leads[0]>0 else "fired")
    w=dict(SAYS,kind="pumping",number=0,leads=[.1,.1]); rerun=dict(w,reports_read_in_the_headline=990,reports_read_in_the_rerun=20,reports_read_in_the_rerun_alone=10,reports_read_as_corrected=1000,not_put_back=1/1000,not_put_back_of_the_rerun=1/20); assert "5.0%" in X.about_reruns([rerun],"pumping",1)["reason"]          # and the other way round
    both=dict(w,reports_read_in_the_headline=100,reports_read_in_the_rerun=100,reports_read_in_the_rerun_alone=20,reports_read_as_corrected=120,not_put_back=4/120,not_put_back_of_the_headline=2/100,not_put_back_of_the_rerun=2/100); assert "3.3%" in X.about_reruns([both],"pumping",1)["reason"]          # two sets under the line can lie above it together
    worse=dict(w,number=1,reports_read_in_the_headline=50,reports_read_in_the_rerun=50,reports_read_in_the_rerun_alone=0,reports_read_as_corrected=50,**{k:1/50 for k in X.READ_BY}); a=X.about_reruns([w,worse],"pumping",2); assert a["check"]=="passed" and a["most_not_put_back"]==dict(share=.02,reports=1,of=50,rerun=1) and a["reports_read_as_corrected"]==[50,75.,100]
    none=dict(w,**{k:0 for k in X.READ_BY.values()},reports_read_in_the_rerun_alone=0); assert taken([none],"pumping") and not taken([dict(none,not_put_back_of_the_headline=.01)],"pumping")          # every forecast from a dated copy: nothing read as corrected, nothing to put back

def rows_say_everything():
    """A row says all that its kind of rerun measures, each figure possible and the three sets of reports in agreement; what the script makes is taken, before and after a file."""
    for k in X.MUST_HOLD:
        r=dict(kind=k,number=0,leads=[.2,.3],**{w:SAYS[w] for w in X.MUST_HOLD[k]}); assert taken([r],k),k
        for w in X.MUST_HOLD[k]: assert not taken([{a:b for a,b in r.items() if a!=w}],k) and not taken([dict(r,**{w:None})],k) and not taken([dict(r,**{w:False})],k) and not taken([dict(r,**{w:-1})],k),(k,w)
    r=dict(SAYS,kind="pumping",number=0,leads=[.2,.3])
    for x in (dict(reports_read_as_corrected=99),dict(reports_read_in_the_rerun=101),dict(not_put_back=.005),dict(not_put_back_of_the_headline=1/90),dict(not_put_back=5/100),dict(donors_found={}),dict(donors_found=dict(SAYS["donors_found"],none=.5)),dict(donors_found={"a friend":1.})): assert not taken([dict(r,**x)],"pumping"),x
    r=dict(SAYS,kind="pumping lean",number=0,leads=[.2,.3]); f=lambda **x:{**{0:dict(KIND,**x)},1:KIND,2:KIND}; assert taken([dict(r,kinds_of_future={c:KIND for c in range(4)})],r["kind"]) and taken([dict(r,kinds_of_future=f(lean_without_it=None,lean_without_one_year=[]))],r["kind"])
    for x in ({},{0:KIND},{c:KIND for c in (0,1,3)},{c:KIND for c in (0,1,2,4)},{"nonsense":KIND},{c:{} for c in range(3)},f(reports=0),f(rights=-100),f(rights=301),f(share_of_the_largest_right=7),f(lean=n),f(lean=None),f(late_over_early=0),f(lean_without_one_year=[None]),f(zero_to_amount=.5),f(own=1)): assert not taken([dict(r,kinds_of_future=x)],r["kind"]),x
    for x in ({},dict(lean=None),dict(lean={0:.1},reports={0:5}),dict(lean={0:.1},reports={c:5 for c in range(3)}),dict(lean=None,reports={c:-5 for c in range(3)})): assert not taken([dict(r,settled_futures_alone=x)],r["kind"]),x
    p=replace(X.keep(W.place(3,250)),rock_errors=np.array([-2.,1.,3.]))
    for k in ("pumping","pumping doubled","pumping lean","pumping lean once","bedrock"):
        a=X.rerun_leads(p,k,[0],20); assert a and taken(a,k) and taken(json.loads(json.dumps(a)),k),k; assert X.about_reruns(json.loads(json.dumps(a)),k,1)["check"]==X.about_reruns(a,k,1)["check"]; json.dumps(X.about_reruns(a,k,1))
    try: X.gathered([dict(r,kind="pumping")],"pumping",2)
    except ValueError as e: raise AssertionError("a sound row refused") from e

def a_result_is_known_by_its_mark():
    """The result of stage 4 names the seal it belongs to and carries a mark over all it says; it lives through a file. A seal of stage 3, a result put together by hand, one altered, or that of another seal is refused."""
    a=X.stage_three(BASE,60); keep=X.meets; short=X.stage_four(BASE,a,(),50,trial=True); X.meets=lambda *b:True
    try: b=X.stage_three(BASE,60); r=X.stage_four(BASE,b,X.rerun_leads(BASE,"pumping lean",[0],60),50,trial=True)
    finally: X.meets=keep
    no=lambda *v:not good(*v)
    def good(*v):
        try: return X.result_of(*v) is v[0]
        except ValueError: return False
    assert good(r,b,True) and good(json.loads(json.dumps(r)),b,True) and good(short,a,True) and short["verdict"]=="not enough evidence" and r["verdict"] in ("fail","incomplete")
    assert no(b,b,True) and no(r,b,False) and no(r,a,True) and no(r,dict(b,made="wrong"),True) and no(None,b,True) and no(dict(inputs=b["inputs"],verdict="fail",trial=""),b,True) and no({k:v for k,v in r.items() if k!="trial"},b,False)
    for x in (dict(verdict="pass"),dict(tracker=.99),dict(fired=[]) if r["fired"] else dict(fired=["R2"]),dict(stage=3),dict(mark="")): assert no(dict(r,**x),b,True),x

def whole_sets_alone():
    """One rerun of 500 decides nothing, for or against; a rerun given twice, one never asked for, half a row, an impossible lead, other inputs, or a row that does not say how many reports could not be put back, stop the run."""
    r=reruns(); one=lambda k:[x for x in r if not (x["kind"]=="pumping" and x["number"]!=k)]; a=X.about_reruns(one(3),"pumping",500); assert a["check"]=="not evaluable" and "1 of 500" in a["reason"] and X.about_reruns([dict(x,leads=[-1,-1]) for x in one(3)],"pumping",500)["check"]=="not evaluable"
    assert X.about_reruns(r,"pumping",500,"a")["check"]=="passed" and X.about_reruns(r,"pumping lean",1)["check"]=="passed"
    for bad in (r+[r[0]],[dict(r[0],number=500)],[dict(r[0],leads=[.1])]+r[1:],[dict(r[0],leads=[.1,3.])]+r[1:],[dict(r[0],leads=[.1,np.inf])]+r[1:],[dict(r[0],inputs="b")]+r[1:],[{k:v for k,v in r[0].items() if k!="not_put_back"}]+r[1:],*([dict(r[0],not_put_back=v)]+r[1:] for v in (n,-1.,1.5,None)),[dict(r[0],number=0.)]+r[1:],[dict(r[0],number=False)]+r[1:],r+[dict(kind="typo",number=0)],*([dict(r[0],**x)]+r[1:] for x in (dict(age_at_first_sight=-9),dict(age_at_first_sight=0),dict(age_at_first_sight=1.5),dict(reports_read_as_corrected=-1),dict(not_put_back_of_the_headline=2.),dict(not_put_back_of_the_rerun="a")))):
        try: X.gathered(bad,"pumping",500,"a")
        except ValueError: pass
        else: raise AssertionError("a malformed set of reruns was taken")
    for k,x in (("pumping lean",dict(kinds_of_future="none")),("pumping lean",dict(kinds_of_future={0:dict(reports=-1)})),("bedrock",dict(sites_unscored=-1)),("bedrock",dict(forecasts_without_yield=.5))):
        try: X.about_reruns([dict(y,**x) if y["kind"]==k else y for y in r],k,X.EXPECTED[k],"a")
        except ValueError: pass
        else: raise AssertionError(f"an impossible row was taken: {x}")
    try: X.verdict(BASE,F0,dict(go_ahead=True),[dict(kind="typo",number=0)],20)
    except ValueError: pass
    else: raise AssertionError("a rerun of no known kind passed over by the verdict")
    a=X.about_reruns([dict(x,not_put_back=.2,not_put_back_of_the_headline=.2,not_put_back_of_the_rerun=.2) if "not_put_back" in x else x for x in r],"pumping",500); assert a["check"]=="not evaluable" and "20.0%" in a["reason"]

def stages_apart():
    """Stage 3 gives no warning away; stage 4 is refused for other inputs, and works out for itself whether the counts suffice."""
    p=BASE; a=X.stage_three(p,60); assert set(a)=={"counts","inputs","made","draws"} and a["counts"]==X.counts(p,F0) and not a["counts"]["go_ahead"]
    v=X.stage_four(p,a,(),50,trial=True); assert v["verdict"]=="not enough evidence" and "tracker" not in v
    for forged in (dict(go_ahead=True),dict(forecasts=0,sites=999),dict(share_changing=.99)):                                          # neither a go-ahead nor a lack of evidence is taken on anyone's word
        try: X.stage_four(p,dict(a,counts=dict(a["counts"],**forged)),(),50,trial=True)
        except ValueError: pass
        else: raise AssertionError(f"forged counts taken: {forged}")
    lv=p.level.copy(); lv[0,-1]+=1
    for x in (replace(p,level=lv),replace(p,radius=2.5),replace(p,fill=False),replace(p,copies=p.copies[:1]),replace(p,floor=p.floor+1)):
        try: X.stage_four(x,a,trial=True)
        except ValueError: pass
        else: raise AssertionError("stage 4 ran on other inputs")
    keep=X.meets; X.meets=lambda *b:True
    try:
        b=X.stage_three(p,60); v=X.stage_four(p,b,(),50,trial=True); assert v["verdict"] in ("incomplete","fail") and "no result" in v["trial"]
        try: X.stage_four(p,dict(b,counts=dict(b["counts"],collapses=1)),trial=True)
        except ValueError: pass
        else: raise AssertionError("changed counts were taken")
    finally: X.meets=keep

def seal_holds_everything():
    """The seal breaks when the bar of the go-ahead, its table, the errors of the rock, any setting, a log or any script behind the test changes; and fewer draws or reruns than registered are refused."""
    import tempfile
    p=replace(BASE,rock_errors=np.array([0.,1.])); a=X.fingerprint(p,20); assert X.fingerprint(p,20)==a!=X.fingerprint(replace(p,rock_errors=np.array([0.,25.])),20)
    for name,other in (("MIN_EVENTS",1),("SHARES",tuple(X.SHARES)[:-1]),("LEAST_SQUARES",2),("MOST_UNSUPPORTED",.5),("EXPECTED",dict(X.EXPECTED,bedrock=1)),("NEED",None)):
        keep=getattr(X,name)
        if name=="NEED": other=Path(tempfile.mkdtemp())/"need.json"; d=json.loads(keep.read_text()); d["decisions"]["requirement"]["0.05"]=[dict(B=1,D=1,G=1)]; other.write_text(json.dumps(d))
        setattr(X,name,other)
        try: assert X.fingerprint(p,20)!=a,name
        finally: setattr(X,name,keep)
    assert {"scoring.py","ground.py","materials.py","well_model.py","well_power.py","make_logs.py","individual_floors.py","measured_floor.py","calibration.py","site_floors.py","final_rules.py"}<={m.name for m in X.scripts()}
    x,y=(X.rerun_leads(replace(p,rock_errors=np.array([e])),"bedrock",[k],20)[0] for k,e in ((0,0.),(1,25.)))
    try: X.gathered([x,y],"bedrock",2,x["inputs"])
    except ValueError: pass
    else: raise AssertionError("reruns with other errors of the rock put together")
    grade=np.eye(5)[4]; logs=lambda v:G.Logs(np.zeros((5,2)),np.full(5,1980),np.full(5,80.),[[(0.,79.,1.,ONLY("sdg"),grade),(79.,80.,1.,ONLY(v),grade)]]*5,np.tile(ONLY("ca"),(5,1))); place_=lambda v:replace(small([[60.]*12]),ground=G.ground(np.zeros((1,2)),logs(v),np.array([60.]),np.arange(2000,2012),1.,.02,.05,[30.],[1994]))
    assert X.fingerprint(place_("sdg"),20)!=X.fingerprint(place_("c"),20) and X.fingerprint(X.keep(place_("sdg")),20)!=X.fingerprint(X.keep(place_("c")),20)          # a layer in the lowest foot, which rock 1 foot higher hides
    for k in (dict(resamples=50),dict(expected=dict(pumping=1)),{}):
        try: X.stage_four(p,dict(inputs=X.fingerprint(p,20 if not k else X.DRAWS),draws=20 if not k else X.DRAWS,counts=X.counts(BASE,F0)),(),**k)
        except ValueError as e: assert "registered" in str(e)
        else: raise AssertionError(f"fewer than registered let through: {k}")
    assert X.rerun_leads(BASE,"bedrock",[0],20)==[]                                                                                  # no errors of the rock at hand: no answer
    try: X.keep(replace(W.place(3,20),rock_errors=np.array([0.,n])))
    except ValueError: pass
    else: raise AssertionError("an error of the rock without a height taken")

def seal_same_elsewhere():
    """Another run of the same code on the same inputs, as on another machine, gives the same mark; otherwise no set of reruns made in pieces could be put together."""
    import os, subprocess, sys, tempfile
    d=Path(tempfile.mkdtemp())/"src"; d.mkdir(); (d.parent/"data").symlink_to(Path(X.__file__).resolve().parents[1]/"data"); [(d/m.name).write_bytes(m.read_bytes()) for m in Path(X.__file__).parent.glob("*.py")]; (d/"scoring.py").write_text(CHANGED[0] or SOURCE); say="import sys; sys.path.insert(0,sys.argv[1]); import numpy as np, scoring as X, scoring_worlds as W; from pathlib import Path; X.NEED=Path(sys.argv[2]); print(X.fingerprint(X.replace(X.keep(W.place(3,20)),rock_errors=np.array([0.,1.])),20))"
    run=lambda seed:subprocess.run([sys.executable,"-B","-c",say,str(d),str(X.NEED)],capture_output=True,text=True,env=dict(os.environ,PYTHONHASHSEED=seed)); a,b=run("1"),run("2"); assert a.stdout and a.stdout==b.stdout,a.stderr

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
    x,how=at([0,100,100,100]); assert x[0,0]==0 and how["none"]==.25 and how["cells"].tolist()==[[True,False,False,False]]                                                    # nothing pumped before
    x,how=at([100,n,100,100]); assert np.isnan(x[0,1]) and how["none"]==.25                                            # no missing report among the donors
    assert at([100,0,100,100])[1]["none"]==0
    u=X.usual_before(np.array([[100.,0,0,n,0,5],[0.,0,0,0,0,9]])); assert u[0,5]==25 and u[0,3]==100/3 and np.isnan(u[1]).all()          # years without pumping are years; a missing one is none
    late=np.array([[100.,100,100,100,100,0]]); early=late.copy(); early[0,-1]=50; x,_=X.disturb_reports(np.array([[100.,0,0,0,0,0]]),np.ones((1,6),bool),pair(early,late,np.arange(6)==5),np.random.default_rng(1)); assert x[0,-1]==10.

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
    assert a["age_at_first_sight"]==b["age_at_first_sight"]==1 and set(range(3))<=set(a["kinds_of_future"]) and a["januaries_to_come_alone"]+a["both_to_come_and_missing"]>0 and abs(sum(b["donors_found"].values())-1)<1e-3

def nothing_disturbed_nothing_changed():
    """A rerun in which no report changes gives the very same warnings, since headline and reruns draw the same numbers."""
    c=tuple(replace(v,q=np.where(v.covered,BASE.q,n)) for v in BASE.copies); p=replace(BASE,copies=c); L=X.leads(X.forecasts(p,40,with_R4=False)); main=[L[k][0]-L[k][1] for k in ("R7","R7L")]
    assert X.rerun_leads(p,"pumping",[0,7],draws=40)[1]["leads"]==main and X.rerun_leads(replace(p,rock_errors=np.zeros(1)),"bedrock",[3],40)[0]["leads"]==main
    keep=X.matching; X.matching=lambda p,d,kinds=None:(np.zeros(p.points["share"].shape,int),{0:np.ones(p.q.shape)})
    try: assert X.rerun_leads(p,"pumping lean",[0],draws=40)[0]["leads"]==main
    finally: X.matching=keep

def higher_rock_thinner_water():
    """Rock found 2 feet higher than the map makes the water 2 feet thinner, in every year and for every reader."""
    p=X.disturb_bedrock(BASE,[2.],np.random.default_rng(7)); d=(p.level-p.bed[:,None])-(BASE.level-BASE.bed[:,None]); np.testing.assert_allclose(d[np.isfinite(d)],-2); q=X.disturb_bedrock(BASE,[-9.,9.],np.random.default_rng(7),True); s=X.squares_of(BASE.xy,BASE.side)[0]; e=q.bed-BASE.bed
    assert all(len(set(np.round(e[s==k],6)))==1 for k in set(s)) and len(set(np.round(e,6)))==2

def one_right_each(B,T): return dict(q=np.ones((B,T)),force=np.ones((B,T),bool),points=dict(right=np.arange(B),xy=np.c_[np.zeros(B),np.zeros(B)],share=np.ones((B,T))))

def rock_cuts_the_layers():
    """Rock 2 feet higher takes the lowest layer away, and yield and floor follow, by hand; a log that no longer tells enough leaves the site without either."""
    grade=lambda k:np.eye(5)[k]; layers=[(0.,50.,1.,ONLY("sdg"),grade(4)),(50.,78.,1.,ONLY("fsnd"),grade(3)),(78.,80.,1.,ONLY("c"),grade(0))]         # 50 feet of sand and gravel at 25%, 28 of fine sand at 21%, and 2 of clay at 2% on the rock
    L=G.Logs(np.zeros((5,2)),np.full(5,1980),np.full(5,80.),[layers]*5,np.tile(ONLY("ca"),(5,1))); k=np.array([0,0,0,.0025,.0025]); at=G.ground(np.zeros((1,2)),L,np.array([60.]),np.arange(1990,1993),1.,.02,.05,[30.],[1994],k,[True])
    a,b=at([0.]),at([2.]); np.testing.assert_allclose(a["s_mean"],(30*.25+28*.21+2*.02)/60); np.testing.assert_allclose(b["s_mean"],(30*.25+28*.21)/58); np.testing.assert_allclose(a["holds"][0,0][[M.CODE[x] for x in ("sdg","fsnd","c")]],np.array([30,28,2])/60); assert (a["s_error"]==.02).all()
    # C(h) = h * .0025 * (feet of sand and gravel in h). Over the mapped rock h(h-2) >= 400, so 21.5 in half feet; over the higher rock h*h >= 400, so 20.
    assert a["floor"][0]==21.5 and b["floor"][0]==20. and a["since"][0]==b["since"][0]==1994
    c=at([-20.]); assert np.isnan(c["floor"][0]) and c["since"][0]==-1 and np.allclose(c["s_mean"],.075) and (c["s_error"]==.05).all()          # rock 20 feet lower: a quarter of the depth is described by no log
    far=G.ground(np.zeros((1,2)),replace(L,xy=np.full((5,2),9.)),np.array([60.]),np.arange(1990,1993),1.,.02,.05,[30.],[1994],k,[True])([0.]); assert np.isnan(far["floor"][0]) and np.allclose(far["s_mean"],.075)
    late=G.ground(np.zeros((1,2)),replace(L,year=np.array([1980]*4+[1991])),np.array([60.]),np.arange(1990,1994),1.,.02,.05,[30.],[1994])([0.]); np.testing.assert_allclose(late["s_mean"][0],[.075,.075,(7.5+5.88+.04)/60,(7.5+5.88+.04)/60])      # the fifth log was drilled in 1991: known to forecasts from 1992 on

def rock_reaches_every_reader():
    """In a rerun the moved rock changes thickness, yield, floor and who is scored; the list of sites that lose their floor is counted."""
    def ground(e): a=np.arange(len(e))%3==0; return dict(s_mean=BASE.s_mean+.01*e[:,None],s_error=BASE.s_error,floor=np.where(e==0,BASE.floor,np.where(a,n,BASE.floor+1)),since=BASE.since)
    p=replace(BASE,ground=ground); b=X.disturb_bedrock(p,[2.],np.random.default_rng(1)); lost=np.arange(len(BASE.name))%3==0; assert (b.since[lost]==-1).all() and (b.floor[~lost]==BASE.floor[~lost]+1).all(); np.testing.assert_allclose(b.s_mean,BASE.s_mean+.02)
    f=X.forecasts(b,30,with_R4=False); assert not f["open"][lost].any() and f["open"][~lost].any(); r=X.rerun_leads(replace(p,rock_errors=np.array([2.])),"bedrock",[0],30)[0]; assert r["sites_unscored"]==lost.sum() and r["forecasts_without_yield"]==0 and {"sites_that_collapse","separate_events"}<=set(r)
    def dry(e): s=BASE.s_mean+0*e[:,None]; s[1::2]=np.where(e[1::2,None]==0,s[1::2],n); s[0,-7:]=np.where(e[0]==0,s[0,-7:],n); return dict(s_mean=s,s_error=BASE.s_error,floor=BASE.floor,since=BASE.since)
    r=X.rerun_leads(replace(BASE,ground=dry,rock_errors=np.array([2.])),"bedrock",[0],30)[0]; assert r["sites_unscored"]==len(BASE.name)//2 and r["forecasts_without_yield"]>100                 # a yield that is lost is counted like a floor that is lost
    for off in (dict(s_mean=BASE.s_mean+.1),dict(floor=BASE.floor+1),dict(since=BASE.since+1)):
        q=replace(BASE,ground=lambda e,off=off:{**dict(s_mean=BASE.s_mean,s_error=BASE.s_error,floor=BASE.floor,since=BASE.since),**off},rock_errors=np.array([0.]))
        for go in (lambda:X.stage_three(q,20),lambda:X.rerun_leads(q,"bedrock",[0],20)):
            try: go()
            except ValueError: pass
            else: raise AssertionError(f"ground and headline disagree: {list(off)}")
    whole_=dict(s_mean=BASE.s_mean,s_error=BASE.s_error,floor=BASE.floor,since=BASE.since)
    for g in ({},{k:v for k,v in whole_.items() if k!="since"},dict(whole_,bed=BASE.bed)):
        try: X.stage_three(replace(BASE,ground=lambda e,g=g:g),20)
        except ValueError as e: assert "are read" in str(e)
        else: raise AssertionError(f"ground that gives {list(g)} let in")
    try: X.disturb_bedrock(replace(BASE,ground=None),[2.],np.random.default_rng(1))
    except ValueError: pass
    else: raise AssertionError("rock disturbed without the logs")
    k=X.keep(replace(W.place(3,60))); assert k.ground(np.zeros(len(k.name)))["s_mean"].shape==k.s_mean.shape and np.array_equal(k.ground(np.zeros(len(k.name)))["floor"],k.floor)

def materials_of_the_table():
    """Codes of one line of the table share a draw; shares, value and gates are those of make_logs; what is drawn stays in its range and has the table's value as its mean."""
    from make_logs import layer, materials, soaked_yield
    assert M.CODE["snd"]==M.CODE["fcrssnd"]!=M.CODE["fsnd"] and "sh" not in M.CODE and len(M.ENTRIES)==28; g=np.random.default_rng(3); value=materials(); codes=list(value); pick=lambda k:[codes[i] for i in g.integers(0,len(codes),k)]; seen=set()
    for _ in range(300):
        rows=[]; other=[]; at=0.
        while at<60:
            c=pick(2); a=float(g.integers(20,81)); w=float(g.integers(2,20)); t=(",".join(c),f"{a:g},{100-a:g}"); k,s=M.shares_of(*t); k2,s2=layer(*t,value); assert abs(k-k2)<1e-12 and abs(s@M.VALUE-s2)<1e-12; rows.append((at,at+w,k,s,np.zeros(5))); other.append((at,at+w,k2,s2)); at+=w+(g.random()<.1)
        x=G.soaked_shares(rows,5.,55.); y=soaked_yield(other,5.,55.)[0]; seen.add(x is None); assert (x is None)==(not np.isfinite(y)) and (x is None or abs(x@M.VALUE-y)<1e-12 and abs(x.sum()-1)<1e-12)
    assert seen=={True,False} and G.soaked_shares([(0.,9.,1.,ONLY("c"),0)],0.,9.) is None; v=M.drawn(40000,X.stream); a,b=M.ENTRIES[:,1:].T; assert (v>=a[:,None]).all() and (v<=b[:,None]).all() and abs(v.mean(1)-M.VALUE).max()<.002; r=np.corrcoef(v); assert abs(r-np.eye(28)).max()<.03
    p=(M.VALUE-a)/(b-a); np.testing.assert_allclose(v.std(1),(b-a)*np.sqrt(p*(1-p)/7),rtol=.03); w=M.drawn(40000,X.stream,M.WIDE); np.testing.assert_allclose(w.std(1),(b-a)*np.sqrt(p*(1-p)/3),rtol=.03); t=M.drawn(40000,X.stream,together=M.TOGETHER)
    from scipy.stats import spearmanr
    for x in (w,t): assert (x>=a[:,None]).all() and (x<=b[:,None]).all() and abs(x.mean(1)-M.VALUE).max()<.003
    np.testing.assert_allclose(t.std(1),v.std(1),rtol=.03); r=spearmanr(t.T)[0][np.triu_indices(28,1)]; assert abs(r-6/np.pi*np.arcsin(M.TOGETHER/2)).max()<.03 and abs(spearmanr(w.T)[0][np.triu_indices(28,1)]).max()<.03
    kept=M.ENTRIES.copy(); M.ENTRIES[1]=M.ENTRIES[0]
    try: x=M.drawn(2000,X.stream); assert abs(np.corrcoef(x[0],x[1])[0,1])<.1                              # two lines that hold equal numbers are still two lines
    finally: M.ENTRIES[:]=kept

def one_value_everywhere():
    """In each draw a material yields the same at every site, in every year and every rerun; what the log leaves uncertain is the site's own."""
    B,N=4,3; h=np.zeros((B,N,28)); h[[0,1]]=ONLY("fsnd"); h[2]=ONLY("mg"); h[3]=(ONLY("fsnd")+ONLY("mg"))/2; p=small(np.full((B,N),50.),holds=h); p=replace(p,s_mean=h@M.VALUE,s_error=np.zeros((B,N))); z=np.random.default_rng(1).standard_normal((B,4000)); a,b=X.yields(p,0,z),X.yields(p,2,z); assert X.problems(p)==[]
    assert np.array_equal(a[0],a[1]) and np.array_equal(a,b) and abs(np.corrcoef(a[0],a[2])[0,1])<.05 and np.allclose(a[3],(a[0]+a[2])/2) and abs(a[0].std()-.18*np.sqrt(11/18*7/18/7))<.002
    c=X.yields(replace(p,s_error=np.full((B,N),.02)),0,z); assert .3<np.corrcoef(c[0],c[1])[0,1]<.9 and np.allclose(X.yields(replace(p,holds=None),0,z),(h@M.VALUE)[:,0,None])                                 # the site's own error beside the shared one
    for bad in (dict(holds=0*h),dict(s_mean=p.s_mean+n),dict(holds=h*1.1),dict(holds=-h),dict(holds=h[:,:,:-1]),dict(s_mean=p.s_mean+.01)): assert X.problems(replace(p,**bad))

def yields_held_in_their_interval():
    """Where every material has a value of its own that the table does not know, the 90% interval of a site's yield holds the truth about as often as it says; without the draw of the materials it does so far too seldom."""
    held=[]; without=[]
    for s in range(40):
        g=np.random.default_rng([s,50]); xy=g.uniform(0,150,(60,2)); S,h,read=W.ground_shares(s,xy,"off"); w=W.ground_shares(s,xy,"table"); e=float((w[0]-w[2]).std()); p=small(np.full((60,2),50.),holds=np.repeat(h[:,None],2,1)); p=replace(p,s_mean=np.repeat(read[:,None],2,1),s_error=np.full((60,2),e)); z=g.standard_normal((60,400))
        for out,q in ((held,p),(without,replace(p,holds=None))): lo,hi=np.percentile(X.yields(q,0,z),[5,95],1); out.append(((lo<=S)&(S<=hi)).mean())
    assert .84<np.mean(held)<.96 and np.mean(without)<np.mean(held)-.1,(np.mean(held),np.mean(without))

def another_table():
    """The rerun with other values for the materials moves the tracker's yields alike wherever the ground is alike, leaves outcomes and rivals, and gives nothing where no materials are known; the registered run asks for them."""
    raw=W.place(3,200,ground_of="off"); p=X.keep(raw); q=X.move_materials(p,X.stream("rerun","materials",0)); a,b=M.ENTRIES[:,1:].T; z=np.zeros((len(p.name),50)); S=X.yields(q,3,z); d=S[:,0]-p.s_mean[:,3]; assert (q.table>=a).all() and (q.table<=b).all() and np.allclose(d,p.holds[:,3]@(q.table-M.VALUE)) and abs(d).max()>.005 and (S==S[:,:1]).all() and X.yields(q,3,z+1)[0,0]>S[0,0] and X.yields(p,3,z).std(1).max()>.005          # one table in every draw; only the error of the site is left
    assert X.problems(q)==[] and X.problems(replace(q,table=q.table[:-1])) and X.problems(replace(q,holds=None)) and X.fingerprint(q,20)!=X.fingerprint(p,20)
    try: X.registered(q)
    except ValueError as e: assert "own table" in str(e)
    else: raise AssertionError("a rerun's table taken for the registered one")
    f,g=X.forecasts(p,30,with_R4=False),X.forecasts(q,30,with_R4=False)
    assert np.array_equal(f["flag"][1:3],g["flag"][1:3],equal_nan=True) and np.array_equal(f["y"],g["y"],equal_nan=True) and not np.array_equal(f["flag"][0],g["flag"][0],equal_nan=True); r=X.rerun_leads(p,"materials",[0,1],30); assert len(r)==2 and r[0]["leads"]!=r[1]["leads"] and X.rerun_leads(BASE,"materials",[0],30)==[] and X.rerun_leads(p,"materials",[1],30)[0]["leads"]==r[1]["leads"]
    asked=[]; kept=X.drawn; X.drawn=lambda d,s,weight=None,together=0.:(asked.append((weight,together)) if d==1 else None) or kept(d,s,weight,together)
    try: [X.rerun_leads(p,k,[0],30) for k in X.MATERIALS]
    finally: X.drawn=kept
    assert asked==[(None,0.),(M.WIDE,0.),(None,M.TOGETHER)] and set(X.MATERIALS)<=set(X.BESIDE)
    assert "materials" in X.BESIDE and X.about_reruns([dict(x) for x in r],"materials",2)["reruns"]==2
    try: X.stage_four(BASE,dict(draws=X.DRAWS,inputs="",counts={}))
    except ValueError as e: assert "materials" in str(e)
    else: raise AssertionError("yields without their materials taken")
    j=X.keep(replace(raw,floor=np.where(np.arange(200)%2,n,raw.floor),since=np.where(np.arange(200)%2,-1,raw.since))); assert len(j.holds)==len(j.name)<200 and X.problems(j)==[]

def settings_of_every_script():
    """A setting of any script the test runs through breaks the seal, in memory as well as on disk; the same content written in another order or byte order keeps it; and nothing runs as registered before it is registered."""
    import calibration as C, well_model as V, tempfile
    p=BASE; a=X.fingerprint(p,20)
    for m,name,other in ((C,"COVER",.99),(C,"WINDOW",3),(V,"TAU_GRID",V.TAU_GRID*1.1),(G,"LOGS_USED",4)):
        kept=getattr(m,name); setattr(m,name,other)
        try: assert X.fingerprint(p,20)!=a,name
        finally: setattr(m,name,kept)
    assert X.fingerprint(p,20)==a; x=replace(p,points={k:p.points[k] for k in reversed(p.points)},copies=p.copies[::-1],level=p.level.astype(">f8"),bed=np.asfortranarray(p.bed)); assert X.fingerprint(x,20)==a; y=p.level.copy(); y[0,0]=np.nextafter(y[0,0],0); assert X.fingerprint(replace(p,level=y),20)!=a
    assert X.fingerprint(replace(p,points=dict(p.points,share=p.points["share"]*1.0000001)),20)!=a; loaded=X.LOADED; X.LOADED=dict(loaded,**{"ground.py":"another"})
    try: X.recipe(); raise AssertionError("a script changed after loading was passed over")
    except ValueError: pass
    finally: X.LOADED=loaded
    h=np.tile(ONLY("snd"),(*p.s_mean.shape,1)); q=replace(p,holds=h,s_mean=h@M.VALUE,ground=None); kept=X.REGISTERED; X.REGISTERED=Path(tempfile.mkdtemp())/"recipe.json"
    def refusal():
        try: X.stage_four(q,dict(draws=X.DRAWS,inputs="",counts={}))
        except ValueError as e: return str(e)
    try:
        assert "registered" in refusal(); X.REGISTERED.write_text(json.dumps(dict(recipe="old"))); assert "registered" in refusal(); X.REGISTERED.write_text(json.dumps(dict(recipe=X.recipe()))); assert "stage 3" in refusal()                     # with the right recipe it goes on to the seal
    finally: X.REGISTERED=kept
    try: X.stage_four(replace(q,ground=lambda e:dict(s_mean=p.s_mean,s_error=p.s_error,floor=p.floor,since=p.since)),dict(draws=X.DRAWS,inputs="",counts={}))
    except ValueError as e: assert "made from" in str(e)

def same_ground_on_every_machine():
    """Yields from logs are the sums that plain steps give, to the last digit, so that the seal does not hang on the processor."""
    g=np.random.default_rng(3); E=len(M.ENTRIES); xy=g.uniform(0,40,(60,2)); at=np.repeat(np.arange(60),5); grade=np.eye(5)[4]; w=g.dirichlet(np.ones(E),(300,8)); L=G.Logs(xy[at],np.full(300,1980),np.full(300,80.),[[(10.*j,10.*(j+1),1.,w[i,j],grade) for j in range(8)] for i in range(300)],w.mean(1))
    for change in (0.,2.5):
        x=G.ground(xy,L,np.full(60,60.),np.arange(1990,1993),1.,.02,.05,[30.]*60,[1994]*60)(np.full(60,change)); plain=np.zeros(x["s_mean"].shape)
        for i in range(60):
            for t in range(3):
                a=0.
                for k in range(E): a=a+float(x["holds"][i,t,k])*float(M.VALUE[k])
                plain[i,t]=a
        assert np.array_equal(plain,x["s_mean"])
def ground_cannot_change_behind_the_seal():
    """What the ground was made from is copied: a log changed afterwards changes neither the yield nor the seal."""
    grade=np.eye(5)[4]; L=G.Logs(np.zeros((5,2)),np.full(5,1980),np.full(5,80.),[[(0.,79.,1.,ONLY("sdg"),grade),(79.,80.,1.,ONLY("c"),grade)] for _ in range(5)],np.tile(ONLY("ca"),(5,1))); thick=np.array([60.]); year=np.array([1979,1991,1992]); at=G.ground(np.zeros((1,2)),L,thick,year,1.,.02,.05,[30.],[1994]); a=at([0.])["s_error"].copy(); assert a.tolist()==[[.05,.02,.02]] and not getattr(W.place(3,20).ground,"mark","") and not getattr(X.keep(W.place(3,20)).ground,"mark","") and X.keep(replace(small([[60.]*3],1979),ground=at)).ground.mark!=at.mark
    L.layers[0][-1]=(79.,80.,1.,ONLY("sdg"),grade); L.year[:]=1999; thick[0]=20.; year[0]=2005; assert np.array_equal(at([0.])["s_error"],a) and G.ground(np.zeros((1,2)),L,np.array([60.]),np.arange(1990,1993),1.,.02,.05,[30.],[1994]).mark!=at.mark

def logs_until_five_are_usable():
    """The nearest five usable logs are found however many useless ones lie between; a useless log of the site's own gives way to its neighbours; each site has the coefficients of its own group."""
    grade=np.eye(5)[4]; good,bad=[(0.,80.,1.,ONLY("sdg"),grade)],[(79.,80.,1.,ONLY("sdg"),grade)]; make=lambda xy,rows,year=1980:G.Logs(np.array(xy,float),np.broadcast_to(year,len(rows)).copy(),np.full(len(rows),80.),rows,np.tile(ONLY("ca"),(len(rows),1))); go=lambda L,**k:G.ground(np.zeros((1,2)),L,np.array([60.]),np.arange(1990,1993),1.,.02,.05,[30.],[1994],**k)
    row=np.c_[np.linspace(.01,.9,60),np.zeros(60)]; assert np.allclose(go(make(row,[good]*4+[bad]*55+[good]))([0.])["s_mean"],.25) and np.allclose(go(make(row,[good]*4+[bad]*56))([0.])["s_mean"],.075)
    assert np.allclose(go(make(row+[3,0],[good]*60))([0.])["s_mean"],.075) and np.allclose(go(make(np.r_[row[:1],row[1:]+[3,0]],[good]*60))([0.])["s_mean"],.25) and np.allclose(go(make(np.r_[row[:1],row[1:]+[3,0]],[bad]+[good]*59))([0.])["s_mean"],.075)          # the nearest usable one must lie within reach, the others need not
    own=make([[0,0],[.6,0],[.7,0],[.8,0],[.9,0],[1.,0]],[bad]+[good]*5,[1980]+[1981]*5); a=go(own,curve=np.full(5,.01),individual=[True])([0.]); assert a["floor"][0]==10. and a["since"][0]==1994
    L=make(np.zeros((5,2)),[good]*5); two=G.ground(np.zeros((3,2)),L,np.full(3,60.),np.arange(1990,1993),1.,.02,.05,[30.]*3,[1994]*3,np.array([np.full(5,.01),np.full(5,.0025),np.full(5,n)]),[True,True,False])([0.]*3); assert two["floor"].tolist()==[10.,20.,30.]
    for c in (None,np.full((3,5),n),np.full(4,.01)):
        try: G.ground(np.zeros((3,2)),L,np.full(3,60.),np.arange(1990,1993),1.,.02,.05,[30.]*3,[1994]*3,c,[True,True,False])
        except ValueError: pass
        else: raise AssertionError("a floor of its own without coefficients")

def a_right_that_is_gone_was_there():
    """A copy that leaves out a right which an older copy has in force is not read for that block, though the right is no longer in force today."""
    T=15; yr=np.arange(T)+1990; p=small([[40-.2*i for i in range(16)]],first=1990); force=np.ones((2,T),bool); force[1]=False; a=np.tile(yr<1998,(2,1)); b=np.tile(yr<1999,(2,1)); b[1]=False
    p=replace(p,q=np.where(force,90.,n),force=force,points=dict(right=np.arange(2),xy=np.zeros((2,2)),share=np.ones((2,T))),copies=(X.Copy(1998,np.where(a,np.array([[90.],[10.]]),n),a.copy(),a),X.Copy(1999,np.where(b,150.,n),b.copy(),b)))
    assert X.forecasts(p,20,with_R4=False)["dated"].tolist()==[[True,False]]; full=replace(p.copies[1],covered=np.tile(yr<1999,(2,1))); assert X.forecasts(replace(p,copies=(p.copies[0],full)),20,with_R4=False)["dated"].tolist()==[[True,True]]          # a copy that says it was out of force is whole

def reruns_by_their_own_number():
    """A rerun is numbered by a whole number of the registered set; no half, no name that is not registered, none twice."""
    p=replace(BASE,rock_errors=np.array([-2.,1.,3.]))
    for kind,which in (("bedrock",[.5]),("bedrock",[True]),("bedrock",[-1]),("bedrock",[500]),("bedrock",[1,1]),("rock",[0]),("pumping lean",[1])):
        try: X.rerun_leads(p,kind,which,20)
        except ValueError: pass
        else: raise AssertionError(f"made: {kind} {which}")

def only_what_was_read_counts():
    """The share that could not be put back is taken over the reports that some forecast read in corrected form, each once."""
    f=F0; r=X.read_as_corrected(BASE,f); s,at=X.block_members(BASE.xy,BASE.points,BASE.radius); want=np.zeros(BASE.q.shape,bool)
    for i,j in np.argwhere(f["open"]&~f["dated"]):
        for a in at[s==i]:
            for t in range(f["years"][j]-BASE.first): want[BASE.points["right"][a],t]|=BASE.points["share"][a,t]>0
    assert np.array_equal(r,want&BASE.force) and r.any() and not r.all() and not X.read_as_corrected(BASE,dict(f,dated=f["open"])).any()
    row=X.rerun_leads(BASE,"pumping",[0],20)[0]; assert row["reports_read_as_corrected"]==r.sum()+row["reports_read_in_the_rerun_alone"] and 0<=row["not_put_back"]<=1; kept=X.disturb_reports
    def one_site_silenced(q,force,*a):                                     # the reports that no donor fits belong to a site whose windows the disturbance closes
        x,how=kept(q,force,*a); mine=np.zeros(len(q),bool); mine[BASE.points["right"][at[s==0]]]=True; x=x.copy(); x[mine]=n; return x,dict(how,cells=r&mine[:,None])
    X.disturb_reports=one_site_silenced
    try: row=X.rerun_leads(BASE,"pumping",[0],20)[0]; assert row["not_put_back_of_the_headline"]>0 and row["not_put_back"]>0 and row["not_put_back_of_the_rerun"]<row["not_put_back"]
    finally: X.disturb_reports=kept
    few,many=(X.forecasts(BASE,d,with_R4=False) for d in (2,60)); assert np.array_equal(few["open"],many["open"]) and np.array_equal(few["dated"],many["dated"])          # two draws tell which windows are open
    def none_put_back(q,force,*a): x,how=kept(q,force,*a); return x,dict(how,cells=~r&force)
    X.disturb_reports=none_put_back
    try: row=X.rerun_leads(BASE,"pumping",[0],20)[0]; assert row["not_put_back"]==0 and row["not_put_back_of_all"]>0
    finally: X.disturb_reports=kept

def a_hint_still_to_come():
    """A hint at a fall that no January shows yet hides in the third of its site. The figures from complete futures alone stand beside the check, and say so where there are too few."""
    def world(N,complete):
        h=50-np.array([.1,.2,.7,.8,1.5,1.6])[:,None]*np.arange(N)
        if complete: h[-1,12]=9
        p=futures(h); T=N-1; owner=np.repeat(np.arange(6),200); q=np.full((1200,T),100.); q[owner==4,5]=50; q[owner==5,5]=150; p=replace(p,q=q,force=np.ones(q.shape,bool),points=dict(right=np.arange(1200),xy=p.xy[owner],share=np.ones(q.shape))); there=np.zeros(q.shape,bool); there[:,5]=True; return p,dict(early=np.full(q.shape,100.),late=q,there=there)
    p,d=world(12,False); assert X.leans(d,X.matching(p,d)[1])[2]==0 and X.settled_futures(p,d)["lean"] is None; p,d=world(13,True); L=X.leans(d,X.matching(p,d)[1]); assert L[3]>.4 and L[2]<-.28 and X.settled_futures(p,d)["lean"][3]>.4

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
    fall=[60-6.*i for i in range(13)]; a,coming,_=X.ahead_of(futures([[30.]*13,sink(.5),[40-1.*i for i in range(13)],fall,sink(.1)])); assert a[3,2]>=3 and a[3,1]<3 and a[0,0]==0 and a[2,0]==2 and (a[:3,9:]==-1).all() and coming[0].tolist()==[False]*6+[True]*3+[False]*3         # reaches 10 or less at January 9, the seventh after report 2
    x=[30.]*13; x[5]=9.; x[4]=n; assert X.ahead_of(futures([x]+others))[0][0,0]==-1                 # known to reach the floor, but its fall not known: no kind
    x=[30.]*13; x[3]=n; a,c1,g1=X.ahead_of(futures([x]+others)); _,c0,g0=X.ahead_of(futures([[30.]*13]+others)); assert a[0,0]>=0 and g1[0,0] and not c1[0,0]; x[3]=30.; x[8]=n; _,c2,g2=X.ahead_of(futures([x]+others)); assert c2[0,6] and g2[0,6] and c2[0].sum()>(c2&~g2)[0].sum()>0 and g2[0].sum()>(c2&g2)[0].sum()>0; assert g1[0,0] and np.array_equal(c1[1:],c0[1:]) and not (g0&~c0).any()          # one of the six is missing: that is a gap and no January to come
    p=futures([[30.]*13]*2+others); far=replace(p,points=dict(p.points,xy=p.points["xy"]+[0,500.])); assert (X.ahead_of(far)[0]==-1).all()

def points_of_that_year():
    """A right with a point at each of two sites belongs half to each; a point drilled later changes nothing before; the order of the points does not matter."""
    p=futures([[30.-.1*i for i in range(13)],[30.-.5*i for i in range(13)],[30-.9*i for i in range(13)]]); T=12; xy=np.array([[0.,0],[40.,0],[20.,0]]); share=np.ones((3,T)); share[0,:6]=1; share[0,6:]=.5; share[1,:6]=0; share[1,6:]=.5
    q=replace(p,q=np.ones((2,T)),force=np.ones((2,T),bool),points=dict(right=np.array([0,0,1]),xy=xy,share=share)); W_=X.exposure(q,X.ahead_of(q)[0]); assert (W_[0][0,:6]==1).all() and W_[0][0,7]==W_[2][0,7]==.5 and (W_[1][1,:8]==1).all()
    o=[2,1,0]; r=replace(q,points=dict(right=q.points["right"][o],xy=xy[o],share=share[o])); V=X.exposure(r,X.ahead_of(r)[0]); assert all(np.array_equal(W_[c],V[c]) for c in W_)
    x,w=X.remove_leans(np.full((2,T),100.),q.points,X.ahead_of(q)[0],{0:0.,1:0.,2:np.log(2)},1); assert x[0,0]==100 and x[0,7]==75 and x[1,0]==100 and np.allclose((x[0,7]*w[:,7])[:2],[50,25]) and np.array_equal(w[:,0],share[:,0])          # half the report loses half of itself, and the block of the other half loses nothing

def leans_are_turned_round():
    """A hint is measured and turned round, in amounts and in zeros; honest corrections are left almost as they are; a farm's points, not its number of reports, carry the weight."""
    d=pair([[100.,100.,0.,50.]]*2,[[130.,100.,50.,50.]]*2); a=np.array([[2,0,2,0]]*2); K={c:(a==c)*1. for c in (0,2)}; L=X.leans(d,K); allof=np.log(330/250)
    np.testing.assert_allclose([L[2],L[0]],[np.log(180/100)-allof,np.log(150/150)-allof]); q=np.full((2,4),10.); own=dict(right=np.arange(2),share=np.ones((2,4))); np.testing.assert_allclose(X.remove_leans(q,own,a,L)[0][0],10*np.exp(-2*np.array([L[2],L[0]]*2)))
    after=lambda p,d,k,L,times=2:(lambda l,w:{c:float(np.log((np.where(X.paired(d)[p.points["right"]],l[p.points["right"]]*w,0)[k==c]).sum()/(np.where(X.paired(d)[p.points["right"]],d["early"][p.points["right"]]*p.points["share"],0)[k==c]).sum())) for c in L})(*X.remove_leans(np.nan_to_num(d["late"]),p.points,k,L,times))
    for hint,leak in (("fall",.7),("zeros",.3)):
        p=X.keep(W.place(4,400,whole_block=True,truth="unrelated",leak=leak,hint=hint,start=(55,200))); d=X.donors_from(p); k,K=X.matching(p,d); L=X.leans(d,K); assert L[2]-L[0]>.15,L; r=after(p,d,k,L); np.testing.assert_allclose(r[2]-r[0],L[0]-L[2],atol=1e-6)
        once=after(p,d,k,L,1); assert abs(once[2]-once[0])<1e-6                                                  # once takes the contrast away, twice turns it round
    p=X.keep(W.place(4,400,whole_block=True,wrong=(.3,.3),start=(55,200))); d=X.donors_from(p); K=X.matching(p,d)[1]; assert max(abs(v) for v in X.leans(d,K).values())<.05
    # Two rights, each with points at sites of two kinds: the contrast is turned round in what the blocks receive, and not only in the reports.
    q=dict(right=np.array([0,0,1,1]),share=np.array([[.55],[.45],[.45],[.55]])); k=np.array([[0],[1],[0],[1]]); d=pair([[100.],[100.]],[[150.],[50.]]); K={c:np.array([[q["share"][(q["right"]==r)&(k[:,0]==c),0].sum()] for r in (0,1)]) for c in (0,1)}; L=X.leans(d,K); x,w=X.remove_leans(d["late"],q,k,L); got=[(x[q["right"],0]*w[:,0])[k[:,0]==c].sum() for c in (0,1)]; np.testing.assert_allclose(got[0]/got[1],95/105)
    d=X.donors_from(p); assert X.matching(p,dict(d,there=d["there"]&(np.arange(len(p.q))<20)[:,None])) is None and X.rerun_leads(replace(p,copies=()),"pumping lean",[0],draws=20)==[]

def no_lean_without_evidence():
    """Reports without an early figure are no evidence, a total of zero gives no ratio, and units do not matter."""
    p=X.keep(W.place(4,400,whole_block=True,start=(55,200))); d=X.donors_from(p); m=X.matching(p,d); assert m is not None and X.matching(p,dict(d,early=np.full(p.q.shape,n))) is None
    K={0:np.array([[1.,0]]),1:np.array([[0,1.]])}; assert X.leans(pair([[0,1.]],[[1.,1]]),K) is None and X.leans(pair([[1.,1]],[[1.,0]]),K) is None
    e,l=[[3.,1,4]],[[4.,1,5]]; K={0:np.array([[1.,0,0]]),1:np.array([[0,1.,1]])}; a,b=(X.leans(pair(np.array(e)*u,np.array(l)*u),K) for u in (1,1000)); np.testing.assert_allclose(list(a.values()),list(b.values()))
    off=X.leans(pair([[3.,1,4,50]],[[4.,1,5,500]]),{c:np.c_[w,0.] for c,w in K.items()}); np.testing.assert_allclose(list(a.values()),list(off.values()))                              # rights near no site do not shift the rest
    t=X.about_leans(p,d,m[1]); assert all(v["reports"]>0 and v["share_of_the_largest_right"]<.1 for v in t.values())

def errors_do_not_cancel():
    """Two fresh years cannot stand for a whole history: a right's undone corrections change from stretch to stretch, and persist inside one where the donor's do."""
    g=np.random.default_rng(13); R,T=400,20; late=np.full((R,T),100.); early=late/np.exp(g.normal(0,.3,(R,1))); r=np.log(X.disturb_reports(late,np.ones((R,T),bool),pair(early,late,np.arange(T)>=T-2),g)[0]/100)
    np.testing.assert_allclose(r[:,0::2],r[:,1::2]); assert abs(np.corrcoef(r[:,0],r[:,2])[0,1])<.2 and abs(r.std()-.3)<.03 and r.mean(1).std()<.15

def bad_tables_are_refused():
    """A report below zero, half a year, a place without coordinates, points that do not add up, an error of zero: each stops the run in words."""
    p=W.place(3,20); q=p.q.copy(); q[0,0]=-1; s=p.since.astype(float); s[0]=1994.5; xy=p.xy.copy(); xy[0]=n; w=p.points["share"].copy(); w[0]=.5; e=np.full(p.level.shape,.1); e[0]=-.1; f=p.force.copy(); f[np.isfinite(p.q)&(p.q>0)]=False; assert X.problems(p)==[]
    for x in (dict(q=q),dict(since=s),dict(xy=xy),dict(points=dict(p.points,share=w)),dict(sigma=e),dict(sigma=0.),dict(force=f),dict(level=p.level[:,:-1]),dict(name=np.repeat("a",20)),dict(copies=(p.copies[0],p.copies[0])),dict(radius=0.),dict(s_error=-p.s_error),dict(s_error=np.where(np.arange(20)[:,None]==0,n,p.s_error)),dict(s_mean=0*p.s_mean),dict(points=dict(p.points,share=p.points["share"]*(p.points["right"]!=0)[:,None]),q=np.where(np.arange(len(p.q))[:,None]==0,n,p.q)),dict(points=dict(p.points,right=p.points["right"].astype(float))),dict(points=dict(right=np.zeros(0,int),xy=np.zeros((0,2)),share=np.zeros((0,p.q.shape[1]))),copies=())):
        k=replace(X.keep(p),**x) if "q" in x or "sigma" in x or "radius" in x or "points" in x else None
        for door in (X.keep,)+((lambda y:X.stage_three(k,10),lambda y:X.scored(k,{},(),10,None),lambda y:X.rerun_leads(k,"pumping",[0],10)) if k is not None else ()):
            try: door(replace(p,**x))
            except ValueError as e: assert str(e) and "could not" not in str(e)
            else: raise AssertionError(f"taken: {list(x)}")
    k=X.keep(p); f=k.floor.copy(); f[0]=-3.
    try: X.stage_three(replace(k,floor=f),10)
    except ValueError as e: assert "list" in str(e)
    else: raise AssertionError("a site that is not on the list was counted")

def old_reports_have_a_place():
    """A right that is gone today, with a report in a dated copy and no point, stops the run: no block could receive it. With its point kept it enters; without a report it is counted among those nobody can place."""
    p=W.place(3,20); T=p.q.shape[1]; gone=lambda a:np.r_[a,np.zeros((1,T),a.dtype)]; c=p.copies[0]; cover=gone(c.covered); cover[-1]=np.arange(T)+p.first<c.year; at=dict(right=np.r_[p.points["right"],len(p.q)],xy=np.r_[p.points["xy"],p.points["xy"][:1]],share=np.r_[p.points["share"],np.zeros((1,T))])
    def made(amount,placed,today=False):
        q=np.r_[c.q,np.full((1,T),n)]; q[-1,:5]=amount; w=at["share"].copy(); w[-1,:5]=placed; force=gone(p.force); force[-1,:5]=today; return replace(p,q=np.r_[p.q,np.full((1,T),n)],force=force,points=dict(at,share=w),copies=(X.Copy(c.year,q,np.r_[c.force,cover[-1:]],cover),))
    assert X.problems(made(10.,1.))==[] and any("without a point" in x for x in X.problems(made(10.,0.))) and X.problems(made(n,0.))==[]
    a,b=(X.keep(made(n,0.,today)).left_out["right_years_without_a_report_or_a_place"] for today in (False,True)); assert b==a+5
    old=lambda p:X.keep(p).left_out["the_same_in_a_dated_copy_alone"]; x=made(n,0.); k=X.Copy(c.year+1,x.copies[0].q,x.copies[0].force,x.copies[0].covered); years=int(x.copies[0].covered[-1].sum()); assert years>5 and old(x)==years and old(replace(x,copies=(x.copies[0],k)))==years and old(made(n,0.,True))==years-5 and old(made(n,1.))==years-5 and old(replace(p,copies=p.copies[:1]))==0          # each once, however many copies hold it, and none twice over

def repeats_link_the_first():
    """Two first collapses four years apart are joined only by a second collapse between them; the count of first ones alone is shown beside."""
    a=[20.]*3+[9.,9.]+[20.]*20; b=[20.]*7+[9.,9.]+[20.]*16; c=[9.,9.,20.,20.,20.,9.,9.]+[20.]*18                      # c starts below, so that its collapse in year 5 counts, near both
    p=small([a,b,c],1990,xy=[[0,0],[9,0],[4,0]]); f=X.collapses(p.level,p.floor); assert f==[(0,3),(1,7),(2,5)] and len(set(X.events(p,p.level,f)[0]))==1 and len(set(X.events(p,p.level,f[:2])[0]))==2
    c=[20.,9.,9.]+[20.]*2+[9.,9.]+[20.]*18; p=small([a,b,c],1990,xy=[[0,0],[9,0],[4,0]]); y=np.arange(1991,1998); made=np.zeros((3,7)); made[:,:]=0; d=dict(flag=made[None].repeat(5,0),y=made,moved=made,open=made==0,years=np.arange(1988,1995),h=p.level,dated=made>0,filled=made>0,lost=np.full((3,7),-1)); q=X.counts(p,d)
    assert q["collapses"]==4 and q["sites_that_collapse"]==3 and q["separate_events"]==1 and q["events_of_first_collapses_alone"]==2

CHECKS=(same_ground_on_every_machine,holes_are_not_thinned_out,rows_say_everything,a_result_is_known_by_its_mark,collapses_by_hand,first_entry,nothing_from_the_future,order_does_not_matter,known_floor_only,dated_copies,filled_in_years_enter_the_fit,why_forecasts_are_lost,events_by_hand,left_out_sites_link_nothing,repeats_link_the_first,counts_are_blind,requirement_by_steps,regions_by_hand,later_floor_is_no_reference,memory_by_a_slow_road,intervals_by_a_slow_road,each_comparison_has_its_own_squares,verdicts_in_order,whole_sets_alone,stages_apart,seal_holds_everything,seal_same_elsewhere,settings_of_every_script,ground_cannot_change_behind_the_seal,logs_until_five_are_usable,a_right_that_is_gone_was_there,reruns_by_their_own_number,only_what_was_read_counts,a_hint_still_to_come,corrections_doubled,nothing_later_sets_the_size,shared_year_kept_in_the_fallback,donors_are_what_the_copies_hold,nothing_disturbed_nothing_changed,higher_rock_thinner_water,rock_cuts_the_layers,rock_reaches_every_reader,materials_of_the_table,one_value_everywhere,yields_held_in_their_interval,another_table,old_years_are_corrected_too,error_of_each_january,renewal_held_in_its_interval,codes_to_errors,kinds_of_future,points_of_that_year,leans_are_turned_round,no_lean_without_evidence,errors_do_not_cancel,bad_tables_are_refused,old_reports_have_a_place)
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
SOURCE=Path(X.__file__).read_text(); CHANGED=[None]            # the changed script while an error is put in
def text(old,new):
    """The scoring script with one passage written as it once was, or as it should not be."""
    if SOURCE.count(old)!=1: raise SystemExit(f"the passage to change is there {SOURCE.count(old)} times: {old}")
    return SOURCE.replace(old,new)
# (what is wrong, functions put in or the changed source, the check that must fail)
ERRORS=(
    # the sixth review
    ("settings of other scripts left out of the seal",text("here=globals() if m.name==\"scoring.py\" else vars(importlib.import_module(m.stem));","if m.name!=\"scoring.py\": continue\n        here=globals();"),settings_of_every_script),
    ("tables marked in the order they came in",text("(sorted(v.items()) if isinstance(v,dict)","(v.items() if isinstance(v,dict)"),settings_of_every_script),
    ("numbers marked as the machine writes them",text('x=x.astype("<i8" if k in "iub" else "<f8"); x=np.where(x==x,x+0,np.nan) if k=="f" else x; ',""),settings_of_every_script),
    ("a script changed after loading passed over",text("if now!=LOADED: raise","if False: raise"),settings_of_every_script),
    ("scored as registered before registration",text("if not REGISTERED.exists() or json.loads(REGISTERED.read_text())[\"recipe\"]!=recipe(): raise","if False: raise"),settings_of_every_script),
    ("a lack of evidence believed",text('or c!=sealed["counts"]: raise','or (c!=sealed["counts"] and sealed["counts"]["forecasts"]): raise').replace('return verdict(p,f,c,','return verdict(p,f,sealed["counts"],'),stages_apart),
    ("a row that does not say what it could not put back",text("if r.get(w) is None: raise","if False: raise"),whole_sets_alone),
    ("an impossible share taken",text("share=lambda v:number(v) and 0<=v<=1","share=lambda v:number(v)"),rows_say_everything),
    ("half a rerun written down as a whole one",text("if not all(whole_number(n) and 0<=n<allowed[kind] for n in which)","if not all(0<=n<allowed[kind] for n in which)"),reruns_by_their_own_number),
    ("stage 3 without a look at the tables",text("ready(p); f=forecasts(p,draws,with_R4=False); return","f=forecasts(p,draws,with_R4=False); return"),bad_tables_are_refused),
    ("reruns without a look at the tables",text("ready(p); out=[]","out=[]"),bad_tables_are_refused),
    ("reports of rights without any point let in",text("    if not bad:\n        total=","    if len(r) and not bad:\n        total="),bad_tables_are_refused),
    ("a copy asked only for rights in force today",text("ever=np.any([p.force,*(x.force&x.covered for x in p.copies)],0)","ever=p.force"),a_right_that_is_gone_was_there),
    ("a changed report divided again by the old shares",text("return q*whole,part/whole[points[\"right\"]]","return q*whole,share"),leans_are_turned_round),
    ("ground that differs from the headline let in",text('if not ok: bad.append(f"the ground','if False: bad.append(f"the ground'),rock_reaches_every_reader),
    ("a yield that is lost not counted",text("(b.since<0)|(np.isfinite(p.s_mean).any(1)&~np.isfinite(b.s_mean).any(1))","b.since<0"),rock_reaches_every_reader),
    ("years without pumping left out of the usual amount",text("k=np.isfinite(a); n=k.sum(1); s=","k=a>0; n=k.sum(1); s="),nothing_later_sets_the_size),
    ("reports that nobody read counted",text("float((cells&k).sum()/max(k.sum(),1))","float(cells.sum()/max(p.force.sum(),1))"),only_what_was_read_counts),
    ("a missing January told as one to come",text("tail[near]&(kinds>=0),gap[near]&(kinds>=0)","(tail|gap)[near]&(kinds>=0),gap[near]&(kinds>=0)"),kinds_of_future),
    ("unfinished futures called complete",text("np.where(tail|gap,-1,kinds)","kinds"),a_hint_still_to_come),
    # the seventh review
    ("a rerun of no known kind passed over",text('if r.get("kind") not in {**EXPECTED,**BESIDE}: raise','if False: raise'),whole_sets_alone),
    ("an impossible age or count taken",text("if w in r and not ok(r[w]): raise","if False: raise"),whole_sets_alone),
    ("one table moved and the whole spread drawn round it again",text("return replace(p,table=drawn(1,lambda *a:g,weight,together)[:,0])","return replace(p,s_mean=p.s_mean+p.holds@(drawn(1,lambda *a:g,weight,together)[:,0]-VALUE))"),another_table),
    ("a rerun's table let into the registered test",text("if p.table is not None: raise","if False: raise"),another_table),
    ("all reruns of the materials by one prior",text("**MATERIALS[kind]",""),another_table),
    ("reports of windows that the disturbance closed left out of the count",text("read=first|now","read=now"),only_what_was_read_counts),
    ("a mark made for a ground without one",text('if getattr(p.ground,"mark",""): ground.mark=p.ground.mark+','ground.mark=getattr(p.ground,"mark","")+'),ground_cannot_change_behind_the_seal),
    ("a ground that leaves a figure out let in",text("if set(g)!=want: bad.append(","if False: bad.append("),rock_reaches_every_reader),
    ("an error of the yield below zero let in",text("(np.isfinite(e[k])&(e[k]>=0)).all()","True"),bad_tables_are_refused),
    ("a yield without its materials let in",text("(abs(total-1)<1e-6)[k].all()","True"),one_value_everywhere),
    ("materials without a yield let in",text("not (total>0)[~k].any()","True"),one_value_everywhere),
    ("an old report without a place let in",text("not (c.covered&c.force&(c.q>0)&~placed).any()","True"),old_reports_have_a_place),
    # one draw of each material
    ("each site draws the materials for itself",text("S=S+p.holds[:,c]@((drawn(z.shape[1],stream) if p.table is None else np.asarray(p.table,float)[:,None])-VALUE[:,None])","S=S+np.stack([p.holds[i,c]@(drawn(z.shape[1],lambda *a:stream(m,*a))-VALUE[:,None]) for i,m in enumerate(p.name)])"),one_value_everywhere),
    ("another value of a material each year",text("(drawn(z.shape[1],stream) if","(drawn(z.shape[1],lambda *a:stream(c,*a)) if"),one_value_everywhere),
    ("the table's values taken as certain",text("    if p.holds is not None: S=S+","    if False: S=S+"),yields_held_in_their_interval),
    ("shares of materials that contradict the yield let in",text("(abs(p.holds@VALUE-p.s_mean)[k]<1e-6).all()","True"),one_value_everywhere),
    ("materials of sites left out kept in the list",text('cut["holds"]=p.holds[k]',"pass"),another_table),
    ("the registered run without its materials",text("if p.holds is None: raise ValueError(","if False: raise ValueError("),another_table),
    # found by Claude on December 31, before the sixth review
    ("the bar of the go-ahead left out of the seal",text('and k!="LOADED"}','and k not in ("LOADED","MIN_EVENTS","SHARES")}'),seal_holds_everything),
    ("the table of required counts left out of the seal",text("settings(),hashlib.sha256(Path(NEED).read_bytes()).hexdigest(),","settings(),"),seal_holds_everything),
    ("the errors of the rock left out of the seal",text('if f.name in ("ground","left_out"): continue','if f.name in ("ground","left_out","rock_errors"): continue'),seal_holds_everything),
    ("only some of the scripts in the seal",text('wait=[here/n for n in start]','wait=[here/"scoring.py"]'),seal_holds_everything),
    ("the logs known only by one trial of the ground",text('d.update(getattr(p.ground,"mark","").encode())',"pass"),seal_holds_everything),
    ("fewer reruns taken on the caller's word",text('or resamples!=RESAMPLES or expected): raise','or resamples!=RESAMPLES): raise'),seal_holds_everything),
    ("a function let into the seal by its place in memory",text("if k.isupper() and not callable(v)","if k.isupper()"),seal_same_elsewhere),
    # the fifth review
    ("filled-in years kept out of the fit",text("f=fit(hh,full,","f=fit(hh,np.where(filled_in(use,t)[:,:c],np.nan,full),")+"\ndef filled_in(use,t): raw,full,_=use(t); return ~np.isfinite(raw)\n",filled_in_years_enter_the_fit),
    ("filled in although calibration forbids it",text("full=full if p.fill else raw; ",""),filled_in_years_enter_the_fit),
    ("a floor learned later read by R5",text("near=np.where(on_time[:,j],hh[:,-1],np.nan)","near=hh[:,-1]"),later_floor_is_no_reference),
    ("no other region taken as no warning",text("if x>=LEAST_OTHERS and y>0: out[i]=float(low[a].sum()/x>low[b].sum()/y)","if x>=LEAST_OTHERS: out[i]=float(y>0 and low[a].sum()/x>low[b].sum()/max(y,1))"),regions_by_hand),
    ("the six Januaries read one year early",text("six=slice(t+2,t+3+HORIZON)","six=slice(t+1,t+2+HORIZON)"),kinds_of_future),
    ("a fall that is not known taken as the slower half",text("out=np.where(reach&k,","out=np.where(reach,"),kinds_of_future),
    ("reports without an early figure counted as evidence",text('ok=paired(donors)&((donors["early"]>0)|(donors["late"]>0))','ok=donors["there"]&(donors["late"]>0)'),no_lean_without_evidence),
    ("a ratio made up where a total is zero",text("if not total or min(min(v) for v in total.values())<=0: return None","total={c:[max(x,1e-9) for x in v] for c,v in total.items()}"),no_lean_without_evidence),
    ("rights near no site let into the common ratio",text("whole=ratio(np.sum(list(total.values()),0))",'whole=ratio([np.where(ok,donors[k],0).sum() for k in ("early","late")])'),no_lean_without_evidence),
    ("each rerun draws numbers of its own",text('def forecasts(p,draws=DRAWS,corrected=None,with_R4=True,shares=None):','TURN=[0]\ndef forecasts(p,draws=DRAWS,corrected=None,with_R4=True,shares=None):\n    TURN[0]+=1; own=TURN[0]; return forecasts_(p,draws,corrected,with_R4,shares,lambda *a:stream(own,*a))\ndef forecasts_(p,draws,corrected,with_R4,shares,stream):'),nothing_disturbed_nothing_changed),
    ("one rerun enough for a verdict",text('if len(rows)<expected: return None,f"{len(rows)} of {expected} reruns at hand"',"if not rows: return None,''"),whole_sets_alone),
    ("a rerun counted twice",text('if len(set(at))<len(at): raise ValueError(f"{kind}: a rerun appears twice")',"pass"),whole_sets_alone),
    ("reports that could not be put back passed over",text("if worst>MOST_UNSUPPORTED:","if worst>1:"),whole_sets_alone),
    ("the caller's go-ahead believed",text('or c!=sealed["counts"]: raise','or {**c,"go_ahead":0}!={**sealed["counts"],"go_ahead":0}: raise').replace('return verdict(p,f,c,','return verdict(p,f,sealed["counts"],'),stages_apart),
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
    ("bad tables let in",text('    bad=problems(p)\n    if bad: raise ValueError("; ".join(bad))\n    k=','    k='),bad_tables_are_refused),
    ("the first collapses alone make the events",text("ruled,strict,largest=events(p,f[\"h\"],counted)","ruled,strict,largest=events(replace(p,range_miles=0.),f[\"h\"],counted)"),repeats_link_the_first),
    # the eighth review
    ("a hole judged over both sets together alone",text("for w in READ_BY if w in r]",'for w in ("not_put_back",) if w in r]'),holes_are_not_thinned_out),
    ("a hole judged in the headline and both together, not in the rerun",text("for w in READ_BY if w in r]",'for w in ("not_put_back","not_put_back_of_the_headline") if w in r]'),holes_are_not_thinned_out),
    ("a hole judged in each set and not in both together",text("for w in READ_BY if w in r]",'for w in tuple(READ_BY)[1:] if w in r]'),holes_are_not_thinned_out),
    ("the worst share beside the numbers of another rerun",text("a=max(mine,key=lambda a:a[w])","a=mine[0]"),holes_are_not_thinned_out),
    ("the shares of the headline and the rerun left out of a row",text("*READ_BY,*READ_BY.values(),",'"not_put_back",'),rows_say_everything),
    ("sets that do not fit one another",text("if MUST_HOLD[kind] is PUT_BACK and not agree(r): raise","if False: raise"),rows_say_everything),
    ("no or false taken for a share of nothing",text("and not isinstance(v,bool) and bool(np.isfinite(v))","and bool(np.isfinite(v))"),rows_say_everything),
    ("kinds of future without a word about them",text('"kinds_of_future":kinds_told','"kinds_of_future":lambda x:isinstance(x,dict)'),rows_say_everything),
    ("kinds of any name taken",text("return k in [list(range(m))","return True or k in [list(range(m))"),rows_say_everything),
    ("kinds refused once they come from a file",text("isinstance(x,dict) and groups(x) and all(isinstance(v,dict)","isinstance(x,dict) and groups(x) and all(whole_number(c) for c in x) and all(isinstance(v,dict)"),rows_say_everything),
    ("old right-years that nobody can place passed over",text("once|=c.covered&c.force&~np.isfinite(c.q)&~placed","pass"),old_reports_have_a_place),
    ("old right-years counted once for each copy",text("int((once&~now).sum())","int(sum((c.covered&c.force&~np.isfinite(c.q)&~placed&~now).sum() for c in p.copies))"),old_reports_have_a_place),
    ("a seal of stage 3 taken for a result",text('if not isinstance(result,dict) or result.get("stage")!=4 or result.get("verdict") not in VERDICTS or "mark" not in result: raise','if result is sealed: return result\n    if False: raise'),a_result_is_known_by_its_mark),
    ("a result altered on the way",text('if result["mark"]!=content_mark(result): raise','if False: raise'),a_result_is_known_by_its_mark),
    ("the result of another seal on the same inputs",text('or result.get("seal")!=seal_mark(sealed) ',''),a_result_is_known_by_its_mark),
    # earlier errors
    ("the lean passed over",{"remove_leans":lambda q,points,kinds,L,times=2:(q.copy(),points["share"])},leans_are_turned_round),("zeros left out of the lean",text('np.isfinite(donors["early"])&np.isfinite(donors["late"])','(donors["early"]>0)&(donors["late"]>0)'),leans_are_turned_round),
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
GROUND=Path(G.__file__).read_text()
def below(old,new):
    if GROUND.count(old)!=1: raise SystemExit(f"the passage to change is there {GROUND.count(old)} times: {old}")
    return GROUND.replace(old,new)
GROUND_ERRORS=(
    ("yields by a matrix product, whose last digit hangs on the processor",below("sum(holds[:,:,k]*v for k,v in enumerate(VALUE))","holds@VALUE"),same_ground_on_every_machine),
    ("logs that can be changed behind the seal",below("copy.deepcopy((np.asarray(xy,float),logs,np.asarray(thickness,float),shared,need_year,curve,individual))","(np.asarray(xy,float),logs,np.asarray(thickness,float),shared,need_year,curve,individual)"),ground_cannot_change_behind_the_seal),
    ("calendar years that can be changed behind the seal",below("years=np.array(years,int)","years=np.asarray(years)"),ground_cannot_change_behind_the_seal),
    ("only the nearest 40 logs looked at",below("for k in order[i]:\n","for k in order[i][:40]:\n"),logs_until_five_are_usable),
    ("a distant log taken as near",below("if not use and d[i,k]>far: break","if False: break"),logs_until_five_are_usable),
    ("a useless log of its own keeps the neighbours out",below("usable=[k for k in close if np.isfinite(read(k,0.))]","usable=list(close)"),logs_until_five_are_usable),
    ("the coefficients of the first group for all",below("logs.rock[k]-c,curve[i])","logs.rock[k]-c,curve[0])"),logs_until_five_are_usable))
def main():
    global F0
    warnings.simplefilter("ignore",RuntimeWarning)
    for c in CHECKS: c(); print("PASS",c.__name__,"-",c.__doc__.split("\n")[0],flush=True)
    good,whole=F0,dict(X.__dict__)
    for name,change,check in ERRORS:
        if isinstance(change,str): CHANGED[0]=change; exec(compile(change,X.__file__,"exec"),X.__dict__)
        else: X.__dict__.update(change)
        try:
            if name.startswith("outcomes"): F0=X.forecasts(BASE,60)
            check()
        except (AssertionError,IndexError,ValueError,KeyError,TypeError) as e: print("CAUGHT",name,"" if isinstance(e,AssertionError) else f"({type(e).__name__})",flush=True)
        else: raise SystemExit(f"NOT CAUGHT: {name}")
        finally: F0=good; CHANGED[0]=None; X.__dict__.clear(); X.__dict__.update(whole)
    below_=dict(G.__dict__)
    for name,change,check in GROUND_ERRORS:
        exec(compile(change,G.__file__,"exec"),G.__dict__)
        try: check()
        except (AssertionError,IndexError,ValueError,KeyError,TypeError) as e: print("CAUGHT",name,"" if isinstance(e,AssertionError) else f"({type(e).__name__})",flush=True)
        else: raise SystemExit(f"NOT CAUGHT: {name}")
        finally: G.__dict__.clear(); G.__dict__.update(below_)
    print(f"ALL {len(CHECKS)} CHECKS PASSED, ALL {len(ERRORS)+len(GROUND_ERRORS)} ERRORS CAUGHT")
if __name__=="__main__": main()
