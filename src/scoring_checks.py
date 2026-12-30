"""Checks of scoring.py by hand and on made-up places, each also run with an error put in. Run: python src/scoring_checks.py"""
import warnings
from dataclasses import replace
import numpy as np, scoring as X, scoring_worlds as W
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
    f=X.forecasts(replace(BASE,level=lv,q=q,copies=tuple((y,np.where(np.arange(q.shape[1])>=c,x*7,x)) for y,x in BASE.copies)),60); np.testing.assert_array_equal(f["flag"][:,:,:j+1],F0["flag"][:,:,:j+1])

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
    """A copy counts for a forecast only if it had been made by then and holds the year before it."""
    T=BASE.q.shape[1]; bad=BASE.q*9; f=X.forecasts(replace(BASE,copies=((2015,np.where(np.arange(T)+BASE.first>=2015,n,bad)),)),60); g=X.forecasts(replace(BASE,copies=()),60); at=f["years"]==2015
    assert f["dated"].tolist()==at.tolist() and np.array_equal(f["flag"][:,:,~at],g["flag"][:,:,~at],equal_nan=True) and not np.array_equal(f["flag"][0][:,at],g["flag"][0][:,at],equal_nan=True)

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
    got,few,empty=X.interval(xy,40.,{"d":[A,C]},150); ends=[]; lost=[]
    for k,(e,m) in enumerate(((0,0),(20,0),(0,20),(20,20))):
        cell=[(int(np.floor((x-e)/40)),int(np.floor((z-m)/40))) for x,z in xy]; names=sorted(set(cell)); w=X.stream("squares",k).multinomial(len(names),np.full(len(names),1/len(names)),150); d=[]; bad=0
        for r in w:
            t=np.zeros((2,4))
            for i,c in enumerate(cell): t+=r[names.index(c)]*np.array([A[i],C[i]])
            if t[0,1]==0 or t[0,3]==0: d.append(0.); bad+=1
            else: d.append((t[0,0]/t[0,1]-t[0,2]/t[0,3])-(t[1,0]/t[1,1]-t[1,2]/t[1,3]))
        ends.append(np.percentile(d,[2.5,97.5])); lost.append(bad)
    np.testing.assert_allclose(got["d"],(min(e[0] for e in ends),max(e[1] for e in ends))); assert empty==max(lost)

def verdicts_in_order():
    """Counts first; then any check that fires; then what could not be evaluated. A tie with a rival fails."""
    B=100; g=np.random.default_rng(5); y=np.zeros((B,4)); y[:30,1]=1; good=y.copy(); worse=y.copy(); worse[:10]=0; p=small(np.full((B,11),20.),xy=g.uniform(0,200,(B,2))); f=lambda *x:dict(flag=np.stack([*x,worse]),y=y); go=dict(go_ahead=True); ok=[[.1,.1]]*9
    v=X.verdict(p,f(good,worse,worse,worse),dict(go_ahead=False)); assert v["verdict"]=="not enough evidence" and "tracker" not in v
    v=X.verdict(p,f(good,worse,worse,worse),go,ok,ok,200,ok); assert v["verdict"]=="incomplete" and v["not_evaluable"]==["R6"] and v["comparators"]["R7"]["wording"]=="outperformed" and v["tracker"]==1
    v=X.verdict(p,f(good,worse,good,worse),go,ok,ok,200,ok); assert v["verdict"]=="fail" and v["fired"]==["R7L"]
    v=X.verdict(p,f(good,worse,worse,worse),go,[[.1,-.1]]*9,ok,200,ok); assert v["fired"]==["pumping_corrections"]
    v=X.verdict(p,f(good,worse,worse,worse),go,ok,ok,200,[[.1,-.1]]*9); assert v["fired"]==["pumping_lean"]                      # both are required
    v=X.verdict(p,f(good,worse,worse,worse),go,ok,ok,200); assert v["verdict"]=="incomplete" and "pumping_lean" in v["not_evaluable"]
    v=X.verdict(p,f(good,worse,worse,np.full(y.shape,n)),go,ok,None,200,ok); assert v["verdict"]=="incomplete" and {"R5","bedrock"}<=set(v["not_evaluable"])
    assert X.rerun_check([[.1,.1],[n,.1],[.1,.1]])=="passed" and X.rerun_check([[.1,n],[.1,n],[.1,.1]])=="not evaluable" and X.rerun_check([[.1,0.]]*3)=="fired" and X.rerun_check([])=="not evaluable"

def corrections_doubled():
    """100 corrected to 110 goes back to 100, and doubled to 90.9; a change of state found in 10% of reports occurs in 10%, doubled in 19%; what never changes stays."""
    T=5; late=np.full((40,T),110.); early=np.full((40,T),100.); there=np.ones((40,T),bool); q=np.full((300,T),110.); force=np.ones(q.shape,bool); g=np.random.default_rng(6)
    np.testing.assert_allclose(X.disturb_reports(q,force,dict(early=early,late=late,there=there),g,2),110/1.21); np.testing.assert_allclose(X.disturb_reports(q,force,dict(early=early,late=late,there=there),g),100); np.testing.assert_array_equal(X.disturb_reports(q,force,dict(early=late,late=late,there=there),g),q)
    late=np.full((2000,T),50.); early=np.where(g.random(late.shape)<.10,n,late); q=np.full((4000,T),80.); out=X.disturb_reports(q,np.ones(q.shape,bool),dict(early=early,late=late,there=np.ones(late.shape,bool)),g,2); assert abs(np.isnan(out).mean()-.19)<.012 and np.nanmax(abs(out-80))<1e-9
    once=X.disturb_reports(q,np.ones(q.shape,bool),dict(early=early,late=late,there=np.ones(late.shape,bool)),g); assert abs(np.isnan(once).mean()-.10)<.012
    late=np.zeros((2,T)); early=np.full((2,T),30.); late[:,0]=early[:,0]=60.; q=np.zeros((1,T)); q[0,0]=120.; out=X.disturb_reports(q,np.ones(q.shape,bool),dict(early=early,late=late,there=np.ones((2,T),bool)),g); np.testing.assert_allclose(out,[[120.]+[60.]*4])      # a zero that had been 30 at a right half as large
    d=X.donors_from(BASE); k=np.isfinite(d["early"])&np.isfinite(d["late"]); assert not d["there"][:,np.arange(BASE.q.shape[1])+BASE.first>=2021].any() and (abs(d["early"]/d["late"]-1)[k]>1e-9).any()

def higher_rock_thinner_water():
    """Rock found 2 feet higher than the map makes the water 2 feet thinner, in every year and for every reader."""
    p=X.disturb_bedrock(BASE,[2.],np.random.default_rng(7)); d=(p.level-p.bed[:,None])-(BASE.level-BASE.bed[:,None]); np.testing.assert_allclose(d[np.isfinite(d)],-2); q=X.disturb_bedrock(BASE,[-9.,9.],np.random.default_rng(7),True); s=X.squares_of(BASE.xy,BASE.side)[0]; e=q.bed-BASE.bed
    assert all(len(set(np.round(e[s==k],6)))==1 for k in set(s)) and len(set(np.round(e,6)))==2

def old_years_are_corrected_too():
    """The dated copies show a correction only in the years they first saw fresh, yet every year of the record is disturbed at that rate."""
    d=X.donors_from(BASE); year=np.arange(BASE.q.shape[1])+BASE.first; assert set(year[d["fresh"]])=={2017,2020} and (d["age"][d["fresh"]]==1).all()
    first,late=(x[:,d["fresh"]] for x in (d["early"],d["late"])); k=np.isfinite(first)&np.isfinite(late)&(late>0); rate=(abs(first/np.where(k,late,1)-1)>1e-9)[k].mean()
    q=np.tile(BASE.q,(4,1)); out=X.disturb_reports(q,np.tile(BASE.force,(4,1)),d,np.random.default_rng(8)); k=np.isfinite(q)&(q>0)&np.isfinite(out); hit=[(abs(out[:,t]/q[:,t]-1)>1e-9)[k[:,t]].mean() for t in range(q.shape[1])]
    assert rate>.05 and abs(np.array(hit)-rate).max()<.06,(rate,hit)
    same=X.disturb_reports(np.full((50,6),80.),np.ones((50,6),bool),dict(early=np.tile([50.]*5+[40.],(30,1)),late=np.full((30,6),50.),there=np.ones((30,6),bool),fresh=np.arange(6)>=4),np.random.default_rng(3)); assert all(len(set(c))==1 for c in same.T) and set(same.ravel().round(6))<={80.,64.}     # an error shared by a whole year stays shared
    assert X.rerun_leads(replace(BASE,copies=BASE.copies[:1]),"pumping",[0],draws=20)==[]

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
    t={"A":.01,"B":.1,"C":1.}; np.testing.assert_array_equal(X.errors_of([["A","",None],["C"," B ","A"]],t),[[.01,1.,1.],[1.,.1,.01]])
    for c,tab in ((["Z"],t),(["A"],{"A":0.}),([""],{})):
        try: X.errors_of([c],tab)
        except ValueError: pass
        else: raise AssertionError("a bad table or code passed")
    p=X.keep(W.place(3,60,poor=(.2,1.5))); assert p.sigma.shape==p.level.shape; f=X.forecasts(p,40,with_R4=False); j=8; c=f["years"][j]-p.first; e=p.sigma.copy(); e[:,c+1:]*=20; g=X.forecasts(replace(p,sigma=e),40,with_R4=False)
    np.testing.assert_array_equal(f["flag"][:,:,:j+1],g["flag"][:,:,:j+1]); assert not np.array_equal(f["flag"],g["flag"],equal_nan=True)

def kinds_of_future():
    """The six Januaries after a report, by hand: reaching the floor, the thirds of the fall, and what is not known."""
    flat=[30.]*11; slow=[30-.5*i for i in range(11)]; mid=[40-1.*i for i in range(11)]; fall=[60-3.*i for i in range(11)]; dip=[30.]*7+[9.]+[30.]*3
    p=small([flat,slow,mid,fall,dip],xy=[[20*i,0] for i in range(5)]); p=replace(p,q=np.ones((6,10)),force=np.ones((6,10),bool),points=dict(right=np.arange(6),xy=np.array([[20.*i,0] for i in range(5)]+[[500.,0]]),share=np.ones((6,10)))); a=X.ahead_of(p)
    assert (a[0,:7]==0).all() and (a[2,:7]==2).all() and (a[3,:7]==2).all() and a[4,0]==0 and (a[4,1:7]>=3).all() and (a[5]==-1).all() and (a[:4,8:]==-1).all(),a     # January 7 is the sixth after report 1

def leans_are_turned_round():
    """A hint is measured and turned round, in amounts and in zeros; honest corrections are left almost as they are."""
    d=dict(early=np.array([[100.,100.,0.,50.]]*2),late=np.array([[130.,100.,50.,50.]]*2),there=np.ones((2,4),bool),fresh=np.ones(4,bool)); a=np.array([[2,0,2,0]]*2); L=X.leans(d,a); allof=np.log(330/250)
    np.testing.assert_allclose([L[2],L[0]],[np.log(180/100)-allof,np.log(150/150)-allof]); q=np.full((2,4),10.); np.testing.assert_allclose(X.remove_leans(q,a,L)[0],10*np.exp(-2*np.array([L[2],L[0]]*2)))
    for hint,leak in (("fall",.7),("zeros",.3)):
        p=X.keep(W.place(4,400,whole_block=True,truth="unrelated",leak=leak,hint=hint,start=(55,200))); d=X.donors_from(p); a=X.matching(p,d); L=X.leans(d,a); assert L[2]-L[0]>.15,L; r=X.leans(dict(d,late=X.remove_leans(d["late"],a,L)),a); np.testing.assert_allclose(r[2]-r[0],L[0]-L[2],atol=1e-6)
    p=X.keep(W.place(4,400,whole_block=True,wrong=(.3,.3),start=(55,200))); d=X.donors_from(p); a=X.matching(p,d); assert max(abs(v) for v in X.leans(d,a).values())<.05
    assert X.matching(p,dict(d,there=d["there"]&(np.arange(len(p.q))<20)[:,None])) is None and X.rerun_leads(replace(p,copies=p.copies[:1]),"pumping lean",[0],draws=20)==[]

def errors_do_not_cancel():
    """Two fresh years cannot stand for a whole history: a right's undone corrections change from stretch to stretch, and persist inside one where the donor's do."""
    g=np.random.default_rng(13); R,T=400,20; fresh=np.arange(T)>=T-2; late=np.full((R,T),100.); early=late/np.exp(g.normal(0,.3,(R,1))); d=dict(early=early,late=late,there=np.ones((R,T),bool),fresh=fresh); r=np.log(X.disturb_reports(late,np.ones((R,T),bool),d,g)/100)
    np.testing.assert_allclose(r[:,0::2],r[:,1::2]); assert abs(np.corrcoef(r[:,0],r[:,2])[0,1])<.2 and abs(r.std()-.3)<.03 and r.mean(1).std()<.15

CHECKS=(collapses_by_hand,first_entry,nothing_from_the_future,order_does_not_matter,known_floor_only,dated_copies,events_by_hand,left_out_sites_link_nothing,counts_are_blind,requirement_by_steps,regions_by_hand,memory_by_a_slow_road,intervals_by_a_slow_road,verdicts_in_order,corrections_doubled,higher_rock_thinner_water,old_years_are_corrected_too,error_of_each_january,renewal_held_in_its_interval,codes_to_errors,kinds_of_future,leans_are_turned_round,errors_do_not_cancel)
# ------------------------------------------------ errors put in, one at a time
O={k:getattr(X,k) for k in ("collapses","entered","fit","stream","may_be_forecast","keep","forecasts","events","counts","meets","region_warning","interval","rerun_check","disturb_reports","disturb_bedrock","on_course","squares_of","outcomes","smooth_away","donors_from","errors_of","ahead_of","verdict","leans","remove_leans","stretches")}
def every_dip(h,floor): return [(i,a) for i,(x,f) in enumerate(zip(h,floor)) for a in range(len(x)-1) if x[a]<=f and x[a+1]<=f]
def one_stream():
    g=np.random.default_rng(1); return lambda *a:g
def whole_record(p,*a,**k): c=O["forecasts"](replace(p,q=np.where(np.isfinite(p.q),np.nanmean(p.q,1,keepdims=True),p.q)),*a,**k); return c
def neighbours_everywhere(p,h,found): r=O["events"](replace(p,droughts=()),h,found); return r
def one_division(p,h,found): return O["events"](replace(p,division=np.zeros(len(p.name),int),droughts=p.droughts[:1]),h,found)
def flagged_only(p,f): return O["counts"](p,dict(f,flag=np.where(f["flag"]==1,1.,n)))
def one_grid(xy,side): return [O["squares_of"](xy,side)[0]]*4
def with_itself(h,floor,district):
    low=(h<=floor)&np.isfinite(h); return np.array([float(low[district==d].mean()>(low[district!=d].mean() if (district!=d).any() else 0)) for d in district])
def once_only(q,force,donors,g,times=1): r=np.nanmedian(donors["late"]/np.where(donors["early"]>0,donors["early"],n)); return q/r
def one_error(h,q,s,*a,**k): return O["fit"](h,q,np.full(np.shape(h),float(np.mean(s))) if np.ndim(s) else s,*a,**k)
def next_january(h,q,s,*a,**k): return O["fit"](h,q,np.c_[s[:,1:],s[:,-1:]] if np.ndim(s) else s,*a,**k)
def all_years_donate(p): d=O["donors_from"](p); return dict(d,fresh=np.ones(p.q.shape[1],bool))
def own_year_each(q,force,donors,g,times=1): k=np.flatnonzero(donors.get("fresh",np.ones(q.shape[1],bool))); m=g.choice(k,len(donors["late"])); a=np.arange(len(m)); return O["disturb_reports"](q,force,dict(donors,early=np.repeat(donors["early"][a,m][:,None],q.shape[1],1),late=np.repeat(donors["late"][a,m][:,None],q.shape[1],1)),g)
def without_second_check(*a,**k):
    v=O["verdict"](*a,**k)
    if "checks" in v and v["fired"]==["pumping_lean"]: v=dict(v,fired=[],verdict="pass")
    return v
ERRORS=(("the lean passed over",{"remove_leans":lambda q,a,L,times=2:q.copy()},leans_are_turned_round),("zeros left out of the lean",{"leans":lambda d,a:O["leans"](dict(d,there=d["there"]&(d["early"]>0)&(d["late"]>0)),a)},leans_are_turned_round),("one short history for all years",{"stretches":lambda f:np.zeros(len(f),int)},errors_do_not_cancel),("corrections doubled where once decides",{"disturb_reports":lambda q,f,d,g,times=1:O["disturb_reports"](q,f,d,g,2)},corrections_doubled),("the second check left out of the verdict",{"verdict":without_second_check},verdicts_in_order),("the floor passed over in the kind of future",{"ahead_of":lambda p:np.minimum(O["ahead_of"](p),2)},kinds_of_future),
    ("old years taken as never corrected",{"donors_from":all_years_donate},old_years_are_corrected_too),("each right given a year of its own",{"disturb_reports":own_year_each},old_years_are_corrected_too),("one measurement error for all levels, against the plain calculation",{"fit":one_error},error_of_each_january),
    ("one measurement error for all levels, against the truth",{"fit":one_error},renewal_held_in_its_interval),("the error of the wrong January",{"fit":next_january},error_of_each_january),("no code taken as the smallest error",{"errors_of":lambda c,t:np.where([[x is None or not str(x).strip() for x in r] for r in c],min(t.values(),default=1),O["errors_of"](c,t))},codes_to_errors),
    ("every year below the floor a new collapse",{"collapses":every_dip},collapses_by_hand),("nine Januaries asked, wherever they lie",{"entered":lambda h,q:np.cumsum(np.isfinite(h),1)>=9},first_entry),
    ("pumping of the whole record read at every forecast",{"forecasts":whole_record},nothing_from_the_future),("one random stream used in turn",{"stream":one_stream()},order_does_not_matter),
    ("the date of the floor passed over",{"may_be_forecast":lambda s,y:np.ones((len(s),len(y)),bool)},known_floor_only),("a site without a floor given another one",{"keep":lambda p:replace(p,floor=np.where(np.isfinite(p.floor),p.floor,10.))},left_out_sites_link_nothing),
    ("droughts passed over in the count of events",{"events":neighbours_everywhere},events_by_hand),("one drought for every division",{"events":one_division},events_by_hand),("a course that cannot be read taken as a decline",{"on_course":lambda *a:O["on_course"](*a) is not False},events_by_hand),
    ("counts that read the warnings",{"counts":flagged_only},counts_are_blind),("a share below 5% read as 5%",{"meets":lambda need,s,h,e,lo,hi:O["meets"](need,s,h,e,max(lo,.05),max(hi,.05))},requirement_by_steps),("unknown statuses passed over",{"meets":lambda need,s,h,e,lo,hi:O["meets"](need,s,h,e,lo,lo)},requirement_by_steps),
    ("a site judged by itself in R5",{"region_warning":with_itself},regions_by_hand),("R4 without taking the trend away",{"smooth_away":lambda x:x},memory_by_a_slow_road),("one grid in place of four",{"squares_of":one_grid},intervals_by_a_slow_road),("a rerun without a value left out",{"rerun_check":lambda x:"passed" if len(x) and (np.nanmedian(np.asarray(x,float),0)>0).all() else "fired" if len(x) else "not evaluable"},verdicts_in_order),
    ("corrections taken once",{"disturb_reports":once_only},corrections_doubled),("the error of the rock with the wrong sign",{"disturb_bedrock":lambda p,e,g,b=False:O["disturb_bedrock"](p,-np.asarray(e),g,b)},higher_rock_thinner_water),
    ("outcomes one year late",{"outcomes":lambda h,t,f:O["outcomes"](np.c_[h[:,1:],h[:,-1:]],t,f)},collapses_by_hand))
def main():
    global F0
    warnings.simplefilter("ignore",RuntimeWarning)
    for c in CHECKS: c(); print("PASS",c.__name__,"-",c.__doc__.split("\n")[0],flush=True)
    good=F0
    for name,change,check in ERRORS:
        for k,v in change.items(): setattr(X,k,v)
        try:
            if "outcomes" in change: F0=X.forecasts(BASE,60)
            check()
        except (AssertionError,IndexError,ValueError): print("CAUGHT",name,flush=True)
        else: raise SystemExit(f"NOT CAUGHT: {name}")
        finally:
            F0=good
            for k in change: setattr(X,k,O[k])
    print("ALL CHECKS PASSED, EVERY ERROR CAUGHT")
if __name__=="__main__": main()
