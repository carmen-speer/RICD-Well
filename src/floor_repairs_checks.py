"""Checks of the repairs that the third and fourth reviews led to, on made-up records. No real record is read.
Each repair is also run with the old error put back, and the check must fail then.
  python src/floor_repairs_checks.py
"""
import csv, io, json, tempfile, warnings, zipfile
from pathlib import Path
import numpy as np
import calibration as C, final_rules as R, individual_floors as I, make_logs as L, measured_floor as F, site_floors as S, well_model as M
n=np.nan

def need_knows_no_future():
    """A need is fixed from what was known, says when, and later years cannot reach it."""
    late=[[60,n,n,n,n,200,200]]; need,at=F.first_need(late); assert (need[0],at[0])==(60,4)
    assert F.first_need([[60,100,120]],[[1,0,1]])[1][0]==-1                                     # a year without wells is no year, and the window is still open
    need,at=F.first_need([[60,100,120,80,50]],[[1,0,1,1,1]]); assert (need[0],at[0])==(120,3)
    assert F.first_need([[60,100,120,80,50]],[[1,1.5,1,1,1]])[0][0]==120 and np.isnan(F.first_need([[np.inf]*5])[0][0])
    g=np.random.default_rng(1); a=np.where(g.random((400,12))<.5,g.uniform(0,300,(400,12)),n); need,at=F.first_need(a)
    for t in range(12):                                                                        # the same past with another future gives the same answer
        b=a.copy(); b[:,t+1:]=np.where(g.random((400,11-t))<.5,999.,n); again,when=F.first_need(b); k=(at>=0)&(at<=t)
        assert np.array_equal(need[k],again[k]) and np.array_equal(at[k],when[k])
        short,_=F.first_need(a[:,:t+1]); assert np.array_equal(short[k],need[k]) and np.isnan(short[~k]).all()

def rock_without_gaps():
    """Rock is joined only where the layers meet, and an unclear log gives no rock top."""
    top=F.rock_top
    assert np.isnan(top([(10,20,True),(30,40,True)])) and np.isnan(top([(0,20,False),(30,40,True)])) and top([(0,30,False),(30,40,True)])==30
    assert top([(0,30,False),(30.8,40,True),(40.5,60,True)])==30.8 and np.isnan(top([(0,36,False),(30,40,True)]))
    assert top([(0,50,False),(50,60,True),(60,90,False),(90,95,True),(95,100,True),(95,100,True)])==90 and np.isnan(top([(40,30,True)]))

def feet_counted_once():
    """The same layer listed twice counts once, in the floors and in the ground's water; a log at odds with itself is left out."""
    gravel=np.array([0,0,0,0,1.]); clay=np.array([1,0,0,0,0.])
    assert I.soaked([(40,100,gravel)]*2,0,100) is None and abs(I.soaked([(10,100,gravel)]*2,0,100).sum()-100)<1e-9
    assert I.soaked([(0,100,gravel),(40,100,clay)],0,100) is None and I.soaked([(0,100,gravel)],50,50) is None
    np.testing.assert_allclose(I.soaked([(0,50,gravel),(50,100,clay)],0,100),[50,0,0,0,50])
    assert np.isnan(L.soaked_yield([(40,100,1.,.2)]*2,0,100)[0]) and abs(L.soaked_yield([(10,100,1.,.2)]*2,0,100)[0]-.2)<1e-12

def crossing_not_skipped():
    """A floor is not read above a stretch whose layers are unknown."""
    k=np.array([0,0,0,0,1/200]); gravel=np.array([0,0,0,0,1.])
    assert I.site_floor([(0,80,gravel)],80,k)==14.5 and np.isnan(I.site_floor([(0,60,gravel)],80,k))

def shares_and_depths_that_exist():
    """The fourth review's logs: shares that add up to twice a layer invent no ground, and no floor lies deeper than its log."""
    double=np.array([1,1,0,0,0.]); assert I.soaked([(4,10,double)],0,10) is None
    row=dict(LITHOLOGY_CODES="g,s",LITHOLOGY_PERCENTAGES="100,100",**{f"PERCENTAGE_CATEGORY_{c}":v for c,v in zip(range(1,6),(100,100,0,0,0))}); assert I.percentages(row).sum()==0
    f=I.site_floor([(0,1.8,np.array([0,0,0,0,1.]))],1.8,np.full(5,.26)); assert np.isnan(f)
    assert I.site_floor([(0,1.8,np.array([0,0,0,0,1.]))],1.8,np.full(5,1/1.8**2+1e-9))==1.8       # reached at the very end of the log
    # Known ground cannot lose worth with height, so a known height below the line rules out a crossing lower down.
    g=np.random.default_rng(8); z=np.cumsum(g.dirichlet(np.ones(5),200)*.5,0); C=.5*np.arange(1,201)*(z@np.sort(g.random(5))); assert (np.diff(C)>0).all()

def one_township():
    """Two hundred wells from one township give no supported floor, whatever their interval."""
    g=np.random.default_rng(2); T=g.uniform(10,150,200); d=dict(T=T,gpm=np.where(T>60,800.,100.),town=np.array(["1"]*200,object))
    r=F.fit(d,590.,100); why=" ".join(r["reasons_not_supported"]); assert r["interval_feet"][0]==r["interval_feet"][1] and "fewer than 30 townships" in why and "in 10 townships near the floor" in why
    d["town"]=g.integers(0,60,200).astype(str).astype(object); assert F.fit(d,590.,100)["supported"]
    assert F.scoring_floors(dict(d,gpm=np.full(200,10.)),50)=={g:None for g in F.GROUPS}

def fall_must_be_shown():
    """Where the ground never limits a well, a few weak wells over the thinnest aquifer do not make a floor."""
    for s in range(12):
        g=np.random.default_rng([s,9]); T=g.uniform(15,180,3000); d=dict(T=T,gpm=np.where(g.random(3000)<.6,800.,200.),town=g.integers(0,300,3000).astype(str).astype(object))
        assert not F.fit(d,590.,100)["supported"],s

def four_weak_townships():
    """The fourth review's world: four thin townships that all happen to have small pumps are four chances, not forty wells, and give no floor."""
    T=np.repeat([10.]*4+[20.]*26,10); d=dict(T=T,gpm=np.repeat([200.]*4+[800.]*13+[200.]*13,10),town=np.repeat(np.arange(30),10).astype(str).astype(object))
    r=F.fit(d,590.,200); assert r["townships_below_by_other_rounds"]==4 and not r["supported"]
    for s in range(3):                                         # where the ground does limit wells, the floor is still found
        g=np.random.default_rng([s,4]); T=g.uniform(15,180,3000); real=dict(T=T,gpm=np.where((g.random(3000)<.6)&(T>50*np.exp(.17*g.standard_normal(3000))),800.,200.),town=g.integers(0,300,3000).astype(str).astype(object)); assert F.fit(real,590.,100)["supported"]
    assert F.fit(dict(T=np.array([]),gpm=np.array([]),town=np.array([],object)),590.,10)["supported"] is False

def files():
    """Reports of one number that disagree, in their date too, plugging reports and reports without a real township or place, counted from files."""
    head="WELL_ID WELL_USE STATUS COMPLE_DATE STATIC_DEPTH EST_YIELD CASING_DIAM_1 NAD83_LONGITUDE NAD83_LATITUDE TOWNSHIP TWN_DIR RANGE RANGE_DIR".split(); W,D=io.StringIO(),io.StringIO(); w,l=csv.writer(W),csv.writer(D); w.writerow(head); l.writerow(["WELL_ID","TOP","BOTTOM","LOG"])
    row=lambda i,level=50,status="CONSTRUCTED",town=20,day="01-JAN-1980",lon=-100,way="S":w.writerow([i,"Irrigation",status,day,level,700,16,lon,38,town,way,30,"W"])
    row("A"); row("A"); row("B"); row("B",60); row("C",status="PLUGGED"); row("D",town=""); row("E"); row("F"); row("G"); row("G",day="01-JAN-1985"); row("H",town=20.5); row("I",way="Q"); row("J",lon="")
    for i in "ABCDEFGHIJ": l.writerow([i,0,120,"sand"]); l.writerow([i,130 if i=="F" else 120,200,"shale and clay" if i=="E" else "shale"])
    with tempfile.TemporaryDirectory() as t:
        for name,s in (("w",W),("l",D)):
            with zipfile.ZipFile(Path(t)/f"{name}.zip","w") as z: z.writestr(name+".txt",s.getvalue())
        d,c=F.read_wells(Path(t)/"w.zip",Path(t)/"l.zip")
    assert c["same_number_different_reports"]==2 and c["without_a_township"]==3 and c["without_a_place"]==1 and c["plugging_reports_with_figures"]==1 and c["rock_unclear_or_not_reached"]==1
    assert d["plugged"].tolist()==[False,True,False] and d["mixed"].tolist()==[False,False,True] and c["full_thickness_known"]==2 and (d["T"]==70).all()

def polygons_overlap():
    """Where two pieces of the boundary lie over each other, the ground is still inside."""
    sq=lambda a,b:np.array([[a,a],[b,a],[b,b],[a,b.real]],float); hole=[sq(0,4),sq(1,2)]
    assert F.inside(np.array([3.5,1.5,6]),np.array([3.5,1.5,6]),[hole,[sq(3,5)]]).tolist()==[True,False,False]

def hidden_logs_stay_hidden():
    """With every log within a tenth of a mile, nothing can be said about longer distances; without differences, nothing at all."""
    g=np.random.default_rng(3); xy=g.uniform(0,.07,(400,2)); v=.15+.04*g.standard_normal(400); t=g.integers(0,40,400)
    r=C.reach(dict(xy=xy,s=v,town=t)); assert r["farthest_distance_with_enough_tests"]==0
    same=C.reach(dict(xy=xy,s=np.full(400,.15),town=t)); assert same["evaluable"] is False and same["neighbours_help"] is None
    xy=g.uniform(0,60,(900,2)); a=(xy//6).astype(int); r=C.reach(dict(xy=xy,s=.15+.04*g.standard_normal(900),town=a[:,0]*100+a[:,1]))
    assert r["farthest_distance_with_enough_tests"]==20 and all(float(h)<=x[0]<=x[1] for h,x in r["true_distance_of_first_and_fifth_log"].items())

def error_at_the_distance():
    """The error stated is that of the distance chosen: on ground alike over a few miles it is larger than with no log hidden."""
    g=np.random.default_rng(4); from_=g.uniform(0,80,(900,2)); d=np.sqrt(((from_[:,None]-from_[None])**2).sum(-1)); z=np.linalg.cholesky(np.exp(-d/12)+1e-8*np.eye(900))@g.standard_normal(900); a=(from_//6).astype(int)
    r=C.reach(dict(xy=from_,s=.15+.04*z,town=a[:,0]*100+a[:,1])); at=str(r["distance_miles"]); R2=r["ratio_of_mean_squared_errors"][at][0]
    assert r["distance_miles"]>0 and abs(r["error_at_the_distance_chosen"]/r["error_of_regional_mean"]-R2**.5)<.03

def both_bad_and_groups():
    """Where yields have nothing to do with the ground, no method wins and the choice returns; each group is judged on its own."""
    for seed in (1,4):                                          # equal to the plain guess, and worse than it
        g=np.random.default_rng([5,seed]); N=900; T=g.gamma(3.,35.,N)+5; Z=g.dirichlet([1.]*5,N)*T[:,None]; town=g.integers(0,90,N).astype(str).astype(object)
        c=I.contest(Z,np.where(g.random(N)<.7,800.,100.),town,resamples=200); assert c["both_do_badly"] and not c["individual_floors_lead"]
    # Small wells answer to the ground alone, middle wells to thickness alone.
    k=np.array([0,.03,.15,.6,1.])/900; own=T*(Z@k)>=1; gpm=np.where(own,300.,100.); gpm=np.where((T>=100)&own,800.,gpm)
    every=dict(T=T,gpm=gpm,town=town); r=I.contests(Z,gpm,town,{"up to 90 acres":60.,"90 to 180 acres":100.,"above 180 acres":None},200,every); a,b=r["up to 90 acres"],r["90 to 180 acres"]
    assert a["individual_floors_lead"] and a["errors_shared"]!=b["errors_shared"] and r["above 180 acres"]["evaluable"] is False
    # The shared floor is learned from every well it rests on, not from the wells with layers alone.
    more=dict(T=np.r_[T,np.linspace(5,300,3000)],gpm=np.r_[gpm,np.where(np.linspace(5,300,3000)>=200,800.,100.)],town=np.r_[town,(np.arange(3000)%90).astype(str).astype(object)])
    alone,full=(I.contest(Z,gpm,town,590.,50,source=x) for x in (None,more)); assert full["shared_floor_feet"]>=150>alone["shared_floor_feet"]+20
    few=I.contest(Z[:60],gpm[:60],np.array(["1"]*30+["2"]*30,object),283.2,50); assert few["evaluable"] is False and not few["individual_floors_lead"]

def quarter_begins_at_an_observed_thickness():
    """The quarter with the greatest thickness begins at a thickness that was observed, whole ties kept together, for the floor and for its proof alike."""
    one=np.ones; q=F.thickest_quarter; assert q(np.array([1.,2,3,4]),one(4))==4 and q(np.array([1.,2,4,4]),one(4))==4 and q(np.array([1.,1,1,1,9]),one(5))==1 and q(np.array([1.,2,3,4]),np.array([1.,1,1,0]))==3
    # 3.5 feet lies above the interpolated quartile of 1 to 4, which is 3.25, and below the observed quarter, which begins at 4.
    seen=[]; keep=F.thickest_quarter
    def watch(T,w): seen.append(1); return keep(T,w)
    F.thickest_quarter=watch
    try: g=np.random.default_rng(2); F.the_fall(g.uniform(5,300,400),(g.random(400)<.5).astype(float),np.arange(400)%40)
    finally: F.thickest_quarter=keep
    assert len(seen)==2*F.ROUNDS          # once for each round's floor, once for its plateau

def contest_needs_its_wells():
    """A contest without the wells its shared floor rests on is refused, and a group named without a floor holds none."""
    Z=np.full((60,5),10.); g=np.full(60,800.); t=np.arange(60).astype(str).astype(object)
    try: I.contests(Z,g,t,{"up to 90 acres":60.},20)
    except ValueError: pass
    else: raise AssertionError("a contest without its wells was held")
    r=I.contests(Z,g,t,{k:None for k in F.GROUPS},20,dict(T=Z.sum(1),gpm=g,town=t)); assert all(v.get("reason")=="the group has no supported floor" for v in r.values())

def unknown_need_gets_no_floor():
    """Floors follow the site's number, and an unknown need gets none anywhere."""
    names=list(F.GROUPS); shared=dict(zip(names,(20.,30.,42.))); rec={"a":(60,1992),"b":(200,1994),"c":(n,-1),"d":(120,1991)}
    f,g,y,why=S.floors_of_sites(["b","c","d","a"],rec,shared); np.testing.assert_array_equal(f,[42,n,30,20]); assert g.tolist()==[2,-1,1,0] and y.tolist()==[1994,-1,1991,1992] and why[1]=="need not known"
    f,g,y,why=S.floors_of_sites(["a","d","b"],rec,dict(shared,**{names[2]:None}),{"a":(25.,1996)},(names[0],)); np.testing.assert_array_equal(f,[25,30,n]); assert y.tolist()==[1996,1991,-1] and why[2]
    for bad in (lambda:S.floors_of_sites(["a","a"],rec,shared),lambda:S.floors_of_sites(["a"],rec,dict(shared,**{names[0]:-1.})),lambda:R.floors_of([0,-1,2])):
        try: bad(); raise RuntimeError
        except ValueError: pass
        except RuntimeError: raise AssertionError("accepted")
    h=np.tile(np.linspace(60,40,20),(2,1)); fl=np.array([30.,n]); q=np.ones((2,19))
    assert np.isnan(M.trend(h,True,fl)["flag"][1]) and np.isnan(M.trend(h,False,fl)["flag"][1]) and np.isnan(M.outcomes(h,10,fl)[1]) and not M.risk_set(h,q,fl)[1].any()
    assert np.isfinite(M.trend(h,True,fl)["flag"][0]) and np.isnan(M.tracker(h,q,np.full((2,3),.15),np.ones((2,3)),floor=fl)["tracker"]["flag"][1])
    C4=np.ones((3,3,4)); assert R.by_need(C4,np.array([True]*3),np.array([0,-1,2]))["without the largest group"]["sites"]==1

def no_floor_by_a_side_door():
    """An individual floor in a group without a supported one is refused; dates are whole calendar years; nothing is forecast before both are known."""
    names=list(F.GROUPS); none={g:None for g in names}; f,_,y,why=S.floors_of_sites(["a"],{"a":(60,1992)},none,{"a":(10.,1994)},(names[0],)); assert np.isnan(f[0]) and y[0]==-1 and "not supported" in why[0]
    shared=dict(zip(names,(20.,30.,42.))); f,_,y,why=S.floors_of_sites(["a","b"],{"a":(60,n),"b":(60,1992)},shared,{"b":(25.,n)},(names[0],)); assert np.isnan(f).all() and why==["need not known","no floor of its own"]
    for bad in ({"a":(60,1992.5)},{"a":(60,4)}):                # half a year; a column of a table in place of a year
        try: S.floors_of_sites(["a"],bad,shared)
        except ValueError: continue
        raise AssertionError("accepted")
    try: S.floors_of_sites([" "],{},shared); raise RuntimeError
    except ValueError: pass
    except RuntimeError: raise AssertionError("a site without a number")
    assert S.may_be_forecast([1996,-1],[1995,1996,1997]).tolist()==[[False,True,True],[False]*3]

def calculated_needs_supported_floors():
    """No calculated floor where either smaller group has no floor to draw the curve from."""
    g=np.random.default_rng(7); N=2500; T=g.uniform(15,180,N); a=dict(T=T,gpm=np.where(T>30,300.,100.)+400*(g.random(N)<.05),town=g.integers(0,250,N).astype(str).astype(object))
    r=F.calculated_floor(a,60); assert r["floor_feet"] is None and "no supported floor" in r["reason"]

def five_logs_or_none():
    """The rule for neighbouring logs was tried with five; with fewer the regional mean stands."""
    few=dict(xy=np.zeros((4,2)),s=np.array([.1,.1,.2,.2])); v,own=C.site_yield(np.zeros((1,2)),few,3.); assert not own[0] and abs(v[0]-.15)<1e-12
    many=dict(xy=np.r_[np.zeros((5,2)),np.full((5,2),50.)],s=np.r_[np.full(5,.1),np.full(5,.2)]); v,own=C.site_yield(np.zeros((1,2)),many,3.); assert own[0] and abs(v[0]-.1)<1e-12

def bridge_year_warns_of_nothing():
    """The forward test: a dip expected in the bridge year alone is no warning for the five years after it."""
    R=np.array([[[10.,9,8,7,6,5]]]); book=M.ledger(R,np.full((1,1,5),1.),np.full((1,1,5),.5)); d=np.array([[[6.,-9,0,0,0,0]]])
    assert M.project(R,book,d,"margin")["flag"][0]==1 and M.project(R,book,d,"margin",1)["flag"][0]==0 and M.project(R,book,np.array([[[1.,1,1,1,1,1]]]),"margin",1)["flag"][0]==1
    assert M.trend(np.array([[40.,34,28,22,16]]),True,11.,6,1)["flag"][0]==1

def calculated_needs_values():
    """Where too many resamples have no value, no 95% interval is named."""
    old=F.fit; F.fit=lambda *a,**k:dict(supported=True)
    try: _needs_values()
    finally: F.fit=old
def _needs_values():
    g=np.random.default_rng(6); N=400; T=g.uniform(15,180,N); a=dict(T=T,gpm=np.where(T>60,1300.,np.where(T>58,300.,100.)),town=g.integers(0,40,N).astype(str).astype(object))
    r=F.calculated_floor(a,200); assert r["floor_feet"] is None or (r["resamples_without_a_value"]>.025 and r["interval_feet"] is None)

def six_years_ahead():
    """The forward test: six steps, five dated Januaries, and one more to confirm the last (levels by hand, floor 10)."""
    fall=np.array([[40.,34,28,22,16]]); assert M.trend(fall,True,-0.+4.)["flag"][0]==1
    h=np.array([[35.,33,31,29,27.]]); assert M.trend(h,True,15.5)["flag"][0]==0 and M.trend(h,True,15.5,6)["flag"][0]==1     # 25, 23, 21, 19, 17, then 15
    r=lambda *x:np.array([[20.]+list(x)]); f=lambda *x:tuple(float(z[0]) for z in M.forward_outcomes(r(*x),0,10.))
    assert f(20,20,20,20,20,9,9)==(1,0) and f(20,20,20,20,20,9,11)==(0,0)          # a dip in 2033 counts only if 2034 confirms it
    assert f(9,20,20,20,20,20,20)==(0,0) and np.isnan(f(9,9,9,9,9,9,9)[0]) and f(9,9,9,9,9,9,9)[1]==1     # an isolated dip in 2028; a collapse in 2028
    assert f(20,9,9,20,20,20,20)==(1,0) and np.isnan(f(20,20,20,20,20,9,n)[0]) and f(20,20,20,20,20,20,n)==(0,0)
    q=np.full((1,20),1.); H=np.linspace(110,30,21)[None]; a=[M.tracker(H,q,np.full((1,50),.15),np.full((1,50),.4),floor=fl,steps=k)["tracker"]["flag"][0] for fl,k in ((6.5,5),(6.5,6))]; assert a==[0,1]

CHECKS=(four_weak_townships,shares_and_depths_that_exist,no_floor_by_a_side_door,calculated_needs_supported_floors,five_logs_or_none,bridge_year_warns_of_nothing,six_years_ahead,need_knows_no_future,rock_without_gaps,feet_counted_once,crossing_not_skipped,one_township,fall_must_be_shown,files,polygons_overlap,hidden_logs_stay_hidden,error_at_the_distance,both_bad_and_groups,unknown_need_gets_no_floor,calculated_needs_values,quarter_begins_at_an_observed_thickness,contest_needs_its_wells)

# ------------------------------------------------ the old errors, one at a time
def old_need(a,w=1.):
    a=np.asarray(a,float); a=a/np.broadcast_to(np.asarray(w,float),a.shape); out=np.full(len(a),n); at=np.full(len(a),4)
    for i,x in enumerate(a):
        s=np.flatnonzero(np.isfinite(x))
        if len(s): y=x[s[0]:s[0]+5]; y=y[np.isfinite(y)&(y>0)][:3]; out[i]=y.max() if len(y) else n
    return out,at
def five_known(a,w=1.):
    need,at=F_need(a,w); b=np.asarray(a,float); return np.array([np.nanmax(np.r_[n,x[np.isfinite(x)][:5]]) if np.isfinite(x).any() else n for x in b]),at
def old_rock(layers):
    top=n
    for t,b,r in sorted(layers,key=lambda x:(x[1],x[0]),reverse=True):
        if not r: break
        top=t
    return top
def old_inside(lon,lat,polygons):
    out=np.zeros(len(lon),bool)
    for p in polygons:
        for ring in p: out^=F_inside(lon,lat,[[ring]])
    return out
def twice(layers,top,bottom): return [(max(t,top),min(b,bottom),np.atleast_1d(v)) for t,b,v in layers if min(b,bottom)>max(t,top)]
def old_floors(sites,record,shared,*a):
    f=np.array([n if v is None else v for v in shared.values()]); g=np.array([int(F.need_group(record[s][0])) for s in sites]); return f[g],g,np.array([record[s][1] for s in sites]),[None]*len(g)
def old_reach(logs):
    r=C_reach(logs); r["error_at_the_distance_chosen"]=r.get("error_with_no_log_hidden"); return r
def pooled(Z,gpm,town,supported,resamples=100,source=None): r=I.contest(Z,gpm,town,590.,resamples); return {g:dict(r) for g in F.GROUPS}
F_need,F_inside,C_reach,M_trend,M_project,I_contest,S_floors,I_site=F.first_need,F.inside,C.reach,M.trend,M.project,I.contest,S.floors_of_sites,I.site_floor
def same_wells(T,able,at,line=.5,seed=(0,)):
    H,P,_=F.floor(T,able,np.ones(len(T)),line); under=T<H; k=at.max()+1; w=np.random.default_rng(1).multinomial(k,np.full(k,1/k),300); a,b=np.bincount(at,under*able,k),np.bincount(at,under,k)
    low=(w@a)/(w@b); return bool(under.sum()>=20 and np.nanpercentile(low,97.5)<line*P),int(under.sum()),4
def side_door(sites,record,shared,individual=None,groups=()): return S_floors(sites,record,{g:(1. if g in groups else v) for g,v in shared.items()},individual,groups)
def past_the_log(layers,rock,k,step=.5):
    for h in np.arange(step,rock-min(t for t,_,_ in layers)+step/2,step):
        z=I.soaked(layers,rock-h,rock)
        if z is not None and h*(z@k)>=1: return float(h)
    return n
def any_logs(xy,logs,D): d=C.distances(xy,logs["xy"]); i=np.argsort(d,1)[:,:5]; return logs["s"][i].mean(1),np.ones(len(xy),bool)
def errors():
    yield "five steps for the forward test",(M,"trend",lambda h,lin=False,fl=30.,steps=5,window=0:M_trend(h,lin,fl,5)),six_years_ahead
    yield "a last dip counted without its confirming January",(M,"forward_outcomes",lambda h,l,fl:(np.where((h[:,l+2:l+7]<=fl).any(1),1.,0.),np.zeros(len(h),bool))),six_years_ahead
    yield "need read without a date",(F,"first_need",old_need),need_knows_no_future
    yield "five known years in place of five calendar years",(F,"first_need",five_known),need_knows_no_future
    yield "rock joined across a gap",(F,"rock_top",old_rock),rock_without_gaps
    yield "a layer listed twice counted twice (floors)",(I,"once",twice),feet_counted_once
    yield "a layer listed twice counted twice (water in the ground)",(L,"once",twice),feet_counted_once
    yield "one township enough for a floor",(F,"LEAST_TOWNS",0,"LEAST_NEAR_TOWNS",0),one_township
    yield "a fall taken from the few thinnest wells",(F,"the_fall",lambda *a:(True,0,0)),fall_must_be_shown
    yield "a floor confirmed by the wells it was chosen on",(F,"the_fall",same_wells),four_weak_townships
    yield "shares above the whole layer kept",(I,"MOST_SHARE",9.),shares_and_depths_that_exist
    yield "a floor deeper than its log",(I,"site_floor",past_the_log),shares_and_depths_that_exist
    yield "an individual floor in a group without one",(S,"floors_of_sites",side_door),no_floor_by_a_side_door
    yield "any number taken as a year",(S,"calendar",lambda y:-1 if y!=y else int(y)),no_floor_by_a_side_door
    yield "a floor calculated from unsupported ones",(F,"fit",lambda *a,**k:dict(supported=True)),calculated_needs_supported_floors
    yield "fewer than five logs averaged",(C,"site_yield",any_logs),five_logs_or_none
    yield "the bridge year counted as a warning",(M,"project",lambda R,b,d,mode="tracker",window=0:M_project(R,b,d,mode)),bridge_year_warns_of_nothing
    yield "the shared floor learned from wells with layers alone",(I,"contest",lambda *a,source=None,**k:I_contest(*a,**k)),both_bad_and_groups
    yield "a report without its township kept",(F,"town_name",lambda r:"|".join(str(r[k]) for k in ("TOWNSHIP","TWN_DIR"))),files
    yield "pieces of the boundary cancel",(F,"inside",old_inside),polygons_overlap
    yield "hidden logs used when too few are left",(C.np,"isfinite",None),hidden_logs_stay_hidden
    yield "error stated for the nearest log",(C,"reach",old_reach),error_at_the_distance
    yield "errors pooled over the groups of need",(I,"contests",pooled),both_bad_and_groups
    yield "the quarter of greatest thickness by an interpolated line",(F,"thickest_quarter",lambda T,w:np.quantile(T,.75)),quarter_begins_at_an_observed_thickness
    yield "a contest held without its wells",(I,"contests",lambda Z,g,t,s,r=100,source=None:{k:I_contest(Z,g,t,590.,r,source) for k in s}),contest_needs_its_wells
    yield "one township enough for a contest",(I,"LEAST_NEAR",0,"LEAST_NEAR_TOWNS",0),both_bad_and_groups
    yield "unknown need given the last group's floor",(S,"floors_of_sites",old_floors),unknown_need_gets_no_floor
    yield "unknown need used as an index",(R,"floors_of",lambda x:R.FLOORS[np.asarray(x)]),unknown_need_gets_no_floor
    yield "interval named whatever is missing",(F,"MOST_WITHOUT_VALUE",1.),calculated_needs_values

class Mask:
    """numpy as calibration.py sees it, with one answer changed: every visible-or-hidden log counts as visible."""
    def __init__(self): self.__dict__.update({k:getattr(np,k) for k in dir(np) if not k.startswith("__") and k!="isfinite"})
    def isfinite(self,x): return np.ones(np.shape(x),bool) if np.ndim(x)==2 and np.shape(x)[1]==C.LOGS_USED else np.isfinite(x)

def main():
    warnings.simplefilter("ignore",RuntimeWarning)
    for c in CHECKS: c(); print("PASS",c.__name__,"-",c.__doc__.strip().split("\n")[0])
    for name,change,check in errors():
        if change[0] is C.np: change=(C,"np",Mask())
        where,pairs=change[0],list(zip(change[1::2],change[2::2])); old=[(k,getattr(where,k)) for k,_ in pairs]
        for k,v in pairs: setattr(where,k,v)
        try: check()
        except (AssertionError,IndexError): print("CAUGHT",name)
        else: raise SystemExit(f"NOT CAUGHT: {name}")
        finally:
            for k,v in old: setattr(where,k,v)
    print("ALL CHECKS PASSED, EVERY OLD ERROR CAUGHT")

if __name__=="__main__": main()
