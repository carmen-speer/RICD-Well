"""Checks of the repairs that the third review led to, on made-up records. No real record is read.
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

def one_township():
    """Two hundred wells from one township give no supported floor, whatever their interval."""
    g=np.random.default_rng(2); T=g.uniform(10,150,200); d=dict(T=T,gpm=np.where(T>60,800.,100.),town=np.array(["1"]*200,object))
    r=F.fit(d,590.,100); assert r["interval_feet"][0]==r["interval_feet"][1] and not r["supported"]
    d["town"]=g.integers(0,60,200).astype(str).astype(object); assert F.fit(d,590.,100)["supported"]
    assert F.scoring_floors(dict(d,gpm=np.full(200,10.)),50)=={g:None for g in F.GROUPS}

def fall_must_be_shown():
    """Where the ground never limits a well, a few weak wells over the thinnest aquifer do not make a floor."""
    for s in range(12):
        g=np.random.default_rng([s,9]); T=g.uniform(15,180,3000); d=dict(T=T,gpm=np.where(g.random(3000)<.6,800.,200.),town=g.integers(0,300,3000).astype(str).astype(object))
        assert not F.fit(d,590.,100)["supported"],s

def files():
    """Reports of one number that disagree, plugging reports and reports without a township, counted from files."""
    head="WELL_ID WELL_USE STATUS COMPLE_DATE STATIC_DEPTH EST_YIELD CASING_DIAM_1 NAD83_LONGITUDE NAD83_LATITUDE TOWNSHIP TWN_DIR RANGE RANGE_DIR".split(); W,D=io.StringIO(),io.StringIO(); w,l=csv.writer(W),csv.writer(D); w.writerow(head); l.writerow(["WELL_ID","TOP","BOTTOM","LOG"])
    row=lambda i,level=50,status="CONSTRUCTED",town=20:w.writerow([i,"Irrigation",status,"01-JAN-1980",level,700,16,-100,38,town,"S",30,"W"])
    row("A"); row("A"); row("B"); row("B",60); row("C",status="PLUGGED"); row("D",town=""); row("E"); row("F")
    for i in "ABCDEF": l.writerow([i,0,120,"sand"]); l.writerow([i,130 if i=="F" else 120,200,"shale and clay" if i=="E" else "shale"])
    with tempfile.TemporaryDirectory() as t:
        for name,s in (("w",W),("l",D)):
            with zipfile.ZipFile(Path(t)/f"{name}.zip","w") as z: z.writestr(name+".txt",s.getvalue())
        d,c=F.read_wells(Path(t)/"w.zip",Path(t)/"l.zip")
    assert c["same_number_different_reports"]==1 and c["without_a_township"]==1 and c["plugging_reports_with_figures"]==1 and c["rock_unclear_or_not_reached"]==1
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
    r=I.contests(Z,gpm,town,("up to 90 acres","90 to 180 acres"),200); a,b=r["up to 90 acres"],r["90 to 180 acres"]
    assert a["individual_floors_lead"] and a["errors_shared"]!=b["errors_shared"] and r["above 180 acres"]["evaluable"] is False
    few=I.contest(Z[:60],gpm[:60],np.array(["1"]*30+["2"]*30,object),283.2,50); assert few["evaluable"] is False and not few["individual_floors_lead"]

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

def calculated_needs_values():
    """Where too many resamples have no value, no 95% interval is named."""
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

CHECKS=(six_years_ahead,need_knows_no_future,rock_without_gaps,feet_counted_once,crossing_not_skipped,one_township,fall_must_be_shown,files,polygons_overlap,hidden_logs_stay_hidden,error_at_the_distance,both_bad_and_groups,unknown_need_gets_no_floor,calculated_needs_values)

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
def pooled(Z,gpm,town,supported,resamples=100): r=I.contest(Z,gpm,town,590.,resamples); return {g:dict(r) for g in F.GROUPS}
F_need,F_inside,C_reach,M_trend=F.first_need,F.inside,C.reach,M.trend
def errors():
    yield "five steps for the forward test",(M,"trend",lambda h,lin=False,fl=30.,steps=5:M_trend(h,lin,fl,5)),six_years_ahead
    yield "a last dip counted without its confirming January",(M,"forward_outcomes",lambda h,l,fl:(np.where((h[:,l+2:l+7]<=fl).any(1),1.,0.),np.zeros(len(h),bool))),six_years_ahead
    yield "need read without a date",(F,"first_need",old_need),need_knows_no_future
    yield "five known years in place of five calendar years",(F,"first_need",five_known),need_knows_no_future
    yield "rock joined across a gap",(F,"rock_top",old_rock),rock_without_gaps
    yield "a layer listed twice counted twice (floors)",(I,"once",twice),feet_counted_once
    yield "a layer listed twice counted twice (water in the ground)",(L,"once",twice),feet_counted_once
    yield "one township enough for a floor",(F,"LEAST_TOWNS",0,"LEAST_NEAR_TOWNS",0),one_township
    yield "a fall taken from the few thinnest wells",(F,"LEAST_NEAR",0,"LEAST_NEAR_TOWNS",0),fall_must_be_shown
    yield "a report without its township kept",(F,"town_name",lambda r:"|".join(r[k] for k in ("TOWNSHIP","TWN_DIR"))),files
    yield "pieces of the boundary cancel",(F,"inside",old_inside),polygons_overlap
    yield "hidden logs used when too few are left",(C.np,"isfinite",None),hidden_logs_stay_hidden
    yield "error stated for the nearest log",(C,"reach",old_reach),error_at_the_distance
    yield "errors pooled over the groups of need",(I,"contests",pooled),both_bad_and_groups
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
