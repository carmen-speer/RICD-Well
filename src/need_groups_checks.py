"""Checks of the floors for each group of need, on invented aquifers and made-up wells.
No real record is read. Each check is also run with a known error put in, and must fail then.
  python src/need_groups_checks.py
"""
import tempfile
from pathlib import Path
import numpy as np
import final_rules as R, measured_floor as F, well_model as M, well_worlds as W

TIMES=range(8,30,7); DRAWS=60

def case(arm,rep=900,need=None,**k):
    need=R.needs(arm,rep,W.BLOCKS) if need is None else need; fl=R.FLOORS[need]
    w=R.generate(arm,R.CENTRAL,rep,floors=fl); return w,w["h_obs"],R.rights(w,np.random.default_rng([1,rep]),12,.25).sum(1),need,fl

def scored(w,h,q,floors): return R.forecasts(w,h,q,q,(7,R.ARMS.index(w["arm"]),900),TIMES,DRAWS,floors=floors)

def same(a,b): return all(np.array_equal(x,y,equal_nan=True) for x,y in zip(a,b))

def one_floor():
    """The same floor written once, or once for each site, gives the same aquifers and forecasts."""
    for arm in ("A1","A14","A18"):
        a=R.generate(arm,R.CENTRAL,900); b=R.generate(arm,R.CENTRAL,900,floors=np.full(W.BLOCKS,30.))
        assert all(np.array_equal(a[k],b[k],equal_nan=True) for k in ("h","h_obs","Q","Q_obs"))
        assert same(scored(a,a["h_obs"],a["Q_obs"],30.),scored(b,b["h_obs"],b["Q_obs"],np.full(W.BLOCKS,30.)))

def group_alone():
    """Forecasts, rivals and outcomes of a mixed set equal those of each group under its one floor."""
    for arm in ("A1","A18"):
        w,h,q,need,fl=case(arm); got=scored(w,h,q,fl)
        for i in range(3):
            want=scored(w,h,q,float(R.FLOORS[i])); m=need==i
            for k,name in enumerate(("tracker","R7","R7L")): assert np.array_equal(got[0][k][m],want[0][k][m],equal_nan=True),name
            assert np.array_equal(got[1][m],want[1][m],equal_nan=True),"outcome"
        assert all(np.nansum(got[1][need==i])>0 for i in range(3))

def other_route():
    """The answers reached without handing over any group's floor. Water moved by the feet that bring
    a site's floor to 30 leaves the tracker, straight line and outcome as they were; water rescaled
    by the same ratio leaves the constant percentage as it was."""
    for arm in ("A1","A18"):
        w,h,q,need,fl=case(arm); a=scored(w,h,q,fl); moved=scored(w,h+(30-fl)[:,None],q,30.); scaled=scored(w,h*(30/fl)[:,None],q,30.)
        alike=lambda x,y:np.mean((x==y)|np.isnan(x)&np.isnan(y))
        for i in range(3):
            m=need==i
            for name,x,y in (("tracker",a[0][0],moved[0][0]),("R7L",a[0][2],moved[0][2]),("R7",a[0][1],scaled[0][1]),("outcome",a[1],moved[1])):
                assert alike(x[m],y[m])>=.99,(arm,name,i,alike(x[m],y[m]))

def failing_wells():
    """In A18 pumping falls off only below 1.2 times the site's own floor; in A14 gaps follow it too."""
    w,_,_,need,fl=case("A18"); low=w["h"][:,:-1]<1.2*fl[:,None]; cut=w["failure_factor"]<1
    assert np.array_equal(low,cut) and all(cut[need==i].any() for i in range(3))
    gone=[0,0]; seen=[0,0]
    for rep in range(900,904):
        w,h,_,need,fl=case("A14",rep); full=R.generate("A1",R.CENTRAL,rep); m=need==0
        here=np.isfinite(h[m]); between=(h[m]>fl[m][:,None])&(h[m]<=30); last=here[:,:-1]&~here[:,1:]
        gone[0]+=(last&between[:,:-1]).sum(); seen[0]+=between[:,:-1].sum()
        below=h[m]<=fl[m][:,None]; gone[1]+=(last&below[:,:-1]).sum(); seen[1]+=below[:,:-1].sum()
    assert gone[0]/seen[0]<.05 and gone[1]/seen[1]>.12,(gone,seen)

def needs_drawn():
    """Shares and illustrative floors of the three groups."""
    n=np.concatenate([R.needs("A1",r,200) for r in range(100)]); assert np.allclose(np.bincount(n)/len(n),R.SHARES,atol=.01)
    np.testing.assert_allclose(R.FLOORS,[20.785,30.,42.426],atol=.001)

def joined():
    """Counts of a tiny made-up set by hand: groups add up, and the largest can be left out."""
    C=np.zeros((4,3,4)); C[:,:,1]=1; C[:,:,3]=10; C[:,0,0]=[1,1,0,1]; C[2,1:,0]=1; C[3,1:,2]=5
    need=np.array([0,1,2,1]); r=R.by_need(C,np.array([1,1,1,0],bool),need)
    assert [r[k]["sites"] for k in r]==[1,2,1,3] and [r[k]["tracker"] for k in r]==[1.,1.,0.,1.]
    assert r["250 acres"]["R7"]==1. and r["125 acres"]["R7"]==-.25 and [r[k]["sites_that_collapse"] for k in r]==[1,1,1,2]

def chain():
    """One aquifer through the files and the joining, with the group kept beside each site."""
    with tempfile.TemporaryDirectory() as t:
        keep=R.TIMES; R.TIMES=TIMES
        try: d={k:v for a in (("A1",900),("A18",900)) for k,v in R.world_case(a).items()}
        finally: R.TIMES=keep
        np.savez_compressed(Path(t)/"final_00.npz",**d); out=R.join(t,2,20)
    for k in ("complete","final"):
        g=out["pooled"][k]["by_need"]; assert sum(g[f"{a} acres"]["forecasts"] for a in R.ACRES)==out["pooled"][k]["forecasts"]
    assert np.array_equal(d["A1|900|final|need"],R.needs("A1",900,W.BLOCKS))

def need_by_hand():
    """The need of seven made-up sites, among them gaps, resting years, a failing well and a block of two wells."""
    n=np.nan
    acres=[[125,100,60,60,60,60],[n,n,80,85,200,n],[0,0,60,n,125,250],[n]*6,[0,0,0,0,0,125],[60,n,n,n,n,250],[250,240,230,125,60,60]]
    wells=[[1]*6]*6+[[2]*6]
    need,fixed=F.first_need(acres,wells); np.testing.assert_array_equal(need,[125,200,125,n,n,60,125]); assert fixed.tolist()==[2,4,4,-1,-1,4,2]
    assert F.need_group([60,90,90.5,180,181,n,0,np.inf]).tolist()==[0,0,1,1,2,-1,-1,-1]
    np.testing.assert_allclose([F.standard(a) for a in F.GROUPS.values()],[283.2,590,1180])

def floors_recovered():
    """Ground whose yield grows with the square of the depth; the true floors are 34.6, 50 and 70.7 feet."""
    got=[]
    for s in range(30):
        g=np.random.default_rng([s,5]); n=4000; T=g.uniform(15,180,n); acres=g.choice([60,125,250],n,p=[.2,.5,.3])
        Y=np.minimum(590/50**2*np.exp(.35*g.standard_normal(n))*T**2,F.standard(acres)*np.exp(.15*g.standard_normal(n)+.15))
        got.append([F.floor(T,(Y>=F.standard(a)).astype(float),np.ones(n))[0] for a in F.GROUPS.values()])
    m=np.mean(got,0); assert (np.abs(m-[34.6,50,70.7])<[2,2,4]).all(),m
    print("     mean floors",np.round(m,1),"true 34.6, 50, 70.7")

def calculated():
    """The largest group's floor reached from the two smaller ones: by hand, and on made-up wells (true 70.7 feet)."""
    assert abs(F.scaled_floor(20,20*(125/60)**.5)-20*(250/60)**.5)<1e-9 and abs(F.scaled_floor(30,62.5)-125)<1e-9 and np.isnan(F.scaled_floor(50,40))
    got=[]; held=[]
    for s in range(30):
        g=np.random.default_rng([s,6]); n=3000; T=g.uniform(15,180,n); acres=g.choice([60,125,250],n,p=[.2,.65,.15])
        Y=np.minimum(590/50**2*np.exp(.35*g.standard_normal(n))*T**2,F.standard(acres)*np.exp(.15*g.standard_normal(n)+.15))
        c=F.calculated_floor(dict(T=T,gpm=Y,town=g.integers(0,300,n).astype(str).astype(object)),60); got.append(c["floor_feet"]); held.append(c["interval_feet"][0]<=70.7<=c["interval_feet"][1])
    print(f"     calculated floor {np.mean(got):.1f} feet, spread {np.std(got):.1f}; interval held the truth in {np.mean(held):.0%}"); assert abs(np.mean(got)-70.7)<4,np.mean(got)

CHECKS=(one_floor,group_alone,other_route,failing_wells,needs_drawn,joined,chain,need_by_hand,floors_recovered,calculated)

# ------------------------------------------------ known errors, one at a time
def swap(where,name,new): return where,name,new
def errors():
    trend,risk,out,track,gen,by=R.trend,R.risk_set,R.outcomes,R.tracker,R.generate,R.by_need
    first=F.first_need
    yield "R7 held to the floor of 125 acres",(R,"trend",lambda h,lin=False,floor=30.:trend(h,lin,floor if lin else 30.)),other_route
    yield "R7L held to the floor of 125 acres",(R,"trend",lambda h,lin=False,floor=30.:trend(h,lin,30. if lin else floor)),other_route
    yield "tracker held to the floor of 125 acres",(R,"tracker",lambda *a,floor=30.:track(*a)),other_route
    yield "outcome read at the floor of 125 acres",(R,"outcomes",lambda h,t,floor=30.:out(h,t)),other_route
    yield "who may be scored read at the floor of 125 acres",(R,"risk_set",lambda h,q,floor=30.:risk(h,q)),other_route
    yield "floors handed to the wrong sites",(R,"tracker",lambda *a,floor=30.:track(*a,floor=np.roll(floor,1) if np.ndim(floor) else floor)),other_route
    yield "wells failing at one common level",(R,"generate",lambda a,s,r,floors=30.:gen(a,s,r)),failing_wells
    yield "largest group left in",(R,"by_need",lambda C,h,n:by(C,h,np.minimum(n,1))),joined
    yield "need read again in later years",(F,"first_need",lambda a,w=1.:(np.array([x[np.isfinite(x)][-1] if np.isfinite(x).any() else np.nan for x in np.asarray(a,float)/np.asarray(w,float)]),first(a,w)[1])),need_by_hand
    yield "wells of a block not counted",(F,"first_need",lambda a,w=1.:first(a)),need_by_hand
    yield "calculated floor growing in step with the acres",(F,"scaled_floor",lambda s,m:2*m),calculated
    yield "one standard for every group",(F,"standard",lambda a:590.+0*np.asarray(a)),floors_recovered

def main():
    for c in CHECKS: c(); print("PASS",c.__name__,"-",(c.__doc__ or "").strip().split("\n")[0])
    for name,(where,what,new),check in errors():
        old=getattr(where,what); setattr(where,what,new)
        try: check()
        except AssertionError: print("CAUGHT",name)
        else: raise SystemExit(f"NOT CAUGHT: {name}")
        finally: setattr(where,what,old)
    print("ALL CHECKS PASSED, EVERY KNOWN ERROR CAUGHT")

if __name__=="__main__": main()
