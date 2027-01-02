"""Checks of climate.py by hand and on made-up places, each also run with an error put in. Run: python src/climate_checks.py (under a minute)"""
import warnings
from dataclasses import replace
from pathlib import Path
import numpy as np, climate as C, scoring as X, scoring_worlds as W
from well_model import TAU_GRID, fit as plain
n=np.nan; RAIN=W.weather(3); P=X.keep(W.place(3,60,rain=RAIN)); DRAWS=30
def draws(g,B,K): return g.random((B,K)),g.standard_normal((B,2,K))

def without_rain_the_headline():
    """With no rain in the record the fit is the headline's own, draw for draw, for one error and for an error each January."""
    g=np.random.default_rng(1); q=.3+.05*g.standard_normal((5,20)); S=.15+.01*g.standard_normal((5,80)); h=60+np.c_[np.zeros(5),np.cumsum((.15-q)/.15+.3*g.standard_normal((5,20)),1)]; h[1,7]=n; q[2,[3,4]]=n; u,z=draws(g,5,80)
    for e in (.1,np.where(g.random(h.shape)<.2,1.,.1)): a,b=C.fit(h,q,np.zeros(q.shape),e,S,u,z); np.testing.assert_allclose(a,plain(h,q,e,(u,z[:,0]),draws=80,minimum=8,s_draws=S)["a"],atol=1e-9)
    a,_=C.fit(h[:,:8],q[:,:7],np.zeros((5,7)),.1,S,u,z); assert np.isnan(a).all()

def rain_by_brute_force():
    """a and b against a plain calculation with full matrices, gaps at their own place; and the 90% interval of b holds the truth about as often as it says."""
    g=np.random.default_rng(2); x=g.standard_normal((1,18)); q=.3+.05*g.standard_normal((1,18)); h=50+np.cumsum(g.standard_normal((1,19)),1); h[0,5]=n; S=np.full((1,40000),.15); u,z=draws(g,1,40000); a,b=C.fit(h,q,x,.3,S,u,z); k=[i for i in range(18) if i not in (4,5)]; w=[]; m=[]
    D=np.zeros((18,19)); D[np.arange(18),np.arange(18)]=-1; D[np.arange(18),np.arange(1,19)]=1; D=D[k]; y=(np.diff(h,axis=1)+q/.15)[0,k]; M=np.c_[np.ones(16),x[0,k]]
    for t in TAU_GRID: V=t*t*np.eye(16)+.09*D@D.T+1e6*np.outer(M[:,0],M[:,0])+C.WIDTH**2*np.outer(M[:,1],M[:,1]); w.append(-.5*(y@np.linalg.solve(V,y)+np.linalg.slogdet(V)[1])); m.append(np.diag([1e6,C.WIDTH**2])@M.T@np.linalg.solve(V,y))
    w=np.exp(np.array(w)-max(w)); want=(w[:,None]*m).sum(0)/w.sum(); assert abs(a.mean()-want[0])<.02 and abs(b.mean()-want[1])<.02,(a.mean(),b.mean(),want)
    used=[]; kept=C.covariance; C.covariance=lambda *v:used.append(kept(*v)) or used[-1]
    try: C.fit(h,q,x,.3,S[:,:9],u[:,:9],z[:,:,:9])
    finally: C.covariance=kept
    np.testing.assert_allclose(np.linalg.inv(used[0][0][3]),TAU_GRID[3]**2*np.eye(16)+.09*D@D.T,atol=1e-9)                       # years on either side of the gap share no January
    x=g.standard_normal((300,20)); h=60+np.c_[np.zeros(300),np.cumsum(.8+.5*x+.3*g.standard_normal((300,20)),1)]; _,b=C.fit(h,np.zeros((300,20)),x,.1,np.full((300,300),.15),*draws(g,300,300)); lo,hi=np.percentile(b,[5,95],1); assert .84<((lo<.5)&(.5<hi)).mean()<.96

def real_runs_of_years():
    """A stretch is five years in a row, as they stood in the record, and ended before the forecast year."""
    r={y:float(y) for y in range(1901,2026)}; s=C.stretches(r,2000,5000,np.random.default_rng(1)); assert (np.diff(s,axis=1)==1).all() and s.min()==1901 and s.max()==1999 and len(np.unique(s[:,0]))==95
    assert all(abs(np.mean([v[y] for y in range(1901,1998)]))<1e-9 and abs(np.std([v[y] for y in range(1901,1998)],ddof=1)-1)<1e-9 for v in C.kansas().values())
    assert C.stretches({y:0. for y in (*range(1901,1905),*range(1906,1910))},2000,5,np.random.default_rng(1)) is None and C.stretches(r,1905,5,np.random.default_rng(1)) is None and C.stretches(r,1906,5,np.random.default_rng(1)) is not None

def a_year_without_a_figure():
    """A year that is listed without a figure breaks a stretch; where whole ones remain, only they are drawn. A division that is not there has no answer; a yardstick with a hole, or without any change, stops the run."""
    g=lambda:np.random.default_rng(1); r={y:float(y) for y in range(1901,2000)}; hole={**r,1950:n,1960:np.inf}; s=C.stretches(hole,2000,4000,g()); assert np.isfinite(s).all() and not ((s[:,0]>=1946)&(s[:,0]<=1950)).any() and not ((s[:,0]>=1956)&(s[:,0]<=1960)).any() and len(np.unique(s[:,0]))==95-10 and C.stretches({i:0. if i<4 else n for i in range(5)},10,2,g()) is None
    one=C.stretches({**{i:n for i in range(1901,1950)},**{i:1. for i in range(1950,1955)},**{i:n for i in range(1955,1999)}},2000,50,g()); assert (one==1).all() and np.array_equal(C.stretches(r,2000,50,g()),C.stretches({**r,2030:n},2000,50,g()))
    a,b=(C.forecasts(P,x,DRAWS)[1] for x in (RAIN[0],{d:v for d,v in RAIN[0].items() if d!=1})); k=P.division==1; assert np.isnan(b["climate"][0][k]).all() and np.isfinite(a["climate"][0][k]).any() and all(np.array_equal(a[v][1][~k],b[v][1][~k],equal_nan=True) for v in C.VERSIONS)
    raw={y:20.+y%7 for y in range(1901,2027)}; x=C.index({**raw,2010:n}); assert np.isnan(x[2010]) and x[2011]==C.index(raw)[2011]
    for bad in ({**raw,1950:n},{y:v for y,v in raw.items() if y!=1950},{y:20. for y in raw}):
        try: C.index(bad)
        except ValueError as e: assert "no scale" in str(e)
        else: raise AssertionError("a yardstick with a hole taken")

def pumping_answers_rain():
    """c is found where pumping rises in dry years, and a cut for good is not taken for weather."""
    g=np.random.default_rng(4); x=g.standard_normal((400,30)); q=.3*np.exp(-.15*x+.05*g.standard_normal(x.shape)); c=C.answer(q,x); assert abs(c.mean()+.15)<.012
    step=np.where(np.arange(30)<15,1.,.1); flat=np.tile(.3*step,(400,1)); assert abs(C.answer(flat,x)).max()<.08 and (C.answer(np.where(x>9,1,np.nan)*flat,x)==0).all()

def chance_moves_before_the_warning():
    """6 feet above the floor and losing 1 a year: ordinary years leave it standing; a dry stretch does not. The chance of a collapse is the share of dry stretches, and the warning waits until they are half."""
    K=100; h=np.arange(48.,35,-1)[None]; q=np.full((1,12),.25); x=np.zeros((1,12)); S=np.full((1,K),.25); kept=C.fit; u,z=draws(np.random.default_rng(1),1,K)
    C.fit=lambda h,q,x,e,S,u,z:(np.zeros((1,K)),np.ones((1,K)))                                    # no inflow in an ordinary year, a foot less for each standard deviation of drought
    try:
        for share,flag in ((.3,0.),(.7,1.)): ahead=np.where(np.arange(K)[:,None]<share*K,-1.,0.)*np.ones((K,5)); v=C.warn(h,q,S,x,ahead[None],.1,np.array([30.]),u,z,h); assert v["climate"]==(flag,share) and v["average years"]==(0.,0.)
    finally: C.fit=kept

def nothing_from_later():
    """Rain of the forecast year and after it changes no warning and no chance; the headline's own forecasts are left as they were."""
    t=2012; f,a=C.forecasts(P,RAIN[0],DRAWS); late={d:{y:(v if y<t else v+5*np.sin(y)) for y,v in r.items()} for d,r in RAIN[0].items()}; _,b=C.forecasts(P,late,DRAWS); k=f["years"]<=t; same=lambda u,v:np.array_equal(u,v,equal_nan=True)
    assert all(same(a[m][i][:,k],b[m][i][:,k]) for m in C.VERSIONS for i in (0,1)) and not same(a["climate"][1][:,~k],b["climate"][1][:,~k]); g=X.forecasts(P,DRAWS,with_R4=False); assert same(g["flag"],f["flag"]) and same(a["tracker"][0][f["open"]],g["flag"][0][f["open"]]) and (X.fit,X.tracker)==KEPT

def rain_in_inches_from_later():
    """Inches that fall in 1998 or after move no forecast of 1998, by the scale on which earlier years are read least of all; those of 1997 do. A division without five years in a row has no answer, and the others keep theirs."""
    g=np.random.default_rng(7); raw={d:{y:25+5*v for y,v in zip(range(1901,2027),g.standard_normal(126))} for d in range(3)}; go=lambda change:C.forecasts(P,{d:C.index({**r,**change}) for d,r in raw.items()},DRAWS)[1]; a=go({}); same=lambda b,v:np.array_equal(a[v][1][:,0],b[v][1][:,0],equal_nan=True)
    late=go({y:200. for y in range(1998,2027)}); assert all(same(late,v) for v in C.VERSIONS) and not same(go({1997:200.}),"climate") and np.isfinite(a["climate"][1][:,0]).sum()>20
    x={d:C.index(r) for d,r in raw.items()}; x[1]={y:v for y,v in x[1].items() if y%5}; _,b=C.forecasts(P,x,DRAWS); k=P.division==1; assert np.isnan(b["climate"][0][k]).all() and np.isfinite(b["climate"][0][~k]).any() and all(np.array_equal(a[v][1][~k],b[v][1][~k],equal_nan=True) for v in C.VERSIONS)

def rain_alone_reads_no_pumping():
    """The rival that knows rain and levels gives the same warnings whatever was pumped; the climate run does not."""
    g=np.random.default_rng(5); B,T,K=40,15,60; x=g.standard_normal((B,T)); q=g.uniform(.1,.5,(B,T)); h=46+np.c_[np.zeros(B),np.cumsum(-1.+.4*g.standard_normal((B,T)),1)]; S=np.full((B,K),.15); u,z=draws(g,B,K); ahead=g.standard_normal((B,K,5)); floor=np.full(B,24.); go=lambda q:C.warn(h,q,S,x,ahead,.1,floor,u,z,h); a,b=go(q),go(q*np.linspace(.5,2,T)); gone=q.copy(); gone[::2,:10]=n; gone[1]=n; d=go(gone); thin=C.warn(h,q,np.where(np.arange(B)[:,None]%2,S,n),x,ahead,.1,floor,u,z,h); assert all(np.array_equal(a["rain alone"][i],v["rain alone"][i]) for v in (d,thin) for i in (0,1)) and np.isnan(d["climate"][0][1])              # nor does it ask whether pumping was reported, or what the ground yields
    assert np.array_equal(a["rain alone"][1],b["rain alone"][1]) and not np.array_equal(a["climate"][1],b["climate"][1],equal_nan=True) and 0<a["rain alone"][0].mean()<1

KEPT=(X.fit,X.tracker); SOURCE=Path(C.__file__).read_text()
CHECKS=(without_rain_the_headline,rain_by_brute_force,real_runs_of_years,a_year_without_a_figure,pumping_answers_rain,chance_moves_before_the_warning,nothing_from_later,rain_in_inches_from_later,rain_alone_reads_no_pumping)
def text(old,new):
    if SOURCE.count(old)!=1: raise SystemExit(f"the passage to change is there {SOURCE.count(old)} times: {old}")
    return SOURCE.replace(old,new)
ERRORS=(
    ("neighbouring years taken as free of each other",text("D[a,a+1]=D[a+1,a]=-v[idx[a+1]]","pass"),without_rain_the_headline),
    ("years after a gap moved up",text("covariance(k,sigma if","covariance(np.arange(len(k)),sigma if"),rain_by_brute_force),
    ("no hold on the answer to rain",text("np.diag([0,1/width**2])","np.diag([0,1e-9])"),rain_by_brute_force),
    ("rain read with the wrong sign",text("np.stack([np.ones(len(k)),x[i,k]])","np.stack([np.ones(len(k)),-x[i,k]])"),rain_by_brute_force),
    ("stretches that reach into the forecast year",text("v+j<t for j","v+j<=t+5 for j").replace("for v in rain if v<t))","for v in rain))"),real_runs_of_years),
    ("a year without a figure taken for one that is known",text("rain={v:r for v,r in rain.items() if np.isfinite(r)}; ",""),a_year_without_a_figure),
    ("a division that is not there stops the run",text("rain.get(d,{})","rain[d]"),a_year_without_a_figure),
    ("a yardstick with a hole",text("if not np.isfinite(base).all() or base.std(ddof=1)<=0: raise","if False: raise"),a_year_without_a_figure),
    ("years drawn one by one, so that no drought lasts",text("return np.array([[rain[v+j] for j in range(HORIZON)] for v in s])","return np.array([[rain[int(w)] for w in g.choice(y,HORIZON)] for v in s])"),real_runs_of_years),
    ("a cut for good read as weather",text("-STEP,STEP)","-99,99)"),pumping_answers_rain),
    ("every draw given the same years",text('(("climate",ahead),','(("climate",ahead[:,:1]*np.ones_like(ahead)),'),chance_moves_before_the_warning),
    ("ordinary years in place of the record",text('(("climate",ahead),','(("climate",0*ahead),'),chance_moves_before_the_warning),
    ("rain of the forecast year read",text("years=range(p.first,t)","years=range(p.first+1,t+1)"),nothing_from_later),
    ("the headline left changed",text("finally: X.fit,X.tracker=fit_,track","finally: pass"),nothing_from_later),
    ("the rain rival given the pumping",text("fit(h,np.zeros(q.shape),x,sigma,np.ones(S.shape),u,z)","fit(h,q,x,sigma,S,u,z)"),rain_alone_reads_no_pumping),
    ("the rain rival kept from years whose pumping was not reported",text("np.zeros(q.shape)","np.where(np.isfinite(q),0.,np.nan)"),rain_alone_reads_no_pumping),
    ("the rain rival kept from sites without a yield",text("np.ones(S.shape)","S"),rain_alone_reads_no_pumping),
    ("later rain in the scale",text("YARDSTICK=(1901,1997)","YARDSTICK=(1901,2000)"),rain_in_inches_from_later),
    ("a division without five years in a row stops the run",text("    if not len(starts): return None\n",""),rain_in_inches_from_later))
def main():
    warnings.simplefilter("ignore",RuntimeWarning)
    for c in CHECKS: c(); print("PASS",c.__name__,"-",c.__doc__.split("\n")[0],flush=True)
    whole=dict(C.__dict__); missed=[]
    for name,change,check in ERRORS:
        exec(compile(change,C.__file__,"exec"),C.__dict__)
        try: check(); missed.append(name)
        except (AssertionError,IndexError,ValueError,KeyError) as e: print("CAUGHT",name,"" if isinstance(e,AssertionError) else f"({type(e).__name__}: {str(e)[:60]})",flush=True)
        finally: X.fit,X.tracker=KEPT; C.__dict__.clear(); C.__dict__.update(whole)
    if missed: raise SystemExit(f"NOT CAUGHT: {missed}")
    print(f"ALL {len(CHECKS)} CHECKS PASSED, ALL {len(ERRORS)} ERRORS CAUGHT")
if __name__=="__main__": main()
