"""Checks of watered_land.py by hand and on made-up maps, each also run with an error put in. Run: python src/watered_land_checks.py (under a minute)"""
import warnings
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
import numpy as np, beside as B, scoring as X, scoring_worlds as W, watered_land as L
n=np.nan; YEAR=np.arange(1997,2018); D0=np.zeros(30,int)
def sites(seed,slopes,noise=.05,rain=0.,lean=0.):
    """Pumping, land and rain of sites whose water per acre moves by these slopes."""
    g=np.random.default_rng(seed); k=len(slopes); x=np.tile(g.standard_normal(21),(k,1))+np.linspace(0,1.5,21)*lean; land=np.exp(g.normal(-1,.3,(k,21))); return land*.9*np.exp(np.asarray(slopes)[:,None]*(YEAR-1997)+rain*x+noise*g.standard_normal((k,21))),land,x

def slope_by_hand():
    """Water per acre that falls 3% a year is found, with the land and the rain going their own way; its error is honest, a little wide where the years are free of each other, since nobody knows that they are."""
    u,l,x=sites(1,[-.03]*400,rain=-.2,lean=1.); b,e=L.drift(u,l,x,YEAR); assert abs(b.mean()+.03)<.0008 and .95<e.mean()/b.std()<1.8; u[0]=l[0]*np.exp(-.03*(YEAR-1997)); assert abs(L.drift(u,l,x,YEAR)[0][0]+.03)<1e-12
    few=u.copy(); few[:,9:]=n; assert np.isnan(L.drift(few,l,x,YEAR)[0]).all(); bare=l.copy(); bare[:,3:15]=.01; assert np.isnan(L.drift(u,bare,x,YEAR)[0]).all(); flat=u.copy(); flat[:,:12]=0; assert np.isnan(L.drift(flat,l,x,YEAR)[0]).all()

def years_that_lean_together():
    """Where one year leans like the last, honest sites are flagged no more often than the line says up to a strong lean, and under one in five at the strongest; years missing in between count by the calendar."""
    def tail(rho,gone=()):
        g=np.random.default_rng(3); r=np.zeros((1500,21)); r[:,0]=g.standard_normal(1500)
        for t in range(1,21): r[:,t]=rho*r[:,t-1]+np.sqrt(1-rho**2)*g.standard_normal(1500)
        u=np.exp(.1*r); u[:,list(gone)]=n; b,e=L.drift(u,np.ones(r.shape),g.standard_normal(r.shape),YEAR); return (b<-L.LINE*e).mean()
    v=[tail(x) for x in (0.,.5,.8,.95)]; assert v[0]<.05 and v[1]<.05 and v[2]<.1 and v[3]<.19,v
    g=np.random.default_rng(8); u=np.exp(.1*np.cumsum(g.standard_normal((40,21)),1)); x=g.standard_normal((40,21)); u[:,5:14]=n; k=np.isfinite(u[0]); a=L.drift(u,np.ones(u.shape),x,YEAR)[1]; b=L.drift(u[:,k],np.ones((40,12)),x[:,k],np.r_[YEAR[:5],YEAR[14:]])[1]; np.testing.assert_allclose(a,b); i=0; t=YEAR[k]-YEAR[k].mean(); X_=np.c_[np.ones(12),t,x[i,k]]; w=[];m=[];q=[]
    for rho in L.RHO:                                                                                    # the plain calculation, one strength at a time
        V=np.array([[rho**abs(c-d) if c!=d else 1. for d in t] for c in t]); C_=np.linalg.inv(X_.T@np.linalg.solve(V,X_)); y=np.log(u[i,k]); c=C_@X_.T@np.linalg.solve(V,y); r=y-X_@c; s=r@np.linalg.solve(V,r); w.append(np.linalg.det(V)**-.5*np.linalg.det(C_)**.5*s**-4.5); m.append(c[1]); q.append(s/7*C_[1,1])
    w=np.array(w)/sum(w); mean=w@m; assert abs(a[i]-np.sqrt(w@(np.array(q)+(np.array(m)-mean)**2)))<1e-9

def neighbours_are_uncertain_too():
    """Ten neighbours whose own drifts are badly known decide little: no flag where the gap lies within the doubt about their median, and one where they are well known."""
    b=np.r_[np.full(6,.07),np.full(4,-.07),0.]; f=lambda e:L.against_neighbours(b,np.r_[np.full(10,e),.001],np.zeros(11,int))[0][-1]; assert f(.10)==0 and f(.001)==-1
    g=np.random.default_rng(4); hit=[L.against_neighbours(g.normal(0,.03,11),np.full(11,.03),np.zeros(11,int))[0][0]==-1 for _ in range(4000)]; assert np.mean(hit)<.055

def errors_that_neighbours_share():
    """A known weakness, held here so that nobody forgets it: where ten neighbours share one error that the site does not, an honest site is flagged at about one in four and not one in twenty. An error that the site shares as well drops out. The report calls the flags rough. A division without rain has no answer."""
    g=np.random.default_rng(42); z=g.normal(0,.05,4000); e=np.r_[np.full(10,.05),.001]; f=lambda own:np.mean([L.against_neighbours(np.r_[np.full(10,v),own*v],e,np.zeros(11,int))[0][-1]==-1 for v in z]); assert .2<f(0.)<.3 and f(1.)==0
    a,_=L.flags(P,[2018],LAND,{d:v for d,v in RAIN[0].items() if d!=1}); b,_=L.flags(P,[2018],LAND,RAIN[0]); assert np.isnan(a[P.division==1]).all() and np.isfinite(b[P.division==1]).any() and np.isfinite(a).any()

def neighbours_decide():
    """A drift that all share flags nobody and is told for the district; one site that parts from the rest is flagged, either way; a district of its own has no answer."""
    u,l,x=sites(2,[-.03]*28+[-.10,.04]); f,s=L.against_neighbours(*L.drift(u,l,x,YEAR),D0); assert f[28]==-1 and f[29]==1 and (f[:28]==0).mean()>.9 and abs(s[0][0]+.03)<.004 and s[0][1]==30
    f,_=L.against_neighbours(*L.drift(u,l,x,YEAR),np.r_[D0[:28],1,-1]); assert np.isnan(f[28:]).all(); tiny,l,x=sites(2,[0.]*29+[-.006],noise=.001); assert (L.against_neighbours(*L.drift(tiny,l,x,YEAR),D0)[0]==0).all()
    b=np.r_[np.zeros(10),-.05]; assert L.against_neighbours(b,np.full(11,.01),np.zeros(11,int))[0][10]==-1 and np.isnan(L.against_neighbours(b[1:],np.full(10,.01),np.zeros(10,int))[0]).all()

RAIN=W.weather(5); P=X.keep(W.place(5,200,rain=RAIN)); T=P.q.shape[1]; LAND=.4*np.exp(.06*np.random.default_rng(6).standard_normal((len(P.name),T))); CAL=np.arange(P.first,P.first+T); LAND[:,CAL<1997]=n; LAND[:60]*=np.exp(.06*np.maximum(CAL-1997,0)); YEARS=np.arange(1998,2021)
def nothing_from_later():
    """A forecast reads maps and reports of the years before it, and no map after the last; what comes later changes no earlier flag."""
    a,_=L.flags(P,YEARS,LAND,RAIN[0]); t=2014; late=LAND*np.where(CAL>=t,np.exp(np.random.default_rng(1).standard_normal(LAND.shape)),1); q=P.q*np.where(CAL>=t,3.,1.); b,_=L.flags(replace(P,q=q),YEARS,late,RAIN[0]); k=YEARS<=t; assert np.array_equal(a[:,k],b[:,k],equal_nan=True) and not np.array_equal(a[:,~k],b[:,~k],equal_nan=True)
    assert np.isnan(a[:,YEARS<2007]).all() and np.isfinite(a[:,-1]).any(); c,_=L.flags(P,YEARS,np.where(CAL>2017,LAND*9,LAND),RAIN[0]); assert np.array_equal(a,c,equal_nan=True)

def report_adds_up():
    """The parts make up the whole, the sites whose land grew while their reports did not are the ones flagged, and no word says false."""
    f=X.forecasts(P,20,with_R4=False); r=L.report(P,f,LAND,RAIN[0],lambda p,f,w:B.line(p,f,w,resamples=20)); assert "did not fail" in r["reading_of_the_failure"] and "no excuse" in r["about_the_first_reading"] and "later years included" in r["about_this_grouping"] and "no proven chance" in r["about_the_flags"] and L.report(P,f,LAND,RAIN[0],lambda p,f,w:B.line(p,f,w,resamples=20),failed=True)["reading_of_the_failure"] in L.READINGS; s=list(r["scores"].values()); whole=B.line(P,f,np.ones(f["y"].shape,bool),resamples=20)["forecasts"]; assert sum(v["forecasts"] for v in s[:4])==whole and s[4]["forecasts"]==whole-s[0]["forecasts"]>0
    g,_=L.flags(P,f["years"],LAND,RAIN[0]); e=g[:,-1]; grown=np.array([int(v.split()[1])<60 for v in P.name]); assert (e[grown&np.isfinite(e)]==-1).mean()>.5>.1>(e[~grown&np.isfinite(e)]==-1).mean() and sum(r["sites_flagged_at_the_last_forecast"].values())+r["sites_without_an_answer"]==len(P.name) and "no proof" in r["note"]

def each_site_judged_once():
    """For the reading, a site whose land and reports part late belongs to the flagged ones in all its forecasts, the early ones too."""
    f=X.forecasts(P,20,with_R4=False); r=L.report(P,f,LAND,RAIN[0],lambda p,f,w:dict(w=w)); w=list(r["sites_judged_on_all_their_maps"].values()); late=L.flags(P,[2018],LAND,RAIN[0])[0][:,0]
    for k,m in zip((-1,0,1),w): assert np.array_equal(m["w"].all(1),late==k) and np.array_equal(m["w"].any(1),late==k)
    assert (late==-1).sum()>20 and r["scores"]["in step with neighbours"]["w"][late==-1].any()

def excuses_are_hard_to_get():
    """The three readings by hand: an excuse only where sites in step lead clearly and flagged ones do not; no lead in step, no excuse; the rest cannot be told. Groups without a collapse, and leads too small for a table, included."""
    part=lambda v,lo:dict(lead=None if v is None else round(v,4),exact=[v,lo,None if v is None else v+.1]); x=lambda a,lo,b=.3:dict(lead_over_R7=part(b,None if b is None else b-.1),lead_over_R7L=part(a,lo)); few=dict(scores="a count alone"); a,b,c=L.READINGS; r=L.reading
    assert r(x(.03,.01),x(-.2,-.3))==a and r(x(-.01,-.05),x(-.2,-.3))==b and r(x(0.,-.05),x(-.2,-.3))==b and r(x(.005,-.02),x(-.2,-.3))==c and r(x(.03,.01),x(.02,-.1))==c and r(x(.03,.01),few)==c and r(few,x(-.2,-.3))==c and r(x(.03,None),x(-.2,-.3))==c and r(x(.03,.01,-.15),x(-.2,-.3))==b and r(x(.03,.01,.05),x(-.2,-.3))==c
    tiny=np.nextafter(0,1); assert r(x(tiny,-.1),x(-.2,-.3))==c and r(x(.03,tiny),x(-.2,-.3))==a and r(x(.03,.01),x(tiny,-.1))==c and r(x(None,None,None),x(-.2,-.3))==c and r(x(.03,.01),x(None,None,None))==c and r(x(-.01,-.1,None),x(-.2,-.3))==b and r(x(.03,.01),x(None,None,-.2))==c
    p=SimpleNamespace(xy=np.c_[100*np.arange(40),np.zeros(40)],side=1.); one=B.line(p,dict(y=np.ones((40,1)),flag=np.zeros((5,40,1))),np.ones((40,1),bool),resamples=20); assert r(one,one)==c

SOURCE=Path(L.__file__).read_text(); CHECKS=(slope_by_hand,years_that_lean_together,neighbours_are_uncertain_too,errors_that_neighbours_share,neighbours_decide,nothing_from_later,report_adds_up,each_site_judged_once,excuses_are_hard_to_get)
def text(old,new):
    if SOURCE.count(old)!=1: raise SystemExit(f"the passage to change is there {SOURCE.count(old)} times: {old}")
    return SOURCE.replace(old,new)
ERRORS=(
    ("the flags given without a word on how rough they are",text("about_the_flags=ROUGH,",""),report_adds_up),
    ("a division without rain stops the run",text("rain.get(d,{})","rain[d]"),errors_that_neighbours_share),
    ("the land left out",text("np.log(use)-np.log(land)","np.log(use)"),report_adds_up),
    ("wet and dry years read as a drift",text("M=np.c_[np.ones(k.sum()),t,x[i,k]]","M=np.c_[np.ones(k.sum()),t,t**2]"),slope_by_hand),
    ("too few years taken",text("if k.sum()<YEARS: continue","if k.sum()<5: continue"),slope_by_hand),
    ("blocks with hardly any watered land read",text("(land>=LAND)","(land>0)"),slope_by_hand),
    ("years taken as free of each other",text("RHO=np.linspace(0,.95,20)","RHO=np.zeros(1)"),years_that_lean_together),
    ("missing years closed up",text("V=RHO[:,None,None]**abs(t[:,None]-t[None])","V=RHO[:,None,None]**abs(np.arange(n)[:,None]-np.arange(n)[None])"),years_that_lean_together),
    ("the doubt about the lean itself left out",text("+(c[:,1]-b[i])**2",""),years_that_lean_together),
    ("the neighbours' median taken as certain",text("np.hypot(e[i],doubt)","e[i]"),neighbours_are_uncertain_too),
    ("a failure read where there is none",text(" if failed else \"none: the tracker did not fail\"",""),report_adds_up),
    ("leads read as rounded for a table",text("or {}).get(\"exact\") or [None]*3)","or {}).get(\"exact\") and [round(v,4) if v is not None else None for v in x[\"lead_over_\"+k][\"exact\"]] or [None]*3)"),excuses_are_hard_to_get),
    ("a lead without a value read as none",text("if any(none(v[0]) or none(v[1]) or v[1]<=0 for v in s)","if any(v[1]<=0 for v in s)"),excuses_are_hard_to_get),
    ("a shared drift laid to each site",text("gap=b[i]-np.median(o)","gap=b[i]"),neighbours_decide),
    ("a site counted among its own neighbours",text("o=b[k[k!=i]]","o=b[k]"),neighbours_decide),
    ("a drift too small to matter flagged",text("abs(gap)>=LEAST and ",""),neighbours_decide),
    ("the year of the forecast read",text("k=(cal<t)&","k=(cal<=t)&"),nothing_from_later),
    ("years after the last map read",text("&(cal<=last_map)",""),nothing_from_later),
    ("sites judged forecast by forecast for the reading",text("np.repeat(last==k,g.shape[1],1)","g==k"),each_site_judged_once),
    ("an excuse from a lead that luck could give",text("or v[1]<=0 for v in s)","for v in s)"),excuses_are_hard_to_get),
    ("an excuse although sites in step have no lead",text("if any(not none(v[0]) and v[0]<=0 for v in s): return READINGS[1]","if False: pass"),excuses_are_hard_to_get),
    ("an excuse although flagged sites lead as well",text("and any(v[0]<=0 for v in f) else","else"),excuses_are_hard_to_get),
    ("sites without an answer called in step",text("row(p,f,np.isnan(g))","row(p,f,g==0)"),report_adds_up))
def main():
    warnings.simplefilter("ignore",RuntimeWarning)
    for c in CHECKS: c(); print("PASS",c.__name__,"-",c.__doc__.split("\n")[0],flush=True)
    whole=dict(L.__dict__); missed=[]
    for name,change,check in ERRORS:
        exec(compile(change,L.__file__,"exec"),L.__dict__)
        try: check(); missed.append(name)
        except (AssertionError,IndexError,ValueError,KeyError,TypeError) as e: print("CAUGHT",name,"" if isinstance(e,AssertionError) else f"({type(e).__name__}: {str(e)[:60]})",flush=True)
        finally: L.__dict__.clear(); L.__dict__.update(whole)
    if missed: raise SystemExit(f"NOT CAUGHT: {missed}")
    print(f"ALL {len(CHECKS)} CHECKS PASSED, ALL {len(ERRORS)} ERRORS CAUGHT")
if __name__=="__main__": main()
