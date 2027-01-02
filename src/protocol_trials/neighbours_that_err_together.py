"""What becomes of the satellite check where neighbours err together? Two parts, on made-up maps only.
  flags      districts of 60 honest sites, 21 years, no site drifting. The error of a year's map is partly one that the whole district shares,
             each site in its own measure (from none of it to twice as much) or all in the same; the shared error and the own one lean on the year before by `lean`.
             Asked: the share of honest sites flagged for reporting less, which the line of 1.645 would put at 5% if all its assumptions held.
  readings   made-up places of 1,000 sites, 100 draws, eight for each world, every report honest and the maps of a district erring together for years,
             each site in its own measure. Where pumping says nothing, any excuse would be a false one.
Run: python src/protocol_trials/neighbours_that_err_together.py"""
import sys,json,tempfile,warnings; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import importlib.util, numpy as np, scoring as X, watered_land as L, beside as B
from concurrent.futures import ProcessPoolExecutor, as_completed
spec=importlib.util.spec_from_file_location("maps",Path(__file__).with_name("watered_land.py")); M=importlib.util.module_from_spec(spec); spec.loader.exec_module(M)
KEEP=Path(tempfile.gettempdir())/"neighbours_that_err_together.json"; WORLDS={"honest reports, pumping says nothing":"unrelated","honest reports, the balance holds":"balance"}; YEARS=np.arange(1997,2018)
def series(g,shape,lean):
    e=g.standard_normal(shape); out=e.copy()
    for t in range(1,shape[-1]): out[...,t]=lean*out[...,t-1]+np.sqrt(1-lean**2)*e[...,t]
    return out
def flagged(lean,shared,own_measure,districts=40,sites=60,size=.15):
    """shared: how much of the variance of a site's error the whole district shares, on average."""
    g=np.random.default_rng([int(100*lean),int(100*shared),own_measure]); less=[]; B_=districts*sites; D=np.repeat(np.arange(districts),sites); load=g.uniform(0,2,B_) if own_measure else np.ones(B_); load=load/np.sqrt((load**2).mean())
    e=size*(np.sqrt(shared)*load[:,None]*series(g,(districts,21),lean)[D]+np.sqrt(1-shared)*series(g,(B_,21),lean)); x=g.standard_normal((districts,21))[D]
    f,_=L.against_neighbours(*L.drift(np.exp(e),np.ones(e.shape),x,YEARS),D); by=(f==-1).reshape(districts,sites).mean(1); return by.mean(),by.std(ddof=1)/districts**.5,by.max()
def one(a):
    w,s=a; raw,_,land,r=M.made(s,1.,False,WORLDS[w],sites=1000); g=np.random.default_rng([s,41]); d=np.unique(raw.district,return_inverse=True)[1]; common=.08*np.cumsum(g.standard_normal((d.max()+1,land.shape[1])),1)/2; land=land*np.exp(g.uniform(0,2,len(d))[:,None]*common[d])
    p=X.keep(raw); land=land[np.isfinite(raw.floor)&(raw.since>=0)]; f=X.forecasts(p,100,with_R4=False); line=lambda p,f,m:B.line(p,f,m,resamples=1000); x=L.report(p,f,land,r[0],line,failed=True); all_=line(p,f,np.ones(f["y"].shape,bool)); last=L.flags(p,[L.LAST_MAP+1],land,r[0])[0]
    return [w,s,dict(failed=min(all_[k]["exact"][0] for k in ("lead_over_R7","lead_over_R7L"))<=0,less=float((last==-1).mean()),answered=float(np.isfinite(last).mean()),reading=x["reading_of_the_failure"])]
if __name__=="__main__":
    warnings.simplefilter("ignore"); print("share of honest sites flagged for reporting less, mean over 40 districts ± its standard error (highest district)")
    for own in (False,True):
        print("\nthe shared error "+("reaches each site in its own measure" if own else "is the same at every site"))
        for shared in (0.,.3,.6,.9): print(f"  {shared:.0%} of the error shared: "+"; ".join("lean {}: {:.1%} ± {:.1%} ({:.0%})".format(v,*flagged(v,shared,own)) for v in (0.,.5,.8,.95)),flush=True)
    done=json.loads(KEEP.read_text()) if KEEP.exists() else []; had={(w,s) for w,s,_ in done}
    with ProcessPoolExecutor() as ex:
        for v in as_completed([ex.submit(one,(w,s)) for s in range(700,708) for w in WORLDS if (w,s) not in had]): done.append(v.result()); KEEP.write_text(json.dumps(done))
    for w in WORLDS:
        x=[r for v,_,r in done if v==w]; print(f"\n{w}: the tracker failed to lead a trend rival at {sum(r['failed'] for r in x)} of {len(x)} places; flagged for less {np.sum([r['less'] for r in x])/np.sum([r['answered'] for r in x]):.1%} of the honest sites with an answer")
        for k in L.READINGS: print(f"  {k}: at {sum(r['failed'] and r['reading']==k for r in x)} of the failures, {sum(r['reading']==k for r in x)} of all places")
