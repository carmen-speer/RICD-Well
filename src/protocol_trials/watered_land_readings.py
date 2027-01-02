"""Which of the three fixed readings does the satellite check give? Made-up places of 1,000 sites, 100 draws, eight places a world.
Three worlds are false with honest reports, so that any excuse there would be a false one.
Run: python src/protocol_trials/watered_land_readings.py"""
import sys,json,tempfile,warnings; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import importlib.util, collections, numpy as np, scoring as X, watered_land as L, beside as B
from concurrent.futures import ProcessPoolExecutor, as_completed
spec=importlib.util.spec_from_file_location("maps",Path(__file__).with_name("watered_land.py")); M=importlib.util.module_from_spec(spec); spec.loader.exec_module(M)
KEEP=Path(tempfile.gettempdir())/"watered_land_readings_3.json"; WORLDS={**{w:v for w,v in M.WORLDS.items() if "70%" not in w},**M.FALSE}
def one(a):
    w,s=a; raw,_,land,r=M.made(s,*WORLDS[w],sites=1000); p=X.keep(raw); land=land[np.isfinite(raw.floor)&(raw.since>=0)]; f=X.forecasts(p,100,with_R4=False); x=L.report(p,f,land,r[0],lambda p,f,m:B.line(p,f,m,resamples=1000),failed=True); all_=B.line(p,f,np.ones(f["y"].shape,bool),resamples=1000); v=x["sites_judged_on_all_their_maps"]; lead=lambda q:(q.get("lead_over_R7L") or dict(lead=None,interval=None)); n=list(v)
    return [w,s,dict(failed=min(all_["lead_over_R7"]["exact"][0],all_["lead_over_R7L"]["exact"][0])<=0,all=all_["lead_over_R7L"]["lead"],step=lead(v[n[1]]),flagged=lead(v[n[0]]),reading=x["reading_of_the_failure"])]
if __name__=="__main__":
    warnings.simplefilter("ignore"); done=json.loads(KEEP.read_text()) if KEEP.exists() else []; had={(w,s) for w,s,_ in done}
    with ProcessPoolExecutor() as ex:
        for v in as_completed([ex.submit(one,(w,s)) for s in range(600,608) for w in WORLDS if (w,s) not in had]): done.append(v.result()); KEEP.write_text(json.dumps(done))
    for w in WORLDS:
        x=[r for v,_,r in done if v==w]; print(f"\n{w}: the tracker failed to lead a trend rival at {sum(r['failed'] for r in x)} of {len(x)} places; lead over the straight line {np.mean([r['all'] for r in x]):+.3f}")
        print(f"  lead over the straight line at sites in step {np.mean([r['step']['lead'] for r in x]):+.3f}, at flagged sites {np.mean([r['flagged']['lead'] for r in x if r['flagged']['lead'] is not None]):+.3f}")
        for k in L.READINGS: print(f"  {k}: at {sum(r['failed'] and r['reading']==k for r in x)} of the failures, {sum(r['reading']==k for r in x)} of all places")
