"""Does a tracker that knows the weather foresee more? Made-up places of 400 sites under real Kansas rainfall moved round in time, 100 draws,
eight places for each world. Worlds: rain moves inflow and pumping; rain moves pumping alone; rain moves both but the run is handed the
rainfall of another climate; pumping says nothing about the water. All versions on the same site-years. Run: python src/protocol_trials/climate_run.py"""
import sys,json,tempfile,warnings; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np, scoring as X, scoring_worlds as W, climate as C
from beside import causes
from concurrent.futures import ProcessPoolExecutor, as_completed
WORLDS={"rain moves inflow and pumping":((.4,.12),"balance",0),"rain moves pumping alone":((0.,.12),"balance",0),"handed the wrong rainfall":((.4,.12),"balance",1000),"pumping says nothing":((.4,.12),"unrelated",0)}
KEEP=Path(tempfile.gettempdir())/"climate_run_2.json"; NAMES=("tracker",)+C.VERSIONS+("straight line",)
def one(a):
    w,s=a; effect,truth,other=WORLDS[w]; r=W.weather(s,*effect); p=X.keep(W.place(s,400,rain=r,truth=truth,start=(55,200))); f,new=C.forecasts(p,W.weather(s+other)[0] if other else r[0],100)
    flag={**{k:v[0] for k,v in new.items()},"straight line":f["flag"][2]}; y=f["y"]; use=np.isfinite(y)
    for v in flag.values(): use&=np.isfinite(v)
    k=causes(p,f); out={}
    for n,v in flag.items():
        rate=lambda m:float(v[use&m].mean()) if (use&m).any() else None
        out[n]=dict(hits=rate(y==1),false=rate(y==0),drought=rate((y==1)&(k==2)),other=rate((y==1)&(k!=2)),brier=float(((new[n][1]-y)[use]**2).mean()) if n in new else None)
    return [w,s,dict(n=int(use.sum()),collapses=int((use&(y==1)).sum()),scores=out)]
if __name__=="__main__":
    warnings.simplefilter("ignore"); done=json.loads(KEEP.read_text()) if KEEP.exists() else []; had={(w,s) for w,s,_ in done}
    with ProcessPoolExecutor() as ex:
        for f in as_completed([ex.submit(one,(w,s)) for s in range(300,308) for w in WORLDS if (w,s) not in had]): done.append(f.result()); KEEP.write_text(json.dumps(done))
    print("means over 8 places; J is hits less false alarms; the plus or minus is the standard error of the difference from the tracker across places")
    for w in WORLDS:
        x=sorted([(s,r) for v,s,r in done if v==w]); get=lambda n,k:np.array([r["scores"][n][k] if r["scores"][n][k] is not None else np.nan for _,r in x]); J=lambda n:get(n,"hits")-get(n,"false"); print(f"\n{w}: {sum(r['n'] for _,r in x)} forecasts, {sum(r['collapses'] for _,r in x)} before a collapse")
        for n in NAMES: d=J(n)-J("tracker"); print(f"  {n}: hits {get(n,'hits').mean():.3f}, false alarms {get(n,'false').mean():.3f}, J {J(n).mean():.3f}, less the tracker {d.mean():+.3f} ± {d.std(ddof=1)/len(x)**.5:.3f} (ahead at {(d>0).sum()} of {len(x)}) | hits on collapses in a drought, not on course {np.nanmean(get(n,'drought')):.3f}, on others {np.nanmean(get(n,'other')):.3f} | error of the stated chance "+("-" if n=="straight line" else f"{get(n,'brier').mean():.4f} (better than the tracker at {(get(n,'brier')<get('tracker','brier')).sum()})"))
