"""Does the satellite check find sites whose reports fall behind, and what are they worth? Made-up places of 400 sites, 100 draws, six places a world.
A third of the sites is given the drift. Maps miss or add some land each year (8%) and grow 0.5% a year more generous everywhere.
Run: python src/protocol_trials/watered_land.py"""
import sys,json,tempfile,warnings; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np, scoring as X, scoring_worlds as W, watered_land as L
from calibration import ACRES
from concurrent.futures import ProcessPoolExecutor, as_completed
WORLDS={"honest reports":(1.,False,"balance"),"reports fall from all to 70% of the truth":(.7,False,"balance"),"reports fall from all to 40%":(.4,False,"balance"),"honest, but less water on the same land":(1.,True,"balance"),"reports fall to 40%, pumping says nothing":(.4,False,"unrelated")}; KEEP=Path(tempfile.gettempdir())/"watered_land.json"
def made(s,end,thrift,truth,sites=400):
    """A place, the sites with a drift, and its maps. The land follows lasting changes in what is truly pumped, and not the weather; with `thrift` it stays where pumping was cut."""
    r=W.weather(s); raw=W.place(s,sites,rain=r,truth=truth,start=(55,200)); g=np.random.default_rng([s,31]); T=raw.q.shape[1]; B=len(raw.name); pick=g.random(B)<1/3; i,j=X.block_members(raw.xy,raw.points,raw.radius); use=X.block_use((i,j),raw.points,dict(q=raw.q,force=raw.force),B)[1]/(np.pi*raw.radius**2*ACRES)
    lasting=np.array([np.nanmedian(use[:,max(0,t-3):t+4],1) for t in range(T)]).T; level=np.nanmedian(use,1)[:,None]; land=.4*np.clip(lasting/level,.3,2.5) if not thrift else np.full(use.shape,.4); land=land*np.exp(.08*g.standard_normal(land.shape)+.005*np.arange(T)); cal=np.arange(raw.first,raw.first+T); land[:,(cal<1997)|(cal>L.LAST_MAP)]=np.nan
    if thrift: pick=np.nanmean(use[:,20:28],1)<.8*np.nanmean(use[:,7:14],1)
    f=np.ones((len(raw.q),T)); f[np.unique(j[pick[i]])]=np.linspace(1,end,T); rows=lambda q:q*f[raw.points["right"]] if len(raw.points["right"])==len(q) else q*f
    return X.replace(raw,q=rows(raw.q),copies=tuple(X.replace(c,q=rows(c.q)) for c in raw.copies)),pick,land,r
def one(a):
    w,s=a; raw,pick,land,r=made(s,*WORLDS[w]); k=np.isfinite(raw.floor)&(raw.since>=0); p=X.keep(raw); pick,land=pick[k],land[k]; f=X.forecasts(p,100,with_R4=False); g,_=L.flags(p,f["years"],land,r[0]); y=f["y"]; t,l=f["flag"][0],f["flag"][2]; ok=np.isfinite(t)&np.isfinite(l)&np.isfinite(y); c=lambda v,m:[int((v[m&(y==1)]==1).sum()),int((m&(y==1)).sum()),int((v[m&(y==0)]==1).sum()),int((m&(y==0)).sum())]; e=g[:,-1]
    return [w,s,dict(found=[int((e[pick]==-1).sum()),int(np.isfinite(e[pick]).sum())],false=[int((e[~pick]==-1).sum()),int(np.isfinite(e[~pick]).sum())],scores={n:[c(t,ok&m),c(l,ok&m)] for n,m in (("all",ok),("flagged",g==-1),("in step",g==0),("no answer",np.isnan(g)),("all but flagged",g!=-1),("truly drifting",pick[:,None]&ok),("the others",~pick[:,None]&ok))})]
if __name__=="__main__":
    warnings.simplefilter("ignore"); done=json.loads(KEEP.read_text()) if KEEP.exists() else []; had={(w,s) for w,s,_ in done}
    with ProcessPoolExecutor() as ex:
        for v in as_completed([ex.submit(one,(w,s)) for s in range(400,406) for w in WORLDS if (w,s) not in had]): done.append(v.result()); KEEP.write_text(json.dumps(done))
    print("pooled over 6 places of 400 sites; J is hits less false alarms, tracker | straight line")
    for w in WORLDS:
        x=[r for v,_,r in done if v==w]; tot=lambda k:np.sum([r[k] for r in x],0); a,b=tot("found"),tot("false"); print(f"\n{w}: flagged {a[0]/a[1]:.0%} of the {a[1]} sites with the drift and {b[0]/b[1]:.1%} of the {b[1]} others, at the last forecast")
        for n in x[0]["scores"]: t,l=np.sum([r["scores"][n] for r in x],0); J=lambda c:c[0]/c[1]-c[2]/c[3] if c[1] and c[3] else np.nan; print(f"  {n}: {t[1]+t[3]} forecasts, {t[1]} before a collapse | {J(t):.3f} | {J(l):.3f} | lead {J(t)-J(l):+.3f}")
