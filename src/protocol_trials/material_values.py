"""What does one draw of each material's value, shared by all sites that hold it, change? Made-up places of 400 sites, 100 draws. Three worlds:
the table is exactly right; every material has a value of its own that the table does not know; and the same where pumping says nothing
about the water. Asked: how many warnings change, how often a site's true yield lies in its interval, and does the lead stand when the
tracker is given another table that the ranges allow (six reruns at each place)? Run: python src/protocol_trials/material_values.py"""
import sys,json,tempfile,warnings; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np, scoring as X, scoring_worlds as W
from concurrent.futures import ProcessPoolExecutor, as_completed
WORLDS={"the table is right":("table","balance"),"the table is off":("off","balance"),"the table is off, pumping says nothing":("off","unrelated")}; KEEP=Path(tempfile.gettempdir())/"material_values.json"
def own_draws(p,c,z): return np.clip(p.s_mean[:,c,None]+p.s_error[:,c,None]*z+np.stack([p.holds[i,c]@(X.drawn(z.shape[1],lambda *a:X.stream(n,*a))-X.VALUE[:,None]) for i,n in enumerate(p.name)]),.01,.45)
def one(a):
    w,s=a; ground,truth=WORLDS[w]; raw=W.place(s,400,ground_of=ground,truth=truth,start=(55,200)); p=X.keep(raw); S,h,read=W.ground_shares(s,raw.xy,ground); k=np.isfinite(raw.floor)&(raw.since>=0); S=S[k]; z=np.random.default_rng([s,3]).standard_normal((len(S),1000)); both=lambda f:(lambda L:[L["R7L"][0]-L["R7L"][1],L["R7"][0]-L["R7"][1]])(X.leads(f))
    inside=lambda q:(lambda y:float(((np.percentile(y,5,1)<=S)&(S<=np.percentile(y,95,1))).mean()))(X.yields(q,0,z)); none=replace_holds(p); a,b=X.forecasts(none,100,with_R4=False),X.forecasts(p,100,with_R4=False); kept=X.yields; X.yields=own_draws
    try: c=X.forecasts(p,100,with_R4=False)
    finally: X.yields=kept
    k=np.isfinite(a["flag"][0]); d=lambda x,y:float((x["flag"][0]!=y["flag"][0])[k].mean())
    return [w,s,dict(without=both(a),shared=both(b),own=both(c),changed_by_the_spread=d(a,b),changed_by_sharing=d(b,c),inside_without=inside(none),inside_shared=inside(p),tables=[r["leads"][::-1] for r in X.rerun_leads(p,"materials",range(6),100)])]
def replace_holds(p): return X.replace(p,holds=None)
if __name__=="__main__":
    warnings.simplefilter("ignore"); done=json.loads(KEEP.read_text()) if KEEP.exists() else []; had={(w,s) for w,s,_ in done}
    with ProcessPoolExecutor() as ex:
        for f in as_completed([ex.submit(one,(w,s)) for s in range(200,208) for w in WORLDS if (w,s) not in had]): done.append(f.result()); KEEP.write_text(json.dumps(done))
    print("8 places of 400 sites in each world, 100 draws, 6 other tables at each place")
    print("world | lead over the straight line: materials taken as certain, one shared draw, a draw at each site | warnings changed by the spread, by sharing | true yield inside its 90% interval: taken as certain, drawn | lead with other tables: lowest, middle, highest of 48 | places led with our table, share of other tables that lead there | places not led, share of other tables that lead there")
    for w in WORLDS:
        x=[r for v,_,r in done if v==w]; m=lambda k:np.mean([r[k][0] for r in x]); t=np.array([[q[0] for q in r["tables"]] for r in x]); both=np.array([[min(q)>0 for q in r["tables"]] for r in x]); led=np.array([min(r["shared"])>0 for r in x]); share=lambda k:"-" if not k.any() else f"{both[k].mean():.0%}"
        print(f"{w} | {m('without'):+.4f}, {m('shared'):+.4f}, {m('own'):+.4f} | {np.mean([r['changed_by_the_spread'] for r in x]):.2%}, {np.mean([r['changed_by_sharing'] for r in x]):.2%} | {np.mean([r['inside_without'] for r in x]):.0%}, {np.mean([r['inside_shared'] for r in x]):.0%} | {t.min():+.3f}, {np.median(t):+.3f}, {t.max():+.3f} | {led.sum()} of {len(x)}, {share(led)} | {(~led).sum()}, {share(~led)}")
