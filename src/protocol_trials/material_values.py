"""What does one draw of each material's value, shared by all sites that hold it, change? Made-up places of 400 sites, 100 draws. Five worlds:
the table is exactly right; every material has a value of its own that the table does not know, drawn as the
protocol draws it; such values mostly near the ends of their ranges, which the protocol does not expect; such values that lean the same
way; and the first of these where pumping says nothing about the water. Asked: how many warnings change, how often a site's true yield lies in its interval, and does the lead stand when the
tracker is given another table that the ranges allow (four reruns at each place for each of three ways to draw one)? Run: python src/protocol_trials/material_values.py"""
import sys,json,tempfile,warnings; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np, scoring as X, scoring_worlds as W
from concurrent.futures import ProcessPoolExecutor, as_completed
WORLDS={"the table is right":("table","balance"),"the table is off":("off","balance"),"the table is off, near the ends of its ranges":("ends","balance"),"the table is off, all one way":("together","balance"),"the table is off, pumping says nothing":("off","unrelated")}; KEEP=Path(tempfile.gettempdir())/"material_values_2.json"
def own_draws(p,c,z): return np.clip(p.s_mean[:,c,None]+p.s_error[:,c,None]*z+np.stack([p.holds[i,c]@(X.drawn(z.shape[1],lambda *a:X.stream(n,*a))-X.VALUE[:,None]) for i,n in enumerate(p.name)]),.01,.45)
def one(a):
    w,s=a; ground,truth=WORLDS[w]; raw=W.place(s,400,ground_of=ground,truth=truth,start=(55,200)); p=X.keep(raw); S,h,read=W.ground_shares(s,raw.xy,ground); k=np.isfinite(raw.floor)&(raw.since>=0); S=S[k]; z=np.random.default_rng([s,3]).standard_normal((len(S),1000)); both=lambda f:(lambda L:[L["R7L"][0]-L["R7L"][1],L["R7"][0]-L["R7"][1]])(X.leads(f))
    inside=lambda q:(lambda y:float(((np.percentile(y,5,1)<=S)&(S<=np.percentile(y,95,1))).mean()))(X.yields(q,0,z)); none=replace_holds(p); a,b=X.forecasts(none,100,with_R4=False),X.forecasts(p,100,with_R4=False); kept=X.yields; X.yields=own_draws
    try: c=X.forecasts(p,100,with_R4=False)
    finally: X.yields=kept
    k=np.isfinite(a["flag"][0]); d=lambda x,y:float((x["flag"][0]!=y["flag"][0])[k].mean())
    return [w,s,dict(without=both(a),shared=both(b),own=both(c),changed_by_the_spread=d(a,b),changed_by_sharing=d(b,c),inside_without=inside(none),inside_shared=inside(p),at_the_limits=(lambda y:float(((y<=.01)|(y>=.45)).mean()))(X.yields(p,0,z)),tables={k:[r["leads"][::-1] for r in X.rerun_leads(p,k,range(4),100)] for k in X.MATERIALS})]
def replace_holds(p): return X.replace(p,holds=None)
if __name__=="__main__":
    warnings.simplefilter("ignore"); done=json.loads(KEEP.read_text()) if KEEP.exists() else []; had={(w,s) for w,s,_ in done}
    with ProcessPoolExecutor() as ex:
        for f in as_completed([ex.submit(one,(w,s)) for s in range(200,208) for w in WORLDS if (w,s) not in had]): done.append(f.result()); KEEP.write_text(json.dumps(done))
    print("8 places of 400 sites in each world, 100 draws, 4 other tables of each kind at each place")
    print("world | lead over the straight line: materials taken as certain, one shared draw, a draw at each site | warnings changed by the spread, by sharing | true yield inside its 90% interval: taken as certain, drawn | draws held at the lowest or highest yield allowed\n   then for each way to draw another table: lead lowest, middle, highest of 32 | places led with our table, share of other tables that lead there | places not led, share of other tables that lead there")
    for w in WORLDS:
        x=[r for v,_,r in done if v==w]; m=lambda k:np.mean([r[k][0] for r in x]); led=np.array([min(r["shared"])>0 for r in x]); share=lambda k:"-" if not k.any() else f"{both[k].mean():.0%}"
        print(f"{w} | {m('without'):+.4f}, {m('shared'):+.4f}, {m('own'):+.4f} | {np.mean([r['changed_by_the_spread'] for r in x]):.2%}, {np.mean([r['changed_by_sharing'] for r in x]):.2%} | {np.mean([r['inside_without'] for r in x]):.0%}, {np.mean([r['inside_shared'] for r in x]):.0%} | {np.mean([r['at_the_limits'] for r in x]):.2%}")
        for kind in X.MATERIALS: t=np.array([[q[0] for q in r["tables"][kind]] for r in x]); both=np.array([[min(q)>0 for q in r["tables"][kind]] for r in x]); print(f"   {kind}: {t.min():+.3f}, {np.median(t):+.3f}, {t.max():+.3f} | {led.sum()} of {len(x)}, {share(led)} | {(~led).sum()}, {share(~led)}")
