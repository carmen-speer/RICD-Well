"""Do the two checks of pumping corrections still tell a deserved lead from an undeserved one after the repairs of the sixth review?
The worlds of corrections_two_checks.py, its first six places of each, 1,000 sites, three reruns of the first check, 30 draws; and the small world of
the sixth review's finding 17: 120 sites, pumping that says nothing, a hint at the next three years, 25 draws, 40 places.
An interrupted run goes on where it stopped. Run: python src/protocol_trials/corrections_after_sixth_review.py"""
import sys,json,tempfile,warnings; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import importlib.util, numpy as np, scoring as X, scoring_worlds as W
from concurrent.futures import ProcessPoolExecutor, as_completed
spec=importlib.util.spec_from_file_location("two",Path(__file__).with_name("corrections_two_checks.py")); T=importlib.util.module_from_spec(spec); spec.loader.exec_module(T)
KEEP=Path(tempfile.gettempdir())/"corrections_after_sixth_review.json"; SMALL="small place of finding 17"
def one(a):
    w,s=a
    if w==SMALL: p=X.keep(W.place(s,120,truth="false",whole_block=True,start=(55,125),leak=.6,gaps=0.)); d=25
    else: p=X.keep(W.place(s,1000,whole_block=True,**{"start":(70,300),**T.WORLDS[w][1]})); d=30
    f=X.forecasts(p,d,with_R4=False); c=X.counts(p,f); run=lambda kind,m:[r["leads"] for r in X.rerun_leads(p,kind,range(m),draws=d)]
    return [w,s,dict(main=T.lead(f),once=run("pumping",3),lean=run("pumping lean",1),enough=c["go_ahead"],collapses=c["sites_that_collapse"])]
JOBS=[(SMALL,s) for s in range(17,57)]+[(w,300+s) for s in range(6) for w in T.WORLDS]
if __name__=="__main__":
    warnings.simplefilter("ignore"); R=json.loads(KEEP.read_text()) if KEEP.exists() else []; had={(w,s) for w,s,_ in R}
    with ProcessPoolExecutor() as ex:
        for f in as_completed([ex.submit(one,j) for j in JOBS if j not in had]): R.append(f.result()); KEEP.write_text(json.dumps(R))
    print("world | the tracker led both rivals | of these: first check fires, second fires, either, neither check passed nor fired | mean lead over the straight line: as corrected, first check, second check | counts would have sufficed | undeserved leads that passed both checks, with enough counts and without")
    chk=lambda v:X.rerun_check(np.array(v,float).reshape(-1,2))
    for w in [*T.WORLDS,SMALL]:
        x=[r for v,_,r in R if v==w]; r=[v for v in x if min(v["main"])>0]
        if not r: print(f"{w} | 0 of {len(x)}"); continue
        a=np.array([chk(v["once"])=="fired" for v in r]); b=np.array([chk(v["lean"])=="fired" for v in r]); ok=np.array([chk(v["once"])=="passed" and chk(v["lean"])=="passed" for v in r]); e=np.array([v["enough"] for v in r]); m=lambda k:np.nanmean([np.median(np.array(v[k]).reshape(-1,2)[:,1]) if len(v[k]) else np.nan for v in r])
        print(f"{w} | {len(r)} of {len(x)} | {a.sum()}, {b.sum()}, {(a|b).sum()}, {(~(a|b)&~ok).sum()} | {m('main'):+.3f}, {m('once'):+.3f}, {m('lean'):+.3f} | {e.sum()} | "+("-" if w[:4]=="true" else f"{(ok&e).sum()}, {(ok&~e).sum()}"))
