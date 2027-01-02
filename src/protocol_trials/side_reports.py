"""The reports beside the verdict on whole made-up places of 1,000 sites, three where the balance of pumping and inflow holds and three
where pumping says nothing about the water, with 100 draws. Asked: do they run at full size, how much do the parts differ by luck, and
what do the runs with one thing changed show? An interrupted run goes on where it stopped. Run: python src/protocol_trials/side_reports.py"""
import sys,json,tempfile,time,warnings; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np, scoring as X, scoring_worlds as W, beside as B
KEEP=Path(tempfile.gettempdir())/"side_reports.json"; SPLITS=("pumping_read","changing_and_steady","filled_in_reports","periods")
def one(s,t):
    t0=time.time(); raw=W.place(s,1000,truth=t,start=(55,200),whole_block=True); sealed=X.stage_three(X.keep(raw),100); ready=B.opened(raw,sealed,True)
    if ready is None: return dict(seed=s,truth=t,counts=sealed["counts"],report=None)
    r=B.report(raw,sealed,wet=[(d,2015,2017) for d in range(3)],resamples=1000,trial=True,ready=ready); t1=time.time(); runs=[B.run(raw,sealed,k,v,1000,True,ready) for k,v in B.variants(raw).items()]
    return dict(seed=s,truth=t,counts=sealed["counts"],report=r,runs=runs,missing=B.missing_runs(runs,sealed),seconds=[t1-t0,time.time()-t1])
if __name__=="__main__":
    warnings.simplefilter("ignore"); done=json.loads(KEEP.read_text()) if KEEP.exists() else []; had={(d["seed"],d["truth"]) for d in done}
    for s in range(40,43):
        for t in ("balance","unrelated"):
            if (s,t) not in had: done.append(one(s,t)); KEEP.write_text(json.dumps(done))
    lead=lambda x:x.get("lead_over_R7L",{}).get("lead"); show=lambda v:" ".join("  -   " if x is None else f"{x:+.3f}" for x in v)
    print("lead over the straight line; three places where the balance holds | three where pumping says nothing")
    table={}
    for d in done:
        if d["report"] is None: print(f"seed {d['seed']}, {d['truth']}: the counts fall short, nothing is scored"); continue
        r=d["report"]; put=lambda k,x:table.setdefault(k,{}).setdefault(d["truth"],[]).append(x); put("all",lead(r["all"]))
        for k in SPLITS:
            for w,x in r[k].items(): put(f"{k.replace('_',' ')}: {w}",lead(x))
        for x in r["droughts"]: put(f"without the forecasts made in the drought of {x['first_year']}, division {x['division']}",lead(x["without_forecasts_made_in_it"])); put(f"without those that reach into the drought of {x['first_year']}, division {x['division']}",lead(x["without_forecasts_that_reach_into_it"]))
        put("lead over the margin-only version",r["versions_of_the_tracker"]["all"]["lead_over_margin only"]["lead"]); put("lead over the version that credits unexpected water",r["versions_of_the_tracker"]["all"]["lead_over_unexpected water credited"]["lead"])
        v=r["vanished_wells"]; put("vanished wells: lowest lead",v["lowest_and_highest"]["R7L"][0]); put("vanished wells: highest lead",v["lowest_and_highest"]["R7L"][1]); put("vanished wells: windows left unresolved",v["windows_left_unresolved"]); put("vanished wells: the scores survive (1 yes)",float(v["scores_survive"]))
        for x in d["runs"]: put("run "+x["run"],lead(x["result"])); put("run "+x["run"]+", common forecasts",lead(x["on_common_forecasts"]["this_run"]))
        put("seconds: report, five runs",sum(d["seconds"]))
    for k,v in table.items(): print(f"{k} | {show(v.get('balance',[]))} | {show(v.get('unrelated',[]))}")
