"""The scoring script on made-up places with whole histories, one where the theory's balance holds and one where pumping says
nothing about the water. The counts are not held to the requirement here, since 200 sites are too few for it.
Run: python src/protocol_trials/scoring_whole_chain.py"""
import sys,time,warnings; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np, scoring as X, scoring_worlds as W
from concurrent.futures import ProcessPoolExecutor
def one(a):
    s,t=a; t0=time.time(); p=X.keep(W.place(s,200,truth=t)); f=X.forecasts(p,150); c=X.counts(p,f); v=X.verdict(p,f,dict(c,go_ahead=True),resamples=500); q=v["comparators"]
    return t,[v["tracker"],q["R7"]["score"],q["R7L"]["score"],q["R5"]["score"],q["R4"]["score"],bool({"R7","R7L"}&set(v["fired"])),q["R7L"]["interval"][0]>0 and q["R7"]["interval"][0]>0,c["sites_that_collapse"],c["separate_events"]],time.time()-t0
def again(a):
    s,t,kind=a; p=X.keep(W.place(s,200,truth=t)); e=np.random.default_rng(s).normal(1,6,500); return t,kind,X.rerun_leads(p,kind,range(8),e,100)
if __name__=="__main__":
    warnings.simplefilter("ignore"); T=("balance","unrelated")
    with ProcessPoolExecutor() as ex:
        R=list(ex.map(one,[(s,t) for t in T for s in range(30)])); D=list(ex.map(again,[(s,t,k) for t in T for k in ("pumping","bedrock","bedrock by square") for s in range(3)]))
    print("world, 30 places | tracker, constant percentage, straight line, depletion nearby, memory of pumping | a rival fires | both leads clear their margin | sites that collapse, separate events")
    for t in T: m=np.mean([r[1] for r in R if r[0]==t],0); print(f"{t} | "+", ".join(f"{x:.3f}" for x in m[:5])+f" | {m[5]:.0%} | {m[6]:.0%} | {m[7]:.0f}, {m[8]:.0f}")
    print("world | what is disturbed | 8 reruns at each of 3 places: check of each place | median lead over the constant percentage, over the straight line")
    for t in T:
        for k in ("pumping","bedrock","bedrock by square"): x=[r[2] for r in D if r[:2]==(t,k)]; print(f"{t} | {k} | {', '.join(X.rerun_check(y) for y in x)} | "+", ".join(f"{v:+.3f}" for v in np.median(np.concatenate(x),0)))
