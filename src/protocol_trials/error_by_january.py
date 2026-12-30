"""Does it matter that each January carries its own measurement error? Made-up places of 600 sites where one January in four is
measured badly (1.5 feet, against 0.1). The same places are read three ways: one small error for all, the average for all, each
January its own. Run: python src/protocol_trials/error_by_january.py"""
import sys,warnings; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from dataclasses import replace
import numpy as np, scoring as X, scoring_worlds as W
from concurrent.futures import ProcessPoolExecutor
READ={"one small error for all":lambda e:.1,"the average for all":lambda e:float(np.sqrt((e**2).mean())),"each January its own":lambda e:e}
def one(a):
    t,s=a; p=X.keep(W.place(s,600,whole_block=True,truth=t,start=(60,220),poor=(.25,1.5))); out=[]
    for r in READ.values(): L=X.leads(X.forecasts(replace(p,sigma=r(p.sigma)),60,with_R4=False)); out.append([L["R7L"][0],L["R7"][0]-L["R7"][1],L["R7L"][0]-L["R7L"][1]])
    return t,out
def main():
    warnings.simplefilter("ignore")
    with ProcessPoolExecutor() as ex: R=list(ex.map(one,[(t,s) for t in ("balance","unrelated") for s in range(16)]))
    print("world, 16 places | how the errors are read | tracker | lead over the constant percentage, over the straight line | places where it scored above both")
    for t in ("balance","unrelated"):
        x=np.array([o for w,o in R if w==t])
        for k,r in enumerate(READ): print(f"{t} | {r} | {x[:,k,0].mean():.3f} | {x[:,k,1].mean():+.3f}, {x[:,k,2].mean():+.3f} | {(x[:,k,1:]>0).all(1).sum()}")
        d=x[:,2,0]-x[:,0,0]; print(f"{t} | each its own less one small error, tracker's score: {d.mean():+.4f}, standard error {d.std(ddof=1)/4:.4f}")
if __name__=="__main__": main()
