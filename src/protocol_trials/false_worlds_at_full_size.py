"""How often does the tracker win by luck where pumping says nothing about the water? Forty made-up places of 1,000 sites.
Run: python src/protocol_trials/false_worlds_at_full_size.py"""
import sys,warnings; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np, scoring as X, scoring_worlds as W
from concurrent.futures import ProcessPoolExecutor
def one(s):
    p=X.keep(W.place(s,1000,whole_block=True,truth="unrelated",start=(55,200))); L=X.leads(X.forecasts(p,60,with_R4=False)); e=X.interval(p.xy,p.side,{k:[L[k][2],L[k][3]] for k in ("R7","R7L")},1000)
    return [L[k][0]-L[k][1] for k in ("R7","R7L")]+[all(e[k]["ends"][0]>0 for k in e)]
if __name__=="__main__":
    warnings.simplefilter("ignore")
    with ProcessPoolExecutor() as ex: R=np.array(list(ex.map(one,range(400,440))))
    m,s=R[:,:2].mean(0),R[:,:2].std(0,ddof=1); print("40 places | lead over the constant percentage, over the straight line: mean, spread between places | led both rivals | both leads clear their margin")
    print(f"unrelated | {m[0]:+.3f}, {m[1]:+.3f}; {s[0]:.3f}, {s[1]:.3f} | {int((R[:,:2]>0).all(1).sum())} of 40 | {int(R[:,2].sum())}")
