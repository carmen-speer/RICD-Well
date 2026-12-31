"""The two checks of pumping corrections (protocol 4.5, ruled December 30) at 1,000 made-up sites with about 100 collapses,
repeated with the code of protocol draft 10.
First check: corrections undone once, with doubled ones reported beside it. Second: the lean of each kind of future turned round,
with the lean merely taken away reported beside it.
In a made-up world the true first reports are known, so that the first check is held against them, place by place.
True worlds: small, 1 first report in 10 later corrected, by about 12%; medium, 1 in 5, 20%; large, 3 in 10, 30%; huge, 6 in 10, 60%.
True, slow to tell: honest corrections that raise pumping where the site goes on to fall, a little or much. The second check may
take back a lead that was earned here: this shows its price.
False worlds, in which pumping says nothing and corrected reports hint at the future: toward the fall of the next three years,
that of the three years after, reaching the floor (strong and faint), by zeros put where the site falls less, and inside each
third of the fall alone, so that the thirds as wholes show nothing.
Run: python src/protocol_trials/corrections_two_checks.py [reruns]"""
import sys,json,tempfile,warnings; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np, scoring as X, scoring_worlds as W
from concurrent.futures import ProcessPoolExecutor, as_completed
SMALL=dict(wrong=(.1,.12)); FEW=dict(change=.1,windfall=.05); DRAWS=30; FIRST=300; F=dict(truth="unrelated",start=(55,200),**SMALL)
WORLDS={"true, small corrections":(8,SMALL),"true, medium corrections":(10,dict(FEW,wrong=(.2,.2),late=.015)),"true, large corrections":(12,dict(FEW,wrong=(.3,.3),late=.03)),"true, huge corrections":(12,dict(FEW,wrong=(.6,.6),late=.05)),
    "true, slow to tell, a little":(8,dict(SMALL,slow_truth=.2)),"true, slow to tell, much":(8,dict(SMALL,slow_truth=.5)),
    "false, hint at the next three years":(8,dict(F,leak=.7)),"false, hint at the three years after":(8,dict(F,leak=.7,hint="far")),"false, hint at the floor":(8,dict(F,leak=.4,hint="floor")),"false, faint hint at the floor":(12,dict(F,leak=.2,hint="floor")),
    "false, hint in zeros":(12,dict(F,leak=.9,hint="zeros")),"false, hint inside each third":(12,dict(F,leak=1.2,hint="inside"))}
def lead(f): L=X.leads(f); return [L["R7"][0]-L["R7"][1],L["R7L"][0]-L["R7L"][1]]
def first_reports(p,s,share,size,late):
    g=np.random.default_rng([s,99]); q=np.where(g.random(p.q.shape)<share,p.q*np.exp(g.normal(0,size,p.q.shape)),p.q); return np.where(g.random(q.shape)<late,np.nan,q)
def one(a):
    w,s,n=a; k=WORLDS[w][1]; p=X.keep(W.place(s,1000,whole_block=True,**{"start":(70,300),**k})); run=lambda kind,m:[r["leads"] for r in X.rerun_leads(p,kind,range(m),draws=DRAWS)]
    out=dict(world=w,place=s,main=lead(X.forecasts(p,DRAWS,with_R4=False)),once=run("pumping",n),lean=run("pumping lean",1),lean_once=run("pumping lean once",1))
    if "slow" in w: out["known"]=lead(X.forecasts(p,DRAWS,W.place(s,1000,whole_block=True,**{"start":(70,300),**k},first_reports=True),False))
    elif w[:4]=="true": out.update(doubled=run("pumping doubled",n),known=lead(X.forecasts(p,DRAWS,first_reports(p,s,*k["wrong"],k.get("late",0)),False)))
    return out
def show(R):
    print("world | places where the tracker led both rivals | mean lead over the straight line: corrected reports, true first reports, first check, doubled, second check, lean taken once | the tracker fails on the true first reports | fires: first check, second, either; beside: doubled, lean taken once | the two checks together against the true first reports, place by place: both fail, only a check, only the truth, neither")
    for w in WORLDS:
        r=[x for x in R if x["world"]==w and min(x["main"])>0]; N=sum(x["world"]==w for x in R)
        if not r: print(f"{w} | 0 of {N}"); continue
        v=lambda k:np.mean([np.median(np.array(x[k]).reshape(-1,2)[:,1]) for x in r]) if k in r[0] else np.nan; f=lambda k:np.array([X.rerun_check(np.array(x[k],float).reshape(-1,2))=="fired" if k in x else False for x in r]); a,b=f("once"),f("lean"); t=f("known"); true="known" in r[0]
        print(f"{w} | {len(r)} of {N} | "+", ".join("-" if np.isnan(v(k)) else f"{v(k):+.3f}" for k in ("main","known","once","doubled","lean","lean_once"))+f" | {t.sum() if true else '-'} | {a.sum()}, {b.sum()}, {(a|b).sum()}; {f('doubled').sum() if 'doubled' in r[0] else '-'}, {f('lean_once').sum()} | "+(f"{((a|b)&t).sum()}, {((a|b)&~t).sum()}, {(~(a|b)&t).sum()}, {(~(a|b)&~t).sum()}" if true else "-"))
def main():
    warnings.simplefilter("ignore"); n=int(sys.argv[1]) if len(sys.argv)>1 else 3; keep=Path(tempfile.gettempdir())/f"corrections_two_checks_draft_10_{n}.json"; R=json.loads(keep.read_text()) if keep.exists() else []; done={(r["world"],r["place"]) for r in R}      # an interrupted run goes on where it stopped
    with ProcessPoolExecutor() as ex:
        for f in as_completed([ex.submit(one,(w,FIRST+s,n)) for s in range(12) for w in WORLDS if s<WORLDS[w][0] and (w,FIRST+s) not in done]): R.append(f.result()); keep.write_text(json.dumps(R))
    print(f"places of 1,000 sites, {n} reruns with each version of the first check, {DRAWS} draws"); show(R)
if __name__=="__main__": main()
