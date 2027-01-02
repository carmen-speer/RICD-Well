"""The full disturbed reruns on made-up places, split over many machines. No Kansas record is read.

  make    one machine builds each made-up place, runs stage 3 on it and writes both down: the place and its seal
  piece   one of many machines reads that file, checks that it gives the same seal, and computes its share of the reruns, one file for each
  twin    every one of a few machines computes the very same reruns, so that `join` can say whether machines agree
  join    puts the rows together, runs stage 4 on each place and writes the result

Why the place is built once: machines round the last decimal differently, and the seal refuses rows made from other inputs, be it by one digit.
An interrupted piece goes on where it stopped, since a rerun whose file is there already is passed over.

Two places of 1,000 sites each. "true": the level answers to pumping, and 1 first report in 5 is later corrected, by about 20%. "false": pumping says
nothing about the water, and corrected reports hint at the sites that go on to reach their floor, so that the tracker leads without having earned it.
Each is the first place, counted from 300, where the counts suffice and the tracker leads both trend rivals: without a lead there is nothing for the checks to question.
In both, no material yields just what the table says, and yields are read from made-up drillers' logs by src/ground.py, again in every bedrock rerun.
Run by .github/workflows/well_reruns.yml."""
from __future__ import annotations
import argparse, gzip, json, os, platform, sys, time, warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import fields, replace
from pathlib import Path
import numpy as np, scipy
import ground as G, scoring as X, scoring_worlds as W
from materials import ENTRIES

SITES=1000; LOGS_EACH=5; LAYER=10.; LAYERS=40; AT_ONCE=4; ROCK=(1.,6.,500)          # rock: mean and spread in feet of a log's rock less the map's, and how many such errors are at hand
WORLDS={"true":(301,dict(start=(70,300),change=.1,windfall=.05,wrong=(.2,.2),late=.015)),"false":(300,dict(start=(55,200),truth="unrelated",change=.1,windfall=.05,wrong=(.1,.12),leak=.4,hint="floor"))}          # number of the place, and what it is like
KINDS={**X.EXPECTED,**X.BESIDE}; TRIAL={k:1 if k.startswith(("materials","pumping lean")) else 2 for k in KINDS}
TWINS=(("true","pumping"),("true","bedrock"),("true","materials together"),("false","pumping"))          # the first rerun of each, on every twin
MACHINES=3          # twins; one that gave no rows is told, and never passed over

# ------------------------------------------------------------------ a place, and the file that carries it
def logs_of(number,xy,shares):
    """Five logs close to each site: layers of ten feet, each of one material, drawn by the shares of the materials at that site."""
    g=np.random.default_rng([number,31]); n=len(xy); at=np.repeat(np.arange(n),LOGS_EACH)
    return dict(xy=xy[at]+g.uniform(-.3,.3,(len(at),2)),year=np.full(len(at),1985),rock=np.full(len(at),LAYERS*LAYER),material=np.stack([g.choice(len(ENTRIES),LAYERS,p=shares[i]/shares[i].sum()) for i in at]))

def ground_from(p,logs):
    """Place.ground, worked out from the logs as it will be from real ones."""
    one=np.eye(len(ENTRIES)); grade=np.eye(5)[4]; m=logs["material"]; h=p["level"]-p["bed"][:,None]; first=np.isfinite(h).argmax(1)
    L=G.Logs(logs["xy"],logs["year"],logs["rock"],[[(LAYER*j,LAYER*(j+1),1.,one[v],grade) for j,v in enumerate(row)] for row in m],np.stack([np.bincount(row,minlength=len(ENTRIES))/len(row) for row in m]))
    return G.ground(p["xy"],L,h[np.arange(len(h)),first],int(p["first"])+np.arange(h.shape[1]),1.,.02,.05,p["floor"],p["since"])

def make(world,sites=SITES):
    """Everything that a place holds, as tables that a file can carry."""
    number,how=WORLDS[world]; p=W.place(number,sites,whole_block=True,ground_of="off",**how)
    t={f.name:getattr(p,f.name) for f in fields(p) if f.name not in ("points","copies","ground","rock_errors","table","left_out","droughts","s_mean","s_error","holds")}
    t.update({f"points_{k}":v for k,v in p.points.items()}); t["droughts"]=np.array(p.droughts,int).reshape(-1,3); t["rock_errors"]=np.random.default_rng([number,32]).normal(*ROCK)
    for c in p.copies: t.update({f"copy_{c.year}_{k}":getattr(c,k) for k in ("q","force","covered")})
    t.update({f"logs_{k}":v for k,v in logs_of(number,p.xy,p.holds[:,0]).items()}); return t

def place(t):
    """The place that these tables describe, on the one list of sites."""
    part=lambda s:{k[len(s):]:v for k,v in t.items() if k.startswith(s)}; years=sorted({int(k.split("_")[1]) for k in t if k.startswith("copy_")}); ground=ground_from(t,part("logs_")); own=ground(np.zeros(len(t["name"])))
    plain={f.name:t[f.name] if np.ndim(t[f.name]) else t[f.name].item() if isinstance(t[f.name],np.ndarray) else t[f.name] for f in fields(X.Place) if f.name in t and f.name!="droughts"}
    return X.keep(X.Place(**{**plain,"s_mean":own["s_mean"],"s_error":own["s_error"],"holds":own["holds"]},droughts=tuple(tuple(int(v) for v in d) for d in t["droughts"]),points=part("points_"),
        copies=tuple(X.Copy(y,**part(f"copy_{y}_")) for y in years),ground=ground))

def write(path,text):
    """Whole or not at all: a machine that stops halfway leaves no half file under the name."""
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True); half=path.with_name(path.name+f".{os.getpid()}.half"); half.write_bytes(text) if isinstance(text,bytes) else half.write_text(text); os.replace(half,path)

def make_all(out,worlds=tuple(WORLDS),sites=SITES,draws=X.DRAWS):
    for w in worlds:
        Path(out).mkdir(parents=True,exist_ok=True); np.savez_compressed(Path(out)/f"{w}.npz",**make(w,sites)); p=opened(out,w); write(Path(out)/f"{w}.json",json.dumps(X.stage_three(p,draws),indent=1))

def opened(folder,w):
    with np.load(Path(folder)/f"{w}.npz",allow_pickle=False) as z: return place({k:z[k] for k in z.files})
def seal(folder,w): return json.loads((Path(folder)/f"{w}.json").read_text())

# ------------------------------------------------------------------ who computes what
def asked(size): return dict(TRIAL if size=="trial" else KINDS)
def tasks(size,worlds,at_once=None):
    """Every rerun once, in small bundles."""
    b=at_once or (1 if size=="trial" else AT_ONCE); return [(w,k,tuple(range(a,min(a+b,n)))) for w in worlds for k,n in asked(size).items() for a in range(0,n,b)]
def file_of(out,w,kind,n): return Path(out)/f"{w}__{kind.replace(' ','_')}__{n:04d}.json"

HELD={}
def at_hand(folder,w):
    """The place, opened once in each process, and only if this machine gives it the seal that it was sent with."""
    if (str(folder),w) not in HELD:
        p,s=opened(folder,w),seal(folder,w)
        if X.fingerprint(p,s["draws"])!=s["inputs"]: raise ValueError(f"{w}: this machine gives the place another seal than the one it was sent with")
        HELD[(str(folder),w)]=(p,s)
    return HELD[(str(folder),w)]

def machine():
    """What may make one machine count differently from another."""
    cpu=platform.processor() or platform.machine()
    try: cpu=next((l.split(":")[1].strip() for l in Path("/proc/cpuinfo").read_text().splitlines() if l.startswith("model name")),cpu)
    except OSError: pass
    return f"{platform.machine()}, {cpu}"+"".join(f", {k}={os.environ[k]}" for k in ("NPY_DISABLE_CPU_FEATURES","OPENBLAS_CORETYPE") if os.environ.get(k))

def compute(folder,out,w,kind,which):
    warnings.simplefilter("ignore",RuntimeWarning); which=[n for n in which if not file_of(out,w,kind,n).exists()]
    if not which: return 0
    p,s=at_hand(folder,w); start=time.time(); rows=X.rerun_leads(p,kind,which,s["draws"])
    if [r["number"] for r in rows]!=which: raise ValueError(f"{w}, {kind}: {len(rows)} rows for {len(which)} reruns")
    for r in rows: write(file_of(out,w,kind,r["number"]),json.dumps(dict(world=w,row=r,machine=machine(),seconds=round((time.time()-start)/len(rows),1))))
    return len(rows)

def work(folder,out,jobs,processes=None):
    """All the jobs of one machine. One that fails does not stop the others; the machine then ends with an error, and what was finished is kept."""
    Path(out).mkdir(parents=True,exist_ok=True); failed=[]
    with ProcessPoolExecutor(processes) as ex:
        runs={ex.submit(compute,folder,out,*j):j for j in jobs}
        for f in as_completed(runs):
            try: print(runs[f],f.result(),"computed",flush=True)
            except Exception as e: failed.append((runs[f],repr(e))); print("FAILED",*failed[-1],flush=True)
    if failed: raise SystemExit(f"{len(failed)} of {len(jobs)} bundles failed")

# ------------------------------------------------------------------ putting together
def rows_in(folder):
    """{world: rows}, and what each file says of the machine. A file whose name and content differ stops the run."""
    out={}; about=[]
    for f in sorted(Path(folder).glob("*.json")):
        x=json.loads(f.read_text()); r=x["row"]
        if file_of(folder,x["world"],r["kind"],r["number"])!=f: raise ValueError(f"{f.name} holds another rerun than its name says")
        out.setdefault(x["world"],[]).append(r); about.append((x["world"],r["kind"],x["seconds"],x["machine"]))
    return out,about

def do_twins_agree(folders,machines=MACHINES):
    """Every figure of the same reruns, held against the first machine's: the same to the last digit, or where not."""
    sets=[]
    for f in sorted(map(str,folders)): x=rows_in(f); sets.append((sorted({m for *_,m in x[1]}),{(w,r["kind"],r["number"]):r for w,v in x[0].items() for r in v}))
    if len(sets)<2 or not sets[0][1]: return dict(agree=None,machines=[m for m,_ in sets],differ=[],reason="fewer than two machines to compare")
    want={(w,k,0) for w,k in TWINS if w in {a for a,_,_ in sets[0][1]}}; whole=len(sets)==machines and all(set(s)==want for _,s in sets); first=sets[0][1]; differ=[dict(rerun=list(k),machine=i,figure=n) for i,(_,s) in enumerate(sets) for k in sorted(set(first)&set(s)) for n in sorted(set(first[k])|set(s[k])) if json.dumps(first[k].get(n),sort_keys=True)!=json.dumps(s[k].get(n),sort_keys=True)]
    return dict(agree=whole and not differ,complete=whole,machines=[m for m,_ in sets],differ=differ)

def join(folder,pieces,twins,out,size,worlds,resamples=X.RESAMPLES):
    rows,about=rows_in(pieces); n=asked(size); missing={(w,k):n[k]-sum(r["kind"]==k for r in rows.get(w,[])) for w in worlds for k in n}; missing={f"{w}, {k}":v for (w,k),v in missing.items() if v}
    if missing or set(rows)!=set(worlds): raise SystemExit(f"rows are missing or were not asked for: {missing or sorted(rows)}")
    places={}
    for w in worlds:
        p,s=opened(folder,w),seal(folder,w); r=X.stage_four(p,s,rows[w],resamples,expected=n,trial=True); places[w]=dict(sites=len(p.name),seal=s,result=r,reruns={k:X.about_reruns(rows[w],k,m,s["inputs"]) for k,m in n.items()})          # read here as well, since stage 4 looks at no row where the counts do not suffice
    took={k:[round(float(np.median(v)),1),round(float(max(v)),1)] for k in n if (v:=[t for _,a,t,_ in about if a==k])}
    x=dict(what="made-up places; no Kansas record",size=size,reruns={k:int(v) for k,v in n.items()},python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,places=places,twins=do_twins_agree(twins),machines={m:sum(a==m for *_,a in about) for m in sorted({a for *_,a in about})},seconds_for_one_rerun_median_and_longest=took,hours_of_computing=round(sum(t for _,_,t,_ in about)/3600,2))
    write(Path(out)/f"reruns_{size}.json",json.dumps(x,indent=1)); write(Path(out)/f"reruns_{size}_rows.jsonl.gz",gzip.compress("".join(json.dumps(dict(world=w,**r))+"\n" for w in worlds for r in sorted(rows[w],key=lambda r:(r["kind"],r["number"]))).encode(),mtime=0)); show(x); return x

def show(x):
    print(f"{x['size']}: {x['hours_of_computing']} hours of computing; machines {x['machines']}"); print("the same reruns on several machines agree to the last digit:",x["twins"]["agree"],x["twins"]["differ"][:5])
    for w,v in x["places"].items():
        r=v["result"]; c=r["counts"]; print(f"{w} | {r['verdict']} | sites that collapse {c['sites_that_collapse']}, events {c['separate_events']}, enough: {c['go_ahead']}")
        if "checks" in r: print("   tracker",r["tracker"],"| leads",{k:q["lead"] for k,q in r["comparators"].items()},"| fired",r["fired"],"| not evaluable",r["not_evaluable"])
        for k,a in v["reruns"].items(): print(f"   {k}: {a['check']}",a.get("lower_medians",a.get("reason")),"share leading both",a.get("share_leading_both"))

def main():
    a=argparse.ArgumentParser(); a.add_argument("do",choices=("make","piece","twin","join")); a.add_argument("--size",choices=("trial","full"),default="trial"); a.add_argument("--worlds",default="both",choices=("both",*WORLDS)); a.add_argument("--index",type=int); a.add_argument("--of",type=int)
    for k in ("place","out","pieces","twins"): a.add_argument("--"+k)
    a=a.parse_args(); worlds=tuple(WORLDS) if a.worlds=="both" else (a.worlds,); warnings.simplefilter("ignore",RuntimeWarning); print(machine(),platform.python_version(),np.__version__,scipy.__version__,flush=True)
    if a.do=="make": make_all(a.out,worlds)
    if a.do=="piece":
        if not 0<=a.index<a.of: raise SystemExit("no such piece")
        work(a.place,a.out,tasks(a.size,worlds)[a.index::a.of])
    if a.do=="twin": work(a.place,a.out,[(w,k,(0,)) for w,k in TWINS if w in worlds])
    if a.do=="join": join(a.place,a.pieces,sorted(Path(a.twins).glob("*")),a.out,a.size,worlds)
if __name__=="__main__": main()
