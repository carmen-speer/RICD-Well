"""Run Part A split over many machines, then join the pieces.

A piece is a whole cell: one world under one condition, all its repeats. Repeats are
worked in parallel and added up in order, so a cell equals the unsplit run exactly.
  python src/well_run.py shard --index 0 --of 60 --out pieces [--repeats 1]
  python src/well_run.py join --of 60 --pieces pieces [--repeats 1]
"""
from __future__ import annotations
import argparse, csv, gzip, json, os
from dataclasses import asdict
from multiprocessing import Pool
from pathlib import Path
from time import perf_counter
import numpy as np
import well_worlds as W
from well_model import jsonable, OUT, SEED, DRAWS

def cells(repeats=None):
    for settings in W.settings_grid():
        for arm in W.ARMS:
            n=W.REPEATS if settings==W.CENTRAL else W.SENSITIVITY_REPEATS
            yield settings,arm,repeats or n

def cost(cell):
    settings,arm,n=cell
    return n*(6 if settings==W.CENTRAL and arm in W.LENGTH_ARMS else 1)

def assign(of,repeats=None):
    """Largest first, each to the least loaded machine."""
    load=[0]*of; plan=[[] for _ in range(of)]
    for c in sorted(cells(repeats),key=cost,reverse=True):
        i=load.index(min(load)); plan[i].append(c); load[i]+=cost(c)
    return plan

def one(task):
    settings,arm,rep=task
    arms=("A9_gain","A9_fade") if arm=="A9_pair" else (arm,)
    recs=[W.evaluate(W.generate(a,settings,rep)) for a in arms]
    if len(recs)==2:
        for name in W.VERSIONS:
            if not np.array_equal(recs[0]["flags"][name],recs[1]["flags"][name],equal_nan=True):
                raise AssertionError("A9 paired forecast diverged")
    return arms,recs

def run_cell(cell,mapper):
    settings,arm,n=cell; aggs={}
    for arms,recs in mapper(one,((settings,arm,r) for r in range(n))):
        for a,rec in zip(arms,recs): W.accumulate(aggs.setdefault(a,W.new_agg()),rec)
    return [row for a in aggs for row in W.summarize(aggs[a],a,settings,n)]

def shard(a):
    out=Path(a.out); out.mkdir(parents=True,exist_ok=True); rows=[]; timing=[]
    with Pool(os.cpu_count()) as pool:
        for cell in assign(a.of,a.repeats)[a.index]:
            tick=perf_counter(); rows+=run_cell(cell,pool.imap)
            timing.append(dict(world=cell[1],**asdict(cell[0]),repeats=cell[2],seconds=perf_counter()-tick,cores=os.cpu_count()))
            print(timing[-1],flush=True)
    with gzip.open(out/f"piece_{a.index:03d}.json.gz","wt") as f: json.dump(jsonable(dict(rows=rows,timing=timing)),f)

def join(a):
    rows=[]; timing=[]
    for i in range(a.of):
        with gzip.open(Path(a.pieces)/f"piece_{i:03d}.json.gz","rt") as f: d=json.load(f)
        rows+=d["rows"]; timing+=d["timing"]
    order={(tuple(asdict(s).values()),arm):i for i,(s,arm,_) in enumerate(cells())}
    where=lambda r: order[(tuple(r[k] for k in asdict(W.CENTRAL)),"A9_pair" if r["world"].startswith("A9") else r["world"])]
    if sorted(map(where,timing))!=list(range(len(order))): raise SystemExit("a cell is missing or repeated")
    rows.sort(key=where); rows+=W.mix_h9(rows)
    trial=a.repeats is not None; name="well_worlds_trial" if trial else "well_worlds"
    full=sum(t["seconds"]*c[2]/t["repeats"] for t,c in zip(sorted(timing,key=where),cells()))
    head=dict(specification="Well simulation 0.3; design 12; C-CT 0.3",seed=SEED,numpy=np.__version__,trial=trial,
        blocks=W.BLOCKS,years=W.YEARS,draws=DRAWS,central_repeats=a.repeats or W.REPEATS,
        sensitivity_repeats=a.repeats or W.SENSITIVITY_REPEATS,rows=len(rows),
        machine_hours=sum(t["seconds"] for t in timing)/3600,estimated_full_machine_hours=full/3600,
        decisions={} if trial else W.decision_rows(rows),timing=timing)
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/(name+"_summary.json")).write_text(json.dumps(jsonable(head),indent=1))
    fields=sorted({k for r in rows for k in r})
    with gzip.open(OUT/(name+".csv.gz"),"wt",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader()
        for r in rows: w.writerow({k:json.dumps(jsonable(v)) if isinstance(v,(dict,list,tuple,np.ndarray)) else jsonable(v) for k,v in r.items()})
    print({k:v for k,v in head.items() if k!="timing"})

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__); p.add_argument("mode",choices=("shard","join"))
    p.add_argument("--index",type=int); p.add_argument("--of",type=int,required=True)
    p.add_argument("--repeats",type=int); p.add_argument("--out",default="pieces"); p.add_argument("--pieces",default="pieces")
    a=p.parse_args(); shard(a) if a.mode=="shard" else join(a)
