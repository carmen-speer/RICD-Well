"""The materials of the published table (data/specific_yield_by_material.csv) and one draw of each one's own value.

Protocol 4.4: nobody measured what a material yields in Kansas, only the lowest, middle and highest value of the samples in the table.
If fine sand yields less than the table says, it does so at every site that holds it. Each draw therefore gives every material one
value, and all sites, years and reruns read the same one. Codes that stand for the same line of the table (sand, fine to coarse sand)
have the same value and range there, and so take the same draw.
  the values drawn   a beta distribution on the range from lowest to highest whose mean is the table's value; its two exponents add up to
                     WEIGHT, the usual choice for a range with a middle value (PERT). Every line of the table allows it."""
from __future__ import annotations
import csv
from pathlib import Path
import numpy as np

TABLE=Path(__file__).resolve().parents[1]/"data/specific_yield_by_material.csv"; WEIGHT=6.

def read_table():
    """{code: entry} and the entries (value, lowest, highest) as shares of the ground, in the order of the table."""
    entry={}; line={}
    with open(TABLE,newline="") as f:
        for r in csv.DictReader(f):
            if not r["specific_yield_percent"].strip(): continue             # no value: such ground is filled in from the known ground
            v=tuple(round(float(r[k])/100,6) for k in ("specific_yield_percent","low","high"))
            if not 0<=v[1]<v[0]<v[2]<=1: raise ValueError(f"{r['code']}: the value does not lie inside its range")
            entry[r["code"].strip()]=line.setdefault(v,len(line))
    return entry,np.array(list(line))

CODE,ENTRIES=read_table(); VALUE=ENTRIES[:,0]

def exponents():
    m,a,b=ENTRIES.T; p=WEIGHT*(m-a)/(b-a); return p,WEIGHT-p

def drawn(draws,stream):
    """Entries by draws. Each entry has a random stream of its own, named by its value and range, so that a change to one leaves the others."""
    p,q=exponents(); return np.stack([a+(b-a)*stream("material",f"{m:g} {a:g} {b:g}").beta(p[i],q[i],draws) for i,(m,a,b) in enumerate(ENTRIES)])

def shares_of(codes,parts):
    """One layer of a log: the known share of it, and the share of each entry; the same reading as make_logs.layer."""
    from measured_floor import number
    out=np.zeros(len(ENTRIES)); c=[x.strip() for x in (codes or "").split(",")]; p=[number(x) for x in (parts or "").split(",")]
    if len(c)!=len(p) or not np.isfinite(p).all() or min(p)<0 or sum(p)<=0: return 0.,out
    for x,w in zip(c,np.array(p)/max(sum(p),100.)):
        if x in CODE: out[CODE[x]]+=w
    return float(out.sum()),out
