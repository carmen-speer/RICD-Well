"""The materials of the published table (data/specific_yield_by_material.csv) and one draw of each one's own value.

Protocol 4.4: nobody measured what a material yields in Kansas, only the lowest, middle and highest value of the samples in the table.
If fine sand yields less than the table says, it does so at every site that holds it. Each draw therefore gives every material one
value, and all sites, years and reruns read the same one. The column `line` names the line of the table that a code stands for. Codes of
one line (sand, fine to coarse sand) take the same draw; lines that happen to hold equal numbers stay apart.
  the values drawn   a provisional prior and no measured spread: a beta distribution on the range from lowest to highest whose mean is the
                     table's value, its two exponents adding up to WEIGHT. The range is that of the samples, taken here as the bounds.
                     How far the lead hangs on this choice is asked by reruns with WIDE exponents and with values that move TOGETHER."""
from __future__ import annotations
import csv
from pathlib import Path
import numpy as np
from scipy.stats import beta, norm

TABLE=Path(__file__).resolve().parents[1]/"data/specific_yield_by_material.csv"; WEIGHT=6.
WIDE=2.; TOGETHER=.5                                     # for the reruns beside the verdict: values nearer the ends of their ranges; the correlation of the materials with one another

def read_table():
    """{code: entry}, the names of the lines, and the entries (value, lowest, highest) as shares of the ground, in the order of the table."""
    entry={}; line={}; values={}
    with open(TABLE,newline="") as f:
        for r in csv.DictReader(f):
            if not r["specific_yield_percent"].strip(): continue             # no value: such ground is filled in from the known ground
            v=tuple(round(float(r[k])/100,6) for k in ("specific_yield_percent","low","high")); w=r["line"].strip()
            if not w: raise ValueError(f"{r['code']}: a value without the name of its line")
            if not 0<=v[1]<v[0]<v[2]<=1: raise ValueError(f"{r['code']}: the value does not lie inside its range")
            if values.setdefault(w,v)!=v: raise ValueError(f"{r['code']}: two sets of values under the line {w}")
            entry[r["code"].strip()]=line.setdefault(w,len(line))
    return entry,tuple(line),np.array([values[w] for w in line])

CODE,LINES,ENTRIES=read_table(); VALUE=ENTRIES[:,0]

def exponents(weight=None):
    m,a,b=ENTRIES.T; w=WEIGHT if weight is None else weight; p=w*(m-a)/(b-a); return p,w-p

def drawn(draws,stream,weight=None,together=0.):
    """Entries by draws. Each line of the table has a random stream of its own, by its name, so that a change to one leaves the others. A rerun with another
    table hands in one stream for all lines instead, which then follows the order of the table.
    together: how far the materials lean the same way, as the correlation of the normal scores behind the draws; each keeps its own mean and range."""
    p,q=exponents(weight); m,a,b=ENTRIES.T
    if not together: return np.stack([a[i]+(b[i]-a[i])*stream("material",w).beta(p[i],q[i],draws) for i,w in enumerate(LINES)])
    common=stream("material","all lines").standard_normal(draws); z=np.stack([np.sqrt(together)*common+np.sqrt(1-together)*stream("material",w).standard_normal(draws) for w in LINES])
    return a[:,None]+(b-a)[:,None]*beta.ppf(norm.cdf(z),p[:,None],q[:,None])

def shares_of(codes,parts):
    """One layer of a log: the known share of it, and the share of each entry; the same reading as make_logs.layer."""
    from measured_floor import number
    out=np.zeros(len(ENTRIES)); c=[x.strip() for x in (codes or "").split(",")]; p=[number(x) for x in (parts or "").split(",")]
    if len(c)!=len(p) or not np.isfinite(p).all() or min(p)<0 or sum(p)<=0: return 0.,out
    for x,w in zip(c,np.array(p)/max(sum(p),100.)):
        if x in CODE: out[CODE[x]]+=w
    return float(out.sum()),out
