"""The rules of the secondary hypotheses as code: one place, used by the trials now and by the scoring later.
Nothing here reads a real record. The words are in protocols/well_annex_*.md, which govern."""
from __future__ import annotations
import numpy as np
from scipy.stats import beta, rankdata, t as student

# ------------------------------------------------ shares with an interval (H2, H4, the check of H7)
def merge(square,order=None):
    """Units of resampling: squares, joined where one decision answers for blocks in several of them."""
    unit=np.unique(np.asarray(square),return_inverse=True)[1].ravel()
    if order is None: return unit
    order=np.asarray(order)
    while True:
        old=unit.copy()
        for o in np.unique(order[order>=0]):                    # -1: no decision
            u=np.unique(unit[order==o]); unit[np.isin(unit,u)]=u[0]
        if np.array_equal(old,unit): return np.unique(unit,return_inverse=True)[1].ravel()

def share_interval(x,unit,level=.95):
    """A share and its interval, for few and unequal units. Never of zero width, even if every case agrees.

    The cases are worth as many independent ones as the scatter between units shows (never more than there
    are), and the exact interval for a share is taken for that number, widened for the small number of units.
    If every case agrees the scatter shows nothing, and each unit counts as one case."""
    x=np.asarray(x,float); unit=np.unique(unit,return_inverse=True)[1].ravel(); n=len(x); K=unit.max()+1 if n else 0
    if K<2: return (float(x.mean()) if n else np.nan),0.,1.
    p=x.mean(); size=np.bincount(unit); fewest=n**2/(size**2).sum()
    var=K/(K-1)*(np.bincount(unit,x-p)**2).sum()/n**2
    m=min(n,p*(1-p)/var) if 0<p<1 and var>0 else fewest
    a=(1-level)/2; m*=(student.ppf(1-a,n-1)/student.ppf(1-a,K-1))**2
    return float(p),float(beta.ppf(a,p*m,(1-p)*m+1)) if p>0 else 0.,float(beta.ppf(1-a,p*m+1,(1-p)*m)) if p<1 else 1.

def envelope(x,squares,order=None):
    """Lowest lower and highest upper end over the four grids; and the fewest units in any of them."""
    r=[]; k=[]
    for s in squares: u=merge(s,order); r.append(share_interval(x,u)); k.append(len(np.unique(u)))
    return r[0][0],min(a[1] for a in r),max(a[2] for a in r),min(k)

def bands(lo,hi):
    """Every band that the closed interval touches: below a quarter; a quarter to a half; above a half."""
    return [n for n,hit in (("low",lo<.25),("medium",lo<=.5 and hi>=.25),("high",hi>.5)) if hit]

def share_verdict(lo,hi,units,cases,least_units=20,least_cases=20):
    if units<least_units or cases<least_cases: return "described"
    return "supported" if lo>.5 else "counts against" if hi<.5 else "not yet known"

# ------------------------------------------------ H4
def low_use(Q,quarter=.25,run=5,known=10):
    """First five reported years in a row below a quarter of the level fixed just before them.

    Q: blocks by years, nan where a report is missing. The earlier level is the mean of the five highest
    of the known years before the run, at least ten of them, and does not move once the run has begun.
    Returns (first year of the run or -1, that level)."""
    Q=np.asarray(Q,float); first=np.full(len(Q),-1); level=np.full(len(Q),np.nan)
    for i,q in enumerate(Q):
        for s in range(known,Q.shape[1]-run+1):
            past=q[:s]; past=past[np.isfinite(past)]; now=q[s:s+run]
            if len(past)<known or not np.isfinite(now).all(): continue
            top=np.sort(past)[-5:].mean()
            if top>0 and (now<quarter*top).all(): first[i],level[i]=s,top; break
    return first,level

def still_low(Q,first,level,quarter=.25,run=5,lag=5):
    """Over the next five years: 1 use stayed below the quarter, 0 it came back, nan it cannot be told."""
    out=np.full(len(Q),np.nan)
    for i,s in enumerate(first):
        if s<0 or s+run+lag>Q.shape[1]: continue
        later=Q[i,s+run:s+run+lag]
        if (later[np.isfinite(later)]>=quarter*level[i]).any(): out[i]=0.
        elif np.isfinite(later).all(): out[i]=1.
    return out

def no_use(q,run=5):
    """First five years in a row reported as zero by one right that pumped before them; -1 if none."""
    out=np.full(len(q),-1)
    for i,x in enumerate(np.asarray(q,float)):
        for s in range(1,len(x)-run+1):
            if (x[s:s+run]==0).all() and (x[:s]>0).any(): out[i]=s; break
    return out

def h4_verdict(first,second):
    """Each: (lower end, upper end, units, cases). Both must lie above half; either below half counts against."""
    v=[share_verdict(*a) for a in (first,second)]
    if "described" in v: return "described"
    return "counts against" if "counts against" in v else "supported" if v==["supported"]*2 else "not yet known"

# ------------------------------------------------ direction and size, reported apart (H7, H9)
def h7_verdict(lo,hi):
    """lo, hi: interval of the difference of logarithms, tight less loose. ln 0.9 is a fall of 10%."""
    down=hi<0; no_ten=lo>np.log(.9)
    return {(True,True):"supported in direction; a fall of 10% or more is excluded",(True,False):"supported",
            (False,True):"counts against a fall of 10% or more; direction not shown",(False,False):"not yet known"}[bool(down),bool(no_ten)]
def h9_verdict(lo,hi):
    """lo, hi: interval of the share rebounding, unheld less held."""
    up=lo>0; no_ten=hi<.10
    return {(True,True):"supported in direction; a difference of 10 points or more is excluded",(True,False):"supported",
            (False,True):"counts against a difference of 10 points or more; direction not shown",(False,False):"not yet known"}[bool(up),bool(no_ten)]

def held_against(early,recent):
    """H2 and H5: the use a lowered limit is held against, the larger of the early and the recent mean before the signal.
    Early use alone overlooks a real cut where use had grown, and recent use alone one where wells had weakened."""
    return np.where(np.isfinite(early)&np.isfinite(recent),np.maximum(early,recent),np.nan)

TIGHT=1.10; PRESSED=(.90,1.10)
def h7_groups(limit,before):
    """Tight where the limit is at or below 110% of recent use, loose above it."""
    return np.asarray(limit)<=TIGHT*np.asarray(before)
def pressed(limit,after,tight):
    """Tight-limit places whose use over the five years from the order averages between 90 and 110% of the limit,
    both ends included. A place far above its limit is not held by it."""
    after,limit=np.asarray(after,float),np.asarray(limit,float)
    return ((after>=PRESSED[0]*limit-1e-9)&(after<=PRESSED[1]*limit+1e-9))[tight]

# ------------------------------------------------ H9: does the limit sort better than caution?
def ranked_above(y,score):
    """Chance that a block that collapses is ranked above one that does not, a tie counting one half."""
    r=rankdata(score); a=np.asarray(y)==1; n1,n0=a.sum(),(~a).sum(); return (r[a].sum()-n1*(n1+1)/2)/(n1*n0) if n1 and n0 else np.nan

def lost_against(unheld,held):
    """Both groups with every block lost from view counted against the prediction. The verdict of support rests on these.
    Values 1 rebounded, 0 did not, nan lost (ran dry, stopped, or no reports)."""
    return np.where(np.isnan(unheld),0.,unheld),np.where(np.isnan(held),1.,held)
