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

TAIL=.0125
def share_interval(x,unit,tail=TAIL):
    """A share and its approximate 95% interval, for few and unequal units. Never of zero width, even if every case agrees.

    The cases are worth as many independent ones as the scatter between units shows, but never more than the
    sizes of the units allow, n^2 / sum(n_j^2). One unit with most of the cases pulls the share to itself, so
    the scatter then looks small and says nothing about how alike its cases are. The interval for a share is
    taken for that number of cases, widened for the small number of units. Each end is drawn at 1.25% and not at
    2.5%, since large units that differ from the small ones let a true half pass as a majority more often than
    intended: at 2.5% in up to 4.8% of draws in the worst world found, at 1.25% in no more than 2.5%
    (src/protocol_trials/unequal_units.py). It rests on units that are independent of one another."""
    x=np.asarray(x,float); unit=np.unique(unit,return_inverse=True)[1].ravel(); n=len(x); K=unit.max()+1 if n else 0
    if K<2: return (float(x.mean()) if n else np.nan),0.,1.
    p=x.mean(); size=np.bincount(unit); most=independent_cases(size); a=tail
    var=K/(K-1)*(np.bincount(unit,x-p)**2).sum()/n**2
    m=p*(1-p)/var*(student.ppf(1-a,n-1)/student.ppf(1-a,K-1))**2 if 0<p<1 and var>0 else most
    m=min(m,most)
    return float(p),float(beta.ppf(a,p*m,(1-p)*m+1)) if p>0 else 0.,float(beta.ppf(1-a,p*m+1,(1-p)*m)) if p<1 else 1.

def independent_cases(size):
    """The most independent cases that units of these sizes can be worth if the cases of a unit are alike."""
    size=np.asarray(size,float); return size.sum()**2/(size**2).sum()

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
def reported(Q):
    """Use as reported; a figure below zero or without end is no report."""
    Q=np.asarray(Q,float); return np.where(np.isfinite(Q)&(Q>=0),Q,np.nan)

def low_use(Q,quarter=.25,run=5,known=10):
    """First five reported years in a row below a quarter of the level fixed just before them.

    Q: blocks by years, nan where a report is missing; a negative figure is no report. The earlier level is the mean of the five highest
    of the known years before the run, at least ten of them, and does not move once the run has begun.
    Returns (first year of the run or -1, that level)."""
    Q=reported(Q); first=np.full(len(Q),-1); level=np.full(len(Q),np.nan)
    for i,q in enumerate(Q):
        for s in range(known,Q.shape[1]-run+1):
            past=q[:s]; past=past[np.isfinite(past)]; now=q[s:s+run]
            if len(past)<known or not np.isfinite(now).all(): continue
            top=np.sort(past)[-5:].mean()
            if top>0 and (now<quarter*top).all(): first[i],level[i]=s,top; break
    return first,level

def still_low(Q,first,level,quarter=.25,run=5,lag=5):
    """Over the next five years: 1 use stayed below the quarter, 0 it came back, nan it cannot be told."""
    Q=reported(Q); out=np.full(len(Q),np.nan)
    for i,s in enumerate(first):
        if s<0 or s+run+lag>Q.shape[1]: continue
        later=Q[i,s+run:s+run+lag]
        if (later[np.isfinite(later)]>=quarter*level[i]).any(): out[i]=0.
        elif np.isfinite(later).all(): out[i]=1.
    return out

def no_use(q,run=5):
    """First five years in a row reported as zero by one right that pumped before them; -1 if none."""
    out=np.full(len(q),-1)
    for i,x in enumerate(reported(q)):
        for s in range(1,len(x)-run+1):
            if (x[s:s+run]==0).all() and (x[:s]>0).any(): out[i]=s; break
    return out

def still_listed(active,original):
    """H4: is a place still active? At least half of the rights active when the run began are still listed.

    active: places by rights, 1 listed as active, 0 not, nan unknown; original: rights active when the run began.
    Returns (answer or nan where the unknown ones decide it, answer if all unknown were ended, if all were active)."""
    a=np.asarray(active,float); o=np.asarray(original,bool); n=o.sum(1); yes=((a==1)&o).sum(1); lost=(np.isnan(a)&o).sum(1)
    with np.errstate(invalid="ignore",divide="ignore"): low,high=np.where(n>0,yes/n>=.5,np.nan),np.where(n>0,(yes+lost)/n>=.5,np.nan)
    return np.where(low==high,low,np.nan),low,high

def h4_verdict(first,second):
    """The least evidence is judged first, for each count; without it in both, the whole is described.
    Each: (lower end, upper end, units, cases). Both must lie above half; either below half counts against."""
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
    """lo: lower end of the difference (share rebounding, unheld less held) with every lost block counted against the
    prediction. hi: upper end with every lost block counted for it. Support needs the first above zero; only the
    second can rule out a difference of 10 points. Without lost blocks both come from the same interval."""
    up=lo>0; no_ten=hi<.10
    return {(True,True):"supported in direction; a difference of 10 points or more is excluded",(True,False):"supported",
            (False,True):"counts against a difference of 10 points or more; direction not shown",(False,False):"not yet known"}[bool(up),bool(no_ten)]

def held_against(early,recent):
    """H2 and H5: the use a lowered limit is held against, the larger of the early and the recent mean before the signal.
    Early use alone overlooks a real cut where use had grown, and recent use alone one where wells had weakened."""
    return np.where(np.isfinite(early)&np.isfinite(recent),np.maximum(early,recent),np.nan)

def difference(answer,side,cell,unit,g,draws=2000,most_undefined=.025):
    """H5: share answered, near (side True) less far, inside each cell (body and group of need), averaged by the near cases.

    Cells without cases on both sides are left out. Whole units are drawn; a draw in which a cell lacks a side has
    no value, and is never read as an answer of zero. Returns (difference, lower, upper, share of draws without a value)."""
    y=np.asarray(answer,float); side=np.asarray(side,bool); cell=np.unique(cell,return_inverse=True)[1].ravel(); unit=np.unique(unit,return_inverse=True)[1].ravel(); K=unit.max()+1
    use=[c for c in range(cell.max()+1) if side[cell==c].any() and (~side[cell==c]).any()]
    if not use: return np.nan,np.nan,np.nan,1.
    W=np.vstack([np.ones(K),g.multinomial(K,np.full(K,1/K),draws)]); near=np.array([(side&(cell==c)).sum() for c in use],float); total=np.zeros(len(W))
    for c,n in zip(use,near):
        for s,sign in ((side,1),(~side,-1)):
            m=(cell==c)&s; a,b=np.bincount(unit[m],y[m],K),np.bincount(unit[m],minlength=K)
            with np.errstate(invalid="ignore",divide="ignore"): total+=sign*n/near.sum()*(W@a)/(W@b)
    d=total[1:]; lost=float(np.isnan(d).mean())
    lo,hi=np.nanpercentile(d,[2.5,97.5]) if lost<=most_undefined else (np.nan,np.nan)
    return float(total[0]),float(lo),float(hi),lost

def h2_verdict(larger,early,recent):
    """Each a verdict of share_verdict, with a cut held against the larger use, early use, recent use. The larger decides,
    unless one of the two taken alone says the very opposite. That happens where farms had shrunk by choice and
    officials only took back water nobody used: held against old use, it looks like an answer."""
    if {larger,early,recent}>={"supported","counts against"}: return "not yet known: depends on the use a cut is held against"
    return larger

def h5_verdict(larger,early,recent):
    """Each: (lower, upper) end of near less far, with a cut held against the larger use, early use, recent use.
    The larger decides. Support also needs the upper end below zero under each use taken alone: a difference that
    comes only from which use is read, as where farms on one side had shrunk by choice, is no weaker response."""
    if not np.isfinite([*larger]).all(): return "described"
    if larger[1]<0: return "supported" if all(np.isfinite(x[1]) and x[1]<0 for x in (early,recent)) else "not yet known: depends on the use a cut is held against"
    return "counts against" if larger[0]>0 else "not yet known"

def yardsticks(*answers):
    """H2 and H5: said beside the verdict, which it never changes. answers: what each of the three uses gives by itself."""
    return "the same whichever use a cut is held against" if len(set(answers))==1 else "differs with the use a cut is held against"

TIGHT=1.10; PRESSED=(.90,1.10)
def h7_groups(limit,before):
    """1 tight: the limit is at or below 110% of recent use. 0 loose: above it. nan: limit or use not known, or zero."""
    limit,before=np.asarray(limit,float),np.asarray(before,float); known=np.isfinite(limit)&np.isfinite(before)&(limit>0)&(before>0)
    return np.where(known,limit<=TIGHT*before,np.nan)
def pressed(limit,after,tight):
    """For each tight-limit place, 1 if its use over the five years from the order averages between 90 and 110% of the
    limit, both ends included, 0 if not, nan if its use is not known. A place far above its limit is not held by it.
    The claim needs more than half of them pressed with every unknown one counted as not."""
    after,limit,t=np.asarray(after,float),np.asarray(limit,float),np.asarray(tight,float)==1
    known=np.isfinite(after)&(after>=0)&np.isfinite(limit)&(limit>0); after,limit=(np.where(known,v,1.) for v in (after,limit))
    return np.where(known,(after>=PRESSED[0]*limit-1e-9)&(after<=PRESSED[1]*limit+1e-9),np.nan)[t]
def share_pressed(p):
    """(share with unknown places counted as not pressed, share among the known, known, all)."""
    p=np.asarray(p,float); k=np.isfinite(p); return (float(np.nansum(p)/len(p)) if len(p) else np.nan,float(p[k].mean()) if k.any() else np.nan,int(k.sum()),len(p))

# ------------------------------------------------ H9: does the limit sort better than caution?
def risk(margins):
    """Risk score of each forecast: less the median, over the draws, of the lowest projected margin above the floor, so
    that a higher score means more danger. margins: forecasts by draws by years. A draw with a gap in it counts for
    nothing, and with fewer than half of the draws left there is no score."""
    m=np.asarray(margins,float); whole=np.isfinite(m).all(-1); low=np.where(whole,np.where(np.isfinite(m),m,0).min(-1),np.nan); enough=whole.mean(-1)>=.5
    out=np.full(len(m),np.nan)
    for i in np.flatnonzero(enough): out[i]=-np.nanmedian(low[i])
    return out

def ranked_above(y,score):
    """Chance that a block that collapses is ranked above one that does not, a tie counting one half. score: risk, higher
    is worse. Blocks without a known outcome (1 or 0) or a score take no part."""
    y,score=np.asarray(y,float),np.asarray(score,float); k=np.isfinite(score)&((y==0)|(y==1)); y,score=y[k],score[k]
    r=rankdata(score); a=y==1; n1,n0=a.sum(),(~a).sum(); return (r[a].sum()-n1*(n1+1)/2)/(n1*n0) if n1 and n0 else np.nan

def ranked_gain(y,first,second):
    """How much better the first score ranks than the second, on the very same blocks: those with a known outcome and both
    scores. Ranked each on its own blocks, two scores that agree wherever both exist would seem to differ.
    Returns (gain, first, second, blocks)."""
    y,a,b=(np.asarray(v,float) for v in (y,first,second)); k=np.isfinite(a)&np.isfinite(b)&((y==0)|(y==1)); p,q=ranked_above(y[k],a[k]),ranked_above(y[k],b[k]); return p-q,p,q,int(k.sum())

def lost_against(unheld,held):
    """Both groups with every block lost from view counted against the prediction. The verdict of support rests on these.
    Values 1 rebounded, 0 did not, nan lost (ran dry, stopped, or no reports)."""
    return np.where(np.isnan(unheld),0.,unheld),np.where(np.isnan(held),1.,held)
def lost_for(unheld,held):
    """The same with every lost block counted for the prediction: the most the difference could be."""
    return np.where(np.isnan(unheld),1.,unheld),np.where(np.isnan(held),0.,held)

# ------------------------------------------------ the reciprocal group
def reciprocal_verdict(survivors,everyone,enough):
    """survivors: lower end of the share of pairs, wells still on record alone; everyone: the same with every lost pair
    counted against the prediction (the two are equal if none is lost). A few losses all on one side are enough to
    make a difference where there is none, so the first alone speaks only for the wells that stayed on record."""
    if not enough: return "described"
    return "supported" if min(survivors,everyone)>.5 else "supported among wells still on record" if survivors>.5 else "not yet known"
