"""A floor for each site, calculated from its rock layers, and its contest with H*.

Design draft 27, ruling 2. Pooled results only; no single well's figure is shown.
Let z_c(h) be the feet of grade c (1 clay to 5 gravel, the Geological Survey's grades)
in the lowest h soaked feet above the rock. What the ground can give a well there is

    C(h) = h * sum over c of k_c z_c(h),     0 <= k_1 <= k_2 <= ... <= k_5,

since the flow to a well grows with how easily the soaked layers pass water and with how
far the level in the well can be drawn down, itself a share of h. A well over T soaked
feet reaches the yield standard with probability P * C(T)^b / (1 + C(T)^b), where P leaves
room for small pumps. The five k, b and P are learned from drillers' wells alone. A site's
floor is the smallest h with C(h) >= 1, where that probability is P/2, as for H*.
"""
from __future__ import annotations
import numpy as np
from scipy.optimize import minimize
from measured_floor import FULL_CIRCLE, GROUPS, LEAST_NEAR, LEAST_NEAR_TOWNS, MOST_WITHOUT_VALUE, SEED, floor, number, once, rows, standard

ROUNDS=10; LEAST_COVER=.80; BAND_FEET=15.; LEAD_POINTS=.10; RESAMPLES=2000; MOST_SHARE=1.02

def percentages(r):
    """Shares of the five grades in one layer; 'unknown' material counts as missing."""
    share=np.array([number(r[f"PERCENTAGE_CATEGORY_{c}"]) for c in range(1,6)])/100
    codes=[x.strip() for x in (r["LITHOLOGY_CODES"] or "").split(",")]
    parts=[number(x) for x in (r["LITHOLOGY_PERCENTAGES"] or "").split(",")]
    if "u" in codes and len(codes)==len(parts): share[2]-=sum(p for c,p in zip(codes,parts) if c=="u")/100
    share=np.where(np.isfinite(share),np.maximum(share,0),0)
    return share if share.sum()<=MOST_SHARE else np.zeros(5)          # shares that add up to more than the layer say nothing

def read_layers(path,wanted):
    out={}
    for r in rows(path):
        i=r["WELL_ID"].strip()
        if i in wanted:
            t,b=number(r["TOP_DEPTH"]),number(r["BOTTOM_DEPTH"])
            if b>t: out.setdefault(i,[]).append((t,b,percentages(r)))
    return out

def soaked(layers,level,rock):
    """Feet of each grade between the water level and the rock, missing feet filled in the
    proportions of the known ones; None if under 80% is known, or if the log contradicts itself."""
    z=np.zeros(5); clean=once(layers,level,rock) if rock>level else None
    if clean is None: return None
    for t,b,share in clean: z+=(b-t)*share*(share.sum()<=MOST_SHARE)
    return z*(rock-level)/z.sum() if z.sum()>=LEAST_COVER*(rock-level) else None

def unpack(x): return np.cumsum(np.exp(x[:5])),np.exp(x[5]),1/(1+np.exp(-x[6]))

def learn(Z,able,weight=None):
    """Maximum likelihood; a faint pull keeps an unseen grade from running away."""
    T=Z.sum(1); w=np.ones(len(T)) if weight is None else weight
    centre=np.log(np.array([.02,.05,.15,.3,.5])/np.median(T)**2)
    def cost(x):
        k,b,P=unpack(x); c=np.log(np.maximum(T*(Z@k),1e-300)); p=np.clip(P/(1+np.exp(-np.clip(b*c,-500,500))),1e-9,1-1e-9)
        return -np.sum(w*(able*np.log(p)+(1-able)*np.log1p(-p)))+.5*np.sum((x[:5]-centre)**2)/9+.5*(x[5]-1)**2/4
    fits=[minimize(cost,np.r_[centre+s,1.,g],method="L-BFGS-B",bounds=[(-40,5)]*5+[(-2,3),(-3,5)]) for s in (-1.,1.) for g in (0.,2.)]
    good=[f for f in fits if f.success and np.isfinite(f.fun)]
    return unpack(min(good,key=lambda f:f.fun).x) if good else None

def reaches(Z,k): return Z.sum(1)*(Z@k)>=1

def site_floor(layers,rock,k,step=.5):
    """Smallest h, in half feet, with C(h) >= 1; nan if not reached within the log, or if the layers just
    below that height are not known, since the line may then have been crossed lower down."""
    # C never falls as h grows, so a known height still below the line rules out every lower crossing.
    top=min((t for t,_,_ in layers),default=rock); known=True; deep=rock-top
    for h in np.unique(np.r_[np.arange(step,deep,step),deep]) if deep>0 else ():
        z=soaked(layers,rock-h,rock)
        if z is not None and h*(z@k)>=1: return float(h) if known else float("nan")
        known=z is not None
    return float("nan")

def contest(Z,gpm,town,standard=FULL_CIRCLE,resamples=RESAMPLES,source=None):
    """Ten rounds: learn from nine tenths of the townships, judge the wells of the tenth.

    The shared floor is learned in each round from `source`, every well that floor rests on (T, gpm, town), and the
    individual ones from the wells with layers, Z. Both judge the same wells with layers. Learned from those wells
    alone, the shared floor would not be the one that is used.
    The shared floor keeps its place unless the individual ones win. If neither errs less in the band than
    calling every well there able, or every one unable, `both_do_badly` returns the choice for ruling."""
    T=Z.sum(1); able=(gpm>=standard).astype(float); every=source or dict(T=T,gpm=gpm,town=town)
    T2,able2=every["T"],(every["gpm"]>=standard).astype(float); one=np.ones(len(T2)); H=floor(T2,able2,one)[0]
    names,both=np.unique(np.r_[town.astype(str),every["town"].astype(str)],return_inverse=True); at,at2=both[:len(T)],both[len(T):]
    r=np.random.default_rng([SEED,77]); rounds=r.permutation(np.arange(len(names))%ROUNDS); part,part2=rounds[at],rounds[at2]
    shared=np.zeros(len(T),bool); own=shared.copy(); near=shared.copy()
    for f in range(ROUNDS):
        out=part==f; fit=learn(Z[~out],able[~out])
        if fit is None: return dict(wells=len(T),evaluable=False,reason="the learning did not settle in every round",individual_floors_lead=False,both_do_badly=None)
        k=fit[0]
        rest=part2!=f; h=floor(T2[rest],able2[rest],one[rest])[0]
        shared[out]=T[out]>=h; near[out]=np.abs(T[out]-h)<=BAND_FEET; own[out]=reaches(Z[out],k)
    a=able==1; inband=len(np.unique(at[near]))
    if near.sum()<LEAST_NEAR or inband<LEAST_NEAR_TOWNS:
        return dict(wells=len(T),wells_near_the_floor=int(near.sum()),townships_near_the_floor=inband,evaluable=False,reason="too few wells or townships near the floor",individual_floors_lead=False,both_do_badly=None)
    gain=((shared!=a).astype(float)-(own!=a))*near
    s=np.bincount(at,gain,len(names)); n=np.bincount(at,near,len(names))
    draw=r.multinomial(len(names),np.full(len(names),1/len(names)),size=resamples)
    with np.errstate(invalid="ignore"): spread=(draw@s)/(draw@n)
    lost=float(np.isnan(spread).mean()); lo,hi=np.nanpercentile(spread,[2.5,97.5]); lead=s.sum()/n.sum()
    one,two=float((shared!=a)[near].mean()),float((own!=a)[near].mean()); same=float(min(a[near].mean(),1-a[near].mean()))
    bad=bool(min(one,two)>=same-1e-9); sure=lost<=MOST_WITHOUT_VALUE
    return dict(wells=len(T),wells_near_the_floor=int(near.sum()),townships=len(names),shared_floor_feet=round(H),
        evaluable=sure,resamples_without_a_value=round(lost,3),townships_near_the_floor=inband,errors_if_all_were_called_alike=round(same,3),both_do_badly=bad,
        errors_shared=round(one,3),errors_individual=round(two,3),
        fewer_errors=round(float(lead),3),interval=[round(float(lo),3),round(float(hi),3)],
        individual_floors_lead=bool(sure and not bad and lead>=LEAD_POINTS and lo>0))

def contests(Z,gpm,town,supported,resamples=RESAMPLES,source=None):
    """One contest for each group of need, on the same townships in the same rounds. Only a group that wins
    its own contest switches; errors are never pooled across groups. `supported`: {group: its floor, or None}, or the
    names of the groups with a floor. `source`: every well the shared floors rest on, without which there is no contest."""
    if source is None: raise ValueError("the wells that the shared floors rest on are missing")
    if isinstance(supported,dict): supported=[g for g,f in supported.items() if f is not None and np.isfinite(f) and f>0]
    if not set(supported)<=set(GROUPS): raise ValueError("unknown group of need")
    return {g:contest(Z,gpm,town,standard(a),resamples,source) if g in supported else dict(evaluable=False,reason="the group has no supported floor",individual_floors_lead=False,both_do_badly=None) for g,a in GROUPS.items()}
