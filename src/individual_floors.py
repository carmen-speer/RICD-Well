"""A floor for each site, calculated from its rock layers, and its contest with H*.

Design draft 21, ruling 2. Pooled results only; no single well's figure is shown.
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
from measured_floor import FULL_CIRCLE, SEED, floor, number, rows

ROUNDS=10; LEAST_COVER=.80; BAND_FEET=15.; LEAD_POINTS=.10; RESAMPLES=2000

def percentages(r):
    """Shares of the five grades in one layer; 'unknown' material counts as missing."""
    share=np.array([number(r[f"PERCENTAGE_CATEGORY_{c}"]) for c in range(1,6)])/100
    codes=[x.strip() for x in (r["LITHOLOGY_CODES"] or "").split(",")]
    parts=[number(x) for x in (r["LITHOLOGY_PERCENTAGES"] or "").split(",")]
    if "u" in codes and len(codes)==len(parts): share[2]-=sum(p for c,p in zip(codes,parts) if c=="u")/100
    return np.where(np.isfinite(share),np.maximum(share,0),0)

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
    proportions of the known ones; None if under 80% is known."""
    z=np.zeros(5)
    for t,b,share in layers: z+=max(0.,min(b,rock)-max(t,level))*share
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
    return unpack(min(fits,key=lambda f:f.fun).x)

def reaches(Z,k): return Z.sum(1)*(Z@k)>=1

def site_floor(layers,rock,k,step=.5):
    """Smallest h, in half feet, with C(h) >= 1; nan if not reached within the log."""
    top=min((t for t,_,_ in layers),default=rock)
    for h in np.arange(step,rock-top+step/2,step):
        z=soaked(layers,rock-h,rock)
        if z is not None and h*(z@k)>=1: return float(h)
    return float("nan")

def contest(Z,gpm,town,standard=FULL_CIRCLE,resamples=RESAMPLES):
    """Ten rounds: learn from nine tenths of the townships, judge the wells of the tenth."""
    T=Z.sum(1); able=(gpm>=standard).astype(float); one=np.ones(len(T)); H=floor(T,able,one)[0]
    names,at=np.unique(town.astype(str),return_inverse=True)
    r=np.random.default_rng([SEED,77]); part=r.permutation(np.arange(len(names))%ROUNDS)[at]
    shared=np.zeros(len(T),bool); own=shared.copy(); near=shared.copy()
    for f in range(ROUNDS):
        out=part==f; k,_,_=learn(Z[~out],able[~out])
        h=floor(T[~out],able[~out],one[~out])[0]
        shared[out]=T[out]>=h; near[out]=np.abs(T[out]-h)<=BAND_FEET; own[out]=reaches(Z[out],k)
    a=able==1
    gain=((shared!=a).astype(float)-(own!=a))*near
    s=np.bincount(at,gain,len(names)); n=np.bincount(at,near,len(names))
    draw=r.multinomial(len(names),np.full(len(names),1/len(names)),size=resamples)
    with np.errstate(invalid="ignore"): spread=(draw@s)/(draw@n)
    lo,hi=np.nanpercentile(spread,[2.5,97.5]); lead=s.sum()/max(n.sum(),1)
    return dict(wells=len(T),wells_near_the_floor=int(near.sum()),townships=len(names),shared_floor_feet=round(H),
        errors_shared=round(float((shared!=a)[near].mean()),3),errors_individual=round(float((own!=a)[near].mean()),3),
        fewer_errors=round(float(lead),3),interval=[round(float(lo),3),round(float(hi),3)],
        individual_floors_lead=bool(lead>=LEAD_POINTS and lo>0))
