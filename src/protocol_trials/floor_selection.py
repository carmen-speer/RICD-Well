"""Can a floor confirm itself? The fall below the floor, on made-up wells (fourth review).
same wells: the rule of protocol draft 8, 20 wells below the floor whose share able, over whole townships drawn again, lies under the line.
other rounds: the rule since draft 9 (the_fall in src/measured_floor.py), which every township's own floor is learned without.
Run: python src/protocol_trials/floor_selection.py"""
import sys; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np, measured_floor as F
from scipy.special import ndtri
def same_wells(T,able,at,line=.5,seed=(0,)):
    H,P,_=F.floor(T,able,np.ones(len(T)),line); under=T<H; k=at.max()+1; w=np.random.default_rng(1).multinomial(k,np.full(k,1/k),200); a,b=np.bincount(at,under*able,k),np.bincount(at,under,k)
    with np.errstate(all="ignore"): low=(w@a)/(w@b)
    return bool(under.sum()>=20 and np.isfinite(low).mean()>=.975 and np.nanpercentile(low,97.5)<line*P),0,0
def world(g,n,towns,limits,rho,between,small=.4,bigger=0.):
    """limits: whether the ground limits a well. rho: how alike the pumps of a township are. between: share of wells whose thickness is the township's.
    bigger: how much larger pumps grow over thicker aquifer, for reasons of the farmer alone."""
    t=g.integers(0,towns,n); a=g.random(towns); T=15+165*np.clip(np.where(g.random(n)<between,a[t],g.random(n))+.03*g.standard_normal(n),0,1)
    z=rho**.5*g.standard_normal(towns)[t]+(1-rho)**.5*g.standard_normal(n); want=np.where(z>ndtri(small)-bigger*(T/100-1),800.,200.)
    if limits: want=np.minimum(want,590/50**2*np.exp(.35*g.standard_normal(n))*T**2)
    return dict(T=T,gpm=want*np.exp(.1*g.standard_normal(n)),town=t.astype(str).astype(object))
def two_kinds(g,thin,thick):
    """Townships of ten wells, thin or thick; pumps alike inside a township, large or small by the toss of a coin."""
    return dict(T=np.repeat([10.]*thin+[20.]*thick,10),gpm=np.repeat(np.where(g.random(thin+thick)<.5,800.,200.),10),town=np.repeat(np.arange(thin+thick),10).astype(str).astype(object))
def uneven(g,few,wells):
    """A few large townships on thin ground among many small ones; pumps alike inside a township, by the toss of a coin."""
    n=np.r_[np.full(few,wells),np.full(12,3),np.full(40,6)]; T=np.r_[np.full(few+12,10.),np.full(40,20.)]; t=np.repeat(np.arange(len(n)),n); return dict(T=T[t],gpm=np.where(g.random(len(n))<.5,800.,200.)[t],town=t.astype(str).astype(object))
def rate(make,sets):
    keep=F.the_fall; out=[]
    for rule in (same_wells,keep):
        F.the_fall=rule; out.append(np.mean([F.fit(make(np.random.default_rng([r,29])),590.,100)["supported"] for r in range(sets)]))
    F.the_fall=keep; return out
if __name__=="__main__":
    show=lambda name,r:print(name,"|",", ".join(f"{x:.1%}" for x in r),flush=True)
    print("world | floor called supported: same wells, other rounds")
    for a,b in ((4,26),(6,30),(10,40),(20,40)): show(f"no limit from the ground, {a} thin townships and {b} thick",rate(lambda g:two_kinds(g,a,b),400))
    for a,b in ((2,30),(3,20),(3,80),(4,40)): show(f"no limit from the ground, {a} thin townships of {b} wells, 12 of 3, and 40 thick ones of 6",rate(lambda g:uneven(g,a,b),400))
    for limits in (False,True):
        for n,k in ((1000,60),(1000,200),(3000,300)):
            for rho in (.3,.9):
                for between in (.5,1.): show(f"{'the ground limits' if limits else 'no limit from the ground'}, {n} wells, {k} townships, pumps alike {rho}, thickness by township {between:.0%}",rate(lambda g:world(g,n,k,limits,rho,between),40))
    for b in (.3,.6): show(f"no limit from the ground, but farmers buy larger pumps over thicker aquifer ({b})",rate(lambda g:world(g,3000,300,False,.3,.5,bigger=b),40))
