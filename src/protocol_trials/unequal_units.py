"""H2 and H4: the interval of a share when units are very unequal (fourth and fifth reviews). Made-up units only.
old: independent cases read from the scatter between units alone. draft 9: never more than n^2/sum(n_j^2) of them. now: the same,
with each end drawn at 1.25% and not at 2.5%.
bounded: the bound that holds whatever the units hold, p -+ sqrt(log(80) sum(a_j^2)/2), a_j the unit's part of all cases.
Run: python src/protocol_trials/unequal_units.py"""
import sys; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np, secondary_rules as s
from scipy.special import ndtri
from scipy.stats import beta,binom,t as student
def old(x,u): keep=s.independent_cases; s.independent_cases=lambda n:np.sum(n); r=s.share_interval(x,u,.025)[1:]; s.independent_cases=keep; return r
def bounded(x,u): n=np.bincount(np.unique(u,return_inverse=True)[1]); r=(np.log(80)*((n/n.sum())**2).sum()/2)**.5; p=x.mean(); return max(0,p-r),min(1,p+r)
RULES=(old,lambda x,u:s.share_interval(x,u,.025)[1:],lambda x,u:s.share_interval(x,u)[1:],bounded)
def fixed(sizes,p):
    n=np.array(sizes); u=np.repeat(np.arange(len(n)),n); p=np.broadcast_to(p,len(n)); return lambda g:((g.random(len(n))<p)[u].astype(float),u,float((p*n).sum()/n.sum()))
def usual(K,p,rho=.8):
    def f(g): k=np.clip(1+g.poisson(np.exp(.7*g.standard_normal(K))*.8),1,15); u=np.repeat(np.arange(K),k); return (np.sqrt(rho)*g.standard_normal(K)[u]+np.sqrt(1-rho)*g.standard_normal(len(u))<ndtri(p)).astype(float),u,p
    return f
def lower(k,size,tail):
    """The lower end of share_interval for many worlds at once. k: cases saying yes in each unit, worlds by units; size: units."""
    n=size.sum(); K=len(size); p=k.sum(1)/n; most=s.independent_cases(size); var=K/(K-1)*((k-size*p[:,None])**2).sum(1)/n**2
    with np.errstate(all="ignore"): m=np.where((p>0)&(p<1)&(var>0),p*(1-p)/var*(student.ppf(1-tail,n-1)/student.ppf(1-tail,K-1))**2,most); m=np.minimum(m,most); return np.where(p>0,beta.ppf(tail,np.maximum(p*m,1e-12),(1-p)*m+1),0)
def false_majority(w,tail):
    """The exact chance of a false 'more than half' with M units of L cases left to chance, A units of a cases that always say yes and
    B of b cases that never do, the chance set so that exactly half of all cases are truly yes. -1: no such world."""
    M,L,A,a,B,b=w; p=((A*a+B*b+M*L)/2-A*a)/(M*L)
    if not 0<p<1 or A+B+M<20: return -1.
    j=np.arange(M+1); size=np.r_[np.full(A,a),np.full(B,b),np.full(M,L)].astype(float); k=np.stack([np.r_[np.full(A,a),np.zeros(B),np.full(i,L),np.zeros(M-i)] for i in j]); return float((binom.pmf(j,M,p)*(lower(k,size,tail)>.5)).sum())
def worst(tail,starts=20):
    """The worst world found: from the best of 400 at random, 1,500 small steps, each kept if it is no better a world; from many starts."""
    top=[]
    for r in range(starts):
        g=np.random.default_rng([r,46]); size=lambda c:int(np.exp(g.uniform(0,c))); draw=lambda:[int(g.integers(1,9)),size(6.5),int(g.integers(0,80)),size(4),int(g.integers(0,80)),size(4)]; w=max((draw() for _ in range(400)),key=lambda w:false_majority(w,tail)); v=false_majority(w,tail)
        for _ in range(1500):
            x=[int(round(c*np.exp(g.normal(0,.15))+g.integers(-2,3))) for c in w]; x[0]=w[0]+int(g.integers(-1,2)); x=[max(l,c) for l,c in zip((1,1,0,1,0,1),x)]; y=false_majority(x,tail)
            if y>=v: w,v=x,y
        top.append((v,w))
    return max(top)
if __name__=="__main__":
    print("units | true share | holds the truth: old, draft 9, now, bounded | says more than half | width")
    for name,f in [("1 of 100 cases, 19 of one",fixed([100]+[1]*19,.5)),("2 of 30, 30 of one",fixed([30]*2+[1]*30,.5)),("10 of 10, 40 of one",fixed([10]*10+[1]*40,.5)),("1 of 20, 40 of one",fixed([20]+[1]*40,.5)),
        ("4 of 20 a coin toss, 40 of two settled",fixed([20]*4+[2]*40,[.5]*4+[1.]*20+[0.]*20)),("3 of 15 likely, 55 of one unlikely",fixed([15]*3+[1]*55,[.8]*3+[.254545]*55))]+[(f"{K} of about two, alike inside",usual(K,p)) for K in (20,40,80) for p in (.1,.25,.5,.7,.8,.9)]:
        R=[]
        for r in range(1000):
            x,u,p=f(np.random.default_rng([r,45])); v=[q(x,u) for q in RULES]; R.append([p]+[a<=p+1e-9<=b+2e-9 for a,b in v]+[a>.5 for a,_ in v]+[b-a for a,b in v])
        m=np.mean(R,0); print(f"{name} | {m[0]:.2f} | "+" | ".join(" ".join(f"{x:.2f}" for x in m[i:i+4]) for i in (1,5,9)),flush=True)
    for tail in (.025,s.TAIL): v,w=worst(tail); print(f"worst world found with a true share of one half, each end at {tail:.2%}: a false 'more than half' in {v:.2%} ({w[0]} units of {w[1]} left to chance, {w[2]} of {w[3]} always yes, {w[4]} of {w[5]} never); the fifth review's world {false_majority([3,466,34,27,30,16],tail):.2%}; another met on the way {false_majority([3,268,92,8,103,5],tail):.2%}",flush=True)
