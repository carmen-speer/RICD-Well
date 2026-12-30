"""H2 and H4: the interval of a share when units are very unequal (fourth review). Made-up units only.
old: independent cases read from the scatter between units alone. new: never more than n^2/sum(n_j^2) of them.
bounded: the bound that holds whatever the units hold, p -+ sqrt(log(80) sum(a_j^2)/2), a_j the unit's part of all cases.
Run: python src/protocol_trials/unequal_units.py"""
import sys; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np, secondary_rules as s
from scipy.special import ndtri
from scipy.stats import beta,binom,t as student
def old(x,u): keep=s.independent_cases; s.independent_cases=lambda n:np.sum(n); r=s.share_interval(x,u)[1:]; s.independent_cases=keep; return r
def bounded(x,u): n=np.bincount(np.unique(u,return_inverse=True)[1]); r=(np.log(80)*((n/n.sum())**2).sum()/2)**.5; p=x.mean(); return max(0,p-r),min(1,p+r)
RULES=(old,lambda x,u:s.share_interval(x,u)[1:],bounded)
def fixed(sizes,p):
    n=np.array(sizes); u=np.repeat(np.arange(len(n)),n); p=np.broadcast_to(p,len(n)); return lambda g:((g.random(len(n))<p)[u].astype(float),u,float((p*n).sum()/n.sum()))
def usual(K,p,rho=.8):
    def f(g): k=np.clip(1+g.poisson(np.exp(.7*g.standard_normal(K))*.8),1,15); u=np.repeat(np.arange(K),k); return (np.sqrt(rho)*g.standard_normal(K)[u]+np.sqrt(1-rho)*g.standard_normal(len(u))<ndtri(p)).astype(float),u,p
    return f
def worst():
    """The exact chance of a false 'more than half' for A units of L cases and M of one, all cases of a unit alike,
    over every split of a true share of one half between the two kinds."""
    out=[]
    for A in (1,2,3,4,6,10,20):
        for L in (2,3,5,10,20,50,100):
            for M in (10,19,30,60,120):
                if A+M<20: continue
                n=np.r_[np.full(A,L),np.ones(M)]; N=n.sum(); K=len(n); i,j=np.meshgrid(np.arange(A+1),np.arange(M+1),indexing="ij"); p=(i*L+j)/N; most=s.independent_cases(n)
                var=K/(K-1)*(i*(L*(1-p))**2+(A-i)*(L*p)**2+j*(1-p)**2+(M-j)*p**2)/N**2
                with np.errstate(all="ignore"): m=np.where((p>0)&(p<1),p*(1-p)/var*(student.ppf(.975,N-1)/student.ppf(.975,K-1))**2,most); m=np.minimum(m,most); lo=np.where(p>0,beta.ppf(.025,np.maximum(p*m,1e-12),(1-p)*m+1),0)
                w=A*L/N
                for a in np.linspace(0,1,41):
                    b=(.5-w*a)/(1-w)
                    if 0<=b<=1: out.append(((binom.pmf(i,A,a)*binom.pmf(j,M,b)*(lo>.5)).sum(),A,L,M,a,b))
    return sorted(out,reverse=True)
if __name__=="__main__":
    print("units | true share | holds the truth: old, new, bounded | says more than half | width")
    for name,f in [("1 of 100 cases, 19 of one",fixed([100]+[1]*19,.5)),("2 of 30, 30 of one",fixed([30]*2+[1]*30,.5)),("10 of 10, 40 of one",fixed([10]*10+[1]*40,.5)),("1 of 20, 40 of one",fixed([20]+[1]*40,.5)),
        ("4 of 20 a coin toss, 40 of two settled",fixed([20]*4+[2]*40,[.5]*4+[1.]*20+[0.]*20)),("3 of 15 likely, 55 of one unlikely",fixed([15]*3+[1]*55,[.8]*3+[.254545]*55))]+[(f"{K} of about two, alike inside",usual(K,p)) for K in (20,40,80) for p in (.1,.25,.5,.7,.8,.9)]:
        R=[]
        for r in range(1000):
            x,u,p=f(np.random.default_rng([r,45])); v=[q(x,u) for q in RULES]; R.append([p]+[a<=p+1e-9<=b+2e-9 for a,b in v]+[a>.5 for a,_ in v]+[b-a for a,b in v])
        m=np.mean(R,0); print(f"{name} | {m[0]:.2f} | "+" | ".join(" ".join(f"{x:.2f}" for x in m[i:i+3]) for i in (1,4,7)),flush=True)
    w=worst(); print(f"exact search over {len(w)} worlds with a true share of one half, 0.025 intended: worst chance of a false 'more than half' {w[0][0]:.3f} ({w[0][1]} units of {w[0][2]}, {w[0][3]} of one); above 0.025 in {np.mean([x[0]>.025 for x in w]):.2%} of worlds")
