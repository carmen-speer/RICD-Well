"""A better interval for a share from few squares (H2, H4). Made-up cases whose squares are alike inside.
percentile: whole squares resampled, the rule of the first drafts. new: secondary_rules.share_interval.
Run: python src/protocol_trials/share_intervals.py"""
import sys; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.special import ndtr,ndtri
import secondary_rules as s
def cases(g,K,p,rho,mean=2.):
    k=np.clip(1+g.poisson(np.exp(.7*g.standard_normal(K))*.8*(mean-1)),1,15); u=np.repeat(np.arange(K),k)
    return (np.sqrt(rho)*g.standard_normal(K)[u]+np.sqrt(1-rho)*g.standard_normal(len(u))<ndtri(p)).astype(float),u
def percentile(g,x,u):
    K=u.max()+1; W=g.multinomial(K,np.full(K,1/K),400); d=(W@np.bincount(u,x))/(W@np.bincount(u)); return np.quantile(d,[.025,.975])
if __name__=="__main__":
    print("squares | cases | alike inside | true share | holds the truth: percentile, new | wrongly says above half | names the right band | width: percentile, new")
    for K in (10,20,40,80):
        for rho in (.3,.8):
            for p in (.1,.25,.5,.7,.9):
                R=[]
                for r in range(600):
                    g=np.random.default_rng([K,int(10*rho),int(100*p),r]); x,u=cases(g,K,p,rho); a=percentile(g,x,u); b=s.share_interval(x,u)[1:]
                    right={.1:"low",.25:"medium",.5:"medium",.7:"high",.9:"high"}[p]; R.append([len(x)]+[v[0]<=p<=v[1] for v in (a,b)]+[v[0]>.5 for v in (a,b)]+[s.bands(*v)==[right] for v in (a,b)]+[v[1]-v[0] for v in (a,b)])
                m=np.mean(R,0); print(f"{K} | {m[0]:.0f} | {rho} | {p} | {m[1]:.2f} {m[2]:.2f} | {m[3]:.2f} {m[4]:.2f} | {m[5]:.2f} {m[6]:.2f} | {m[7]:.2f} {m[8]:.2f}")
