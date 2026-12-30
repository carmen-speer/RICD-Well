import numpy as np
from scipy.stats import rankdata
z=np.load('h9.npz'); A=('A3','A4','A5'); data={a:np.concatenate([z[f'{a}_{r}'] for r in range(30)],1) for a in A}
def so(y,s):
    r=rankdata(s); a=y==1; n1,n0=a.sum(),(~a).sum(); return (r[a].sum()-n1*(n1+1)/2)/(n1*n0)
J=lambda y,f:f[y==1].mean()-f[y==0].mean()
print('rebound share, forecasts | design rule | and sorts better than dummy | interval against dummy above 0 | collapses')
for sh in (0,.1,.25,.5,1.):
    for n in (100,300,1000,3000):
        g=np.random.default_rng([int(sh*100),n,1]); T=[]
        for _ in range(250):
            X=np.concatenate([data[a][:,g.integers(0,data[a].shape[1],g.poisson(n*w))] for a,w in zip(A,(.5,.5*sh,.5*(1-sh)))],1); y=X[0]
            if y.sum()<2: T.append((0,0,0,y.sum())); continue
            f=[J(y,X[1+v]) for v in range(5)]; L=[]
            for b in range(200):
                i=g.integers(0,len(y),len(y))
                if 0<y[i].sum()<len(i): L.append(so(y[i],X[6][i])-so(y[i],X[7][i]))
            T.append((f[0]>max(f[2:]),f[0]>max(f[2:]) and so(y,X[6])>so(y,X[7]),np.quantile(L,.025)>0,y.sum()))
        print(sh,n,np.round(np.mean(T,0),2))
# direct reading: do cuts with no limit behind them rebound more often than bound ones?
from math import comb
print('direct: unbound against bound cuts, share rebounding within five years; support %')
for n in (20,40,80,160):
    out=[]
    for pu,pb in ((.1,.1),(.3,.3),(.3,.1),(.5,.1)):
        g=np.random.default_rng(n); c=0
        for _ in range(400):
            k=n//4; e=lambda p:np.clip(p+.0+.15*g.standard_normal(k),0,1); u=g.binomial(4,e(pu)); b=g.binomial(4,e(pb)); d=[(u[g.integers(0,k,k)].mean()-b[g.integers(0,k,k)].mean()) for _ in range(200)]; c+=np.quantile(d,.025)>0
        out.append(f'{pu}/{pb}: {c/4:.0f}')
    print(n,'each |',' '.join(out))
