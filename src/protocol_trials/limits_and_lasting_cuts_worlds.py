"""H9's verdict at realistic counts, from the invented aquifers of the full simulation (three kinds of cut)."""
import sys,os; sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..'))
import numpy as np, well_divergence as D
from scipy.stats import rankdata
from multiprocessing import Pool
R=30
def sort_(y,s):
    r=rankdata(s); a=y==1; n1,n0=a.sum(),(~a).sum(); return (r[a].sum()-n1*(n1+1)/2)/(n1*n0)   # chance a collapse ranks higher, ties one half
if __name__=='__main__':
    data={a:[None]*R for a in D.ARMS}
    with Pool(2) as p:
        for a,r,x in p.imap_unordered(D.one,[(a,r) for a in D.ARMS for r in range(R)]): data[a][r]=x
    np.savez("h9.npz",**{f"{a}_{r}":x for a in D.ARMS for r,x in enumerate(data[a])})
    print('cut forecasts a world of 200:',{a:round(np.mean([x.shape[1] for x in data[a]])) for a in D.ARMS},'collapse share',{a:round(np.mean([x[0].mean() for x in data[a]]),2) for a in D.ARMS})
    J=lambda y,f:f[y==1].mean()-f[y==0].mean()
    print('share of unbound cuts that rebound, forecasts | scores above R7,R7L,tracker | also sorts better than dummy | dummy lead interval above zero | mean collapses')
    for share in (0,.25,.5,1.):
        for n in (100,300,1000,3000):
            g=np.random.default_rng([int(share*100),n]); T=[]
            for _ in range(200):
                parts=[]
                for a,w in zip(D.ARMS,(.5,.5*share,.5*(1-share))):
                    k=g.poisson(n*w)
                    if not k: continue
                    X=data[a][g.integers(R)]; Y=data[a][g.integers(R)]; X=np.concatenate([X,Y],1); parts.append(X[:,g.integers(0,X.shape[1],k)])
                X=np.concatenate(parts,1); y=X[0]
                if y.sum()<2: T.append((0,0,0,y.sum())); continue
                f=[J(y,X[1+v]) for v in range(5)]; s=[sort_(y,X[6+v]) for v in range(5)]
                L=[]
                for b in range(100):
                    i=g.integers(0,len(y),len(y)); 
                    if 0<y[i].sum()<len(i): L.append(sort_(y[i],X[6][i])-sort_(y[i],X[7][i]))
                T.append((f[0]>max(f[2:]),f[0]>max(f[2:]) and s[0]>s[1],np.quantile(L,.025)>0,y.sum()))
            print(share,n,np.round(np.mean(T,0),2))
