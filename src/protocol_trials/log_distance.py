"""How far may a neighbouring log be? Draft 4 of the protocol, section 4.4, against the rule of draft 5. Made-up ground only.
Run: python src/protocol_trials/log_distance.py"""
import collections,numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
STEPS=np.r_[np.arange(.5,6.01,.5),np.arange(7,20.1)]
def ground(g,n,reach,nugget,size=(100,100)):
    towns=g.uniform(0,1,(n//4+1,2))*size; xy=(towns[g.integers(0,len(towns),n)]+g.normal(0,3,(n,2)))
    z=np.sqrt(1-nugget)*(np.linalg.cholesky(np.exp(-cdist(xy,xy)/reach)+1e-8*np.eye(n))@g.standard_normal(n) if reach else g.standard_normal(n))+np.sqrt(nugget)*g.standard_normal(n)
    return xy,.15+.04*z
def predict(xy,v,train,test,lo,hi,k=5):
    """Mean of the nearest one to k training logs at distances above lo and up to hi."""
    D=cdist(xy[test],xy[train]); D[(D<=lo)|(D>hi)]=np.inf; i=np.argsort(D,1)[:,:k]; d=np.take_along_axis(D,i,1); ok=np.isfinite(d); n=ok.sum(1)
    return np.where(n>0,(np.where(ok,v[train][i],0)).sum(1)/np.maximum(n,1),np.nan)
def curves(xy,v,g):
    town=(xy//6).astype(int); _,t=np.unique(town,axis=0,return_inverse=True); t=t.ravel(); f=(g.permutation(t.max()+1)%10)[t]; E=np.full((2,len(STEPS),len(v)),np.nan); base=np.empty(len(v))
    for r in range(10):
        te=np.where(f==r)[0]; tr=np.where(f!=r)[0]; base[te]=(v[te]-v[tr].mean())**2
        for a,h in enumerate(STEPS):
            E[0,a,te]=(v[te]-predict(xy,v,tr,te,-1,h))**2; E[1,a,te]=(v[te]-predict(xy,v,tr,te,STEPS[a-1] if a else -1,h))**2
    return E,base
def choose(E,base):
    best=0.
    for a,h in enumerate(STEPS):
        ok=np.isfinite(E[a])
        if ok.sum()<20: continue          # too few tests at this distance to say anything
        if E[a][ok].mean()>=base[ok].mean(): break
        best=h
    return best
def far_error(v,xy,h,reach,nugget):
    """True mean squared error of the mean of five logs all at distance h, relative to the spread (1 = no better than the mean)."""
    c=(1-nugget)*np.exp(-h/reach) if reach else 0.; between=(1-nugget)*np.exp(-h*.8/reach) if reach else 0.
    return 1-2*c+(1/5+4/5*between)
import sys,numpy as np; sys.path.insert(0,str(__import__('pathlib').Path(__file__).resolve().parents[1]))
from measured_floor import rising
H=np.r_[0,STEPS]
def ratio(xy,v,g):
    town=(xy//6).astype(int); _,t=np.unique(town,axis=0,return_inverse=True); t=t.ravel(); f=(g.permutation(t.max()+1)%10)[t]; D=cdist(xy,xy); E=np.empty((len(H),len(v))); base=np.empty(len(v))
    for r in range(10):
        te=np.where(f==r)[0]; tr=np.where(f!=r)[0]; base[te]=(v[te]-v[tr].mean())**2; d=D[np.ix_(te,tr)]
        for a,h in enumerate(H):
            q=np.where(d<h,np.inf,d); i=np.argpartition(q,5,1)[:,:5]; assert np.isfinite(np.take_along_axis(q,i,1)).all(),'a hidden log was used'; E[a,te]=(v[te]-v[tr][i].mean(1))**2
    return E.mean(1)/base.mean()
def limit(R):
    s=rising(R,np.ones(len(R))); ok=np.flatnonzero(s<1); return H[ok[-1]] if len(ok) else -1.   # -1: not even the nearest logs help
def use(xy,v,D,far):
    """Error, over that of the regional mean, at sites whose nearest log is `far` away."""
    q=cdist(xy,xy); q[q<far]=np.inf; i=np.argsort(q,1)[:,:5]; near=np.take_along_axis(q,i,1)[:,0]
    p=np.where(near<=D,v[i].mean(1),v.mean()); return np.mean((v-p)**2)/v.var()
for reach,nug in ((0,0),(3,.3),(8,.3),(20,.3),(20,.7)):
    g=np.random.default_rng([8,int(reach),int(10*nug)]); L=[];G=[];C=[]; R0=[]
    for _ in range(20):
        xy,v=ground(g,900,reach,nug); R=ratio(xy,v,g); D=limit(R); E,b=curves(xy,v,g); d4=choose(E[0],b)
        L.append((d4,D)); R0.append(R); G.append([[use(xy,v,x,far) for far in (.3,3,8,15)] for x in (d4,D)])
    L=np.array(L); true=limit(np.mean(R0,0)); m=np.mean(G,0).round(2)
    print(f'ground alike over {reach} mi, own noise {nug}: true limit {true} | draft 4: {np.percentile(L[:,0],[10,50,90])} | new: {np.percentile(L[:,1],[10,50,90])} | error at sites with nearest log .3, 3, 8, 15 mi away: draft 4 {m[0]}, new {m[1]}',flush=True)
