"""Main test by need: made-up wells. One standard against a standard for each need, and need fixed at the start against need read each year."""
import numpy as np
from sklearn.isotonic import IsotonicRegression
def floor(T,able):
    """Thickness where the share able falls to half of the share in the thickest quarter (the ruled definition)."""
    P=able[T>=np.quantile(T,.75)].mean(); f=IsotonicRegression(out_of_bounds='clip').fit(T,able); t=np.linspace(5,200,1951); ok=np.where(f.predict(t)>=P/2)[0]; return t[ok[0]] if len(ok) else np.nan
RATE=590/125
def run(g,nd=2000,N=1000,spread=.35):
    # drillers' wells: yield is the smaller of what the ground gives and what the farmer needed
    T=g.uniform(15,180,nd); c=590/50**2*np.exp(spread*g.standard_normal(nd)); acres=g.choice([60,125,250],nd,p=[.2,.65,.15]); want=RATE*acres*np.exp(.15*g.standard_normal(nd)+.15)
    Y=np.minimum(c*T**2,want)*np.exp(.1*g.standard_normal(nd)); H={a:floor(T,(Y>=RATE*a).astype(float)) for a in (60,125,250)}
    alone={a:floor(T[acres==a],(Y[acres==a]>=RATE*a).astype(float)) for a in (60,125,250)}
    # test sites
    a0=g.choice([60,125,250],N,p=[.2,.65,.15]); cs=590/50**2*np.exp(spread*g.standard_normal(N)); h0=g.uniform(40,150,N); h=np.maximum(h0-g.uniform(0,80,N),8)
    lost=cs*h**2<RATE*a0                                         # truth: can no longer do the full job it had at the start
    now=np.where(lost,np.minimum(a0,np.maximum(cs*h**2/RATE,20)),a0) # a farmer waters what the well can still serve
    near=np.array([60,125,250])[np.abs(np.log(now[:,None]/np.array([60,125,250]))).argmin(1)]
    f=lambda F,k:np.array([F[x] for x in k]); one=h<=H[125]; fixed=h<=f(alone,a0); shared=h<=f(H,a0); each=h<=f(alone,near)
    r=[]
    for z in (one,shared,fixed,each):
        r+=[np.mean(z!=lost),*[np.mean((z!=lost)[a0==k]) for k in (60,125,250)],np.mean(z[lost])]
    return r+[H[60],H[125],H[250],alone[60],alone[125],alone[250]]
R=np.array([run(np.random.default_rng(i)) for i in range(200)]); m=np.nanmean(R,0); s=np.nanstd(R,0)
print('rule | all sites wrong, 60, 125, 250 acres wrong | lost sites found')
for i,n in enumerate(('one standard for all','by need, all drillers wells','by need, own drillers wells','need re-read each year')): print(f'{n:30s}',np.round(m[5*i:5*i+5],2))
print('true typical floors 60,125,250:',[round(50*(a/125)**.5,1) for a in (60,125,250)]); print('floors, all wells   ',np.round(m[20:23],1),'+-',np.round(s[20:23],1)); print('floors, own wells   ',np.round(m[23:26],1),'+-',np.round(s[23:26],1))
