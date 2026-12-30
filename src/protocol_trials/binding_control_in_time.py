"""Control in time: the same blocks and the same limits, as if the order had come ten years earlier."""
import numpy as np, binding_inside_area as c
def trial(g,B,effect,wander,start=28,back=10):
    q,lim=c.area(g,B,2,start,effect,wander); b,d=c.stat(q,lim,start,0); b0,d0=c.stat(q,lim,start-back,0); cl=np.arange(B)//4; K=cl.max()+1; idx=[np.where(cl==k)[0] for k in range(K)]
    f=lambda i:(d[i][b[i]].mean()-d[i][~b[i]].mean())-(d0[i][b0[i]].mean()-d0[i][~b0[i]].mean())
    if min(b.sum(),(~b).sum(),b0.sum(),(~b0).sum())<5: return np.nan,np.nan
    boot=[f(np.concatenate([idx[k] for k in g.integers(0,K,K)])) for _ in range(200)]; return f(np.arange(B)),float(np.nanquantile(boot,.975)<0)
import warnings; warnings.simplefilter('ignore')
for w in (.08,.15):
    for B in (20,40,100): print(w,B,' '.join(f'{100*x[1]:5.0f} ({x[0]:+.2f})' for x in [np.nanmean([trial(np.random.default_rng([r,B,7]),B,e,w) for r in range(300)],0) for e in ('binds','everyone','nobody')]))
