import sys; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np, collections, pickle
from concurrent.futures import ProcessPoolExecutor
import final_rules as F
from well_worlds import generate,CENTRAL
T=range(8,30,2)
def job(a):
    arm,rep=a; i=F.ARMS.index(arm); w=generate(arm,CENTRAL,rep); g=np.random.default_rng([F.SEED,4,i,rep]); B=200
    q=F.rights(w,g,12,.25); tot=q.sum(1); h=w['h_obs']
    gone=F.pattern(w,g,q.shape,'mixed',.01); jan=g.random(h.shape)<.02
    late=np.where(g.random(B)<.2,g.integers(1,11,B),0); be=np.arange(h.shape[1])[None,:]<late[:,None]
    raw,full,_=F.fill(np.where(gone,np.nan,q)); hj=np.where(jan,np.nan,h)
    r2,f2,_=F.fill(np.where(gone|be[:,None,:-1],np.nan,q)); hf=np.where(be,np.nan,hj)
    k=(2,i,rep); go=lambda H,R,Q:F.forecasts(w,H,R,Q,k,T,200)
    return (arm,rep),dict(complete=go(h,tot,tot),reports=go(h,raw,full),reports_fit=go(h,full,full),januaries=go(hj,tot,tot),final=go(hf,r2,f2),final_fit=go(hf,f2,f2)),late
if __name__=='__main__':
    jobs=[(a,r) for r in range(100,102) for a in F.ARMS]
    with ProcessPoolExecutor(2) as ex: R=list(ex.map(job,jobs))
    pass
    for v in R[0][1]:
        s=0; by=collections.defaultdict(float); n=0
        for _,d,late in R:
            fl,y,m=d[v]; ok=np.isfinite(fl).all(0)&np.isfinite(y)
            c=np.stack([F.tally(x,y,ok).sum(0) for x in fl]); s=s+c; n+=ok.sum()
            for j,t in enumerate(T):
                key='8-11' if t<12 else '12-17' if t<18 else '18-29'
                by[key]=by[key]+np.stack([F.tally(x[:,[j]],y[:,[j]],ok[:,[j]]).sum(0) for x in fl])
        J=F.J(s); print(f"{v:12s} n {n:6d} tracker {J[0]:.3f} R7 {J[1]:.3f} line {J[2]:.3f} lead {J[0]-J[2]:+.4f} hits {s[0,0]/s[0,1]:.3f} fa {s[0,2]/s[0,3]:.4f} | lead by record", {k:round(float(F.J(x)[0]-F.J(x)[2]),3) for k,x in by.items()},flush=True)
