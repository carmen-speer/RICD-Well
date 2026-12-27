import numpy as np,sys
from scipy.stats import norm
from scipy.spatial.distance import cdist
g=np.random.default_rng(3)
def make(xy,L,ne,share):
    N=len(xy)
    # collapses clustered round ne places; flags share a spatial field of reach l
    c=xy[g.choice(N,ne,False)]; d=cdist(xy,c).min(1); y=np.zeros((N,6),int)
    y[np.argsort(d+g.exponential(3,N))[:80]]=np.array([0,0,1,1,1,1])
    e=np.sqrt(share)*(L@g.standard_normal((N,2)))[:,None,:]+np.sqrt(1-share)*(np.sqrt(.5)*g.standard_normal((N,1,2))+np.sqrt(.5)*g.standard_normal((N,6,2)))
    a=e[...,0]; b=.7*e[...,0]+np.sqrt(.51)*e[...,1]
    pT=np.where(y==1,.62,.20); pR=np.where(y==1,.58,.20)
    return y,(a>norm.ppf(1-pT)),(b>norm.ppf(1-pR))
def J(c): return c[...,0]/c[...,1]-c[...,2]/c[...,3]
def run(l,ne,share,sides,reps=250,N=700):
    out={}
    for r in range(reps):
        xy=g.uniform(0,1,(N,2))*[150,200]; L=np.linalg.cholesky(np.exp(-cdist(xy,xy)/l)+1e-8*np.eye(N))
        y,a,b=make(xy,L,ne,share)
        cnt=lambda f:np.stack([(f&(y==1)).sum(1),(y==1).sum(1),(f&(y==0)).sum(1),(y==0).sum(1)],1).astype(float)
        ca,cb=cnt(a),cnt(b)
        for s in sides:
            iv=[];n=[]
            for ox,oy in((0,0),(.5,0),(0,.5),(.5,.5)):
                q=np.floor(xy/s+[ox,oy]); _,u=np.unique(q[:,0]*1000+q[:,1],return_inverse=True); m=u.max()+1; n.append(m)
                A=np.stack([np.bincount(u,ca[:,k],m) for k in range(4)],1);B=np.stack([np.bincount(u,cb[:,k],m) for k in range(4)],1)
                w=g.multinomial(m,np.full(m,1/m),400).astype(float)
                with np.errstate(all='ignore'): D=np.nan_to_num(J(w@A)-J(w@B))
                iv.append(np.percentile(D,[2.5,97.5]))
            iv=np.array(iv); wd=iv[np.argmax(iv[:,1]-iv[:,0])]; env=[iv[:,0].min(),iv[:,1].max()]
            o=out.setdefault(s,[[],[],[],[]]); t=.04
            o[0].append(iv[0][0]<=t<=iv[0][1]); o[1].append(wd[0]<=t<=wd[1]); o[2].append(env[0]<=t<=env[1]); o[3].append(np.mean(n))
    for s,o in out.items(): print(f'field reach {l} mi, {ne} places, shared {share}: side {s} mi, about {np.mean(o[3]):.0f} squares | one grid {np.mean(o[0]):.3f} widest {np.mean(o[1]):.3f} envelope {np.mean(o[2]):.3f}',flush=True)
for l,ne,sh in((5,20,.3),(15,20,.3),(30,20,.3),(15,8,.6)): run(l,ne,sh,(8,16,24,36,50))
