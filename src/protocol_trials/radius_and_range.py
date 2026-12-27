import numpy as np, sys, collections
from scipy.spatial.distance import cdist
g=np.random.default_rng(1)
ED=np.array([0,2,4,6,10,15,20,30,50.])
def field(xy,l,n,g): 
    if l==0: return g.standard_normal((len(xy),n))
    C=np.exp(-cdist(xy,xy)/l); return np.linalg.cholesky(C+1e-8*np.eye(len(xy)))@g.standard_normal((len(xy),n))
def rng_sim(l,T,reps=10,N=700):
    old=[];new=[];true=None
    for _ in range(reps):
        xy=g.uniform(0,1,(N,2))*[150,200]
        x=.3*g.standard_normal(T)+.5*(np.sqrt(.5)*field(xy,l,T,g)+np.sqrt(.5)*g.standard_normal((N,T)))+.2*np.diff(g.standard_normal((N,T+1)),axis=1)
        v=.25+.08; r=x-x.mean(0); 
        i,j=np.triu_indices(N,1); d=np.hypot(*(xy[i]-xy[j]).T); k=d<50; i,j,d=i[k],j[k],d[k]
        b=np.digitize(d,ED)-1; pr=(r[i]*r[j]).mean(1); s2=(r**2).mean()
        # old: whole-well resample; new: midpoint blocks of 25 miles
        mid=(xy[i]+xy[j])/2//25; blk=(mid[:,0]*100+mid[:,1]).astype(int); _,blk=np.unique(blk,return_inverse=True); nb=blk.max()+1
        S=np.zeros((nb,8));C=S.copy(); np.add.at(S,(blk,b),pr); np.add.at(C,(blk,b),1)
        w=g.multinomial(nb,np.full(nb,1/nb),400); q=(w@S)/np.maximum(w@C,1)/s2; hi=np.percentile(q,97.5,axis=0)
        W=g.multinomial(N,np.full(N,1/N),150); lo2=[];hi2=[]
        Q=np.empty((60,8))
        for a in range(60):
            ww=W[a][i]*W[a][j]; Q[a]=np.bincount(b,ww*pr,8)/np.maximum(np.bincount(b,ww,8),1)/s2
        L,H=np.percentile(Q,[2.5,97.5],axis=0); zero=(L<=0)&(H>=0)|(H<0)
        old.append(next((ED[a] for a in range(7) if zero[a] and zero[a+1]),50.))
        new.append(next((ED[a] for a in range(7) if (hi[a:]<.10).all()),50.))
    f=.125/(.25+.08)
    tr=0 if l==0 else max(0,-l*np.log(.1/f))
    return tr,collections.Counter(old),collections.Counter(new)
if sys.argv[1]=='range':
    for l in(0,5,15,30):
        for T in(8,20):
            t,o,n=rng_sim(l,T); print('field',l,'years',T,'true reach of 0.10: %.0f mi'%t,'| draft',dict(sorted(o.items())),'| revised',dict(sorted(n.items())),flush=True)
if sys.argv[1]=='radius':
    R=[1,1.5,2,3,4.]
    def one(bias,weather,Rt,N=500,T=8):
        xy=g.uniform(0,1,(N,2))*[100,110]; M=9000; p=g.uniform(-4,1.04,(M,2))*0+g.uniform(0,1,(M,2))*[108,118]-4
        base=g.lognormal(0,.7,M)*120
        anchors=g.uniform(0,1,(150,2))*[100,110]; w=field(anchors,20,T,g); ne=cdist(xy,anchors).argmin(1); pe=cdist(p,anchors).argmin(1)
        dry_w=w[ne]; dry_p=w[pe]
        q=base[:,None]*np.exp(.12*weather*dry_p+.2*g.standard_normal((M,T)))
        d=cdist(xy,p); S=np.clip(g.lognormal(np.log(.15),.25,N),.05,.3); Sh=S*np.exp(.25*g.standard_normal(N))*bias
        dens=[((d<=r)@q)/(np.pi*r*r*640) for r in R]
        tr=((d<=Rt)@q)/(np.pi*Rt*Rt*640)
        y=-tr/S[:,None]-.4*weather*dry_w+.2*np.diff(g.standard_normal((N,T+1)),axis=1)+.35*g.standard_normal((N,T))
        dm=lambda z:z-z.mean(1,keepdims=True)-z.mean(0)+z.mean()
        Y=dm(y); sq=(xy//16); _,s=np.unique(sq[:,0]*100+sq[:,1],return_inverse=True); ns=s.max()+1; fold=g.permutation(ns)%10
        def pick(E,null):
            m=E.mean(0); 
            if m.min()>=null.mean(): return 2.0,True
            b=m.argmin(); ws=np.stack([np.bincount(s,E[:,a]-E[:,b],ns) for a in range(5)],1); c=np.bincount(s,minlength=ns)
            B=g.multinomial(ns,np.full(ns,1/ns),300); se=((B@ws)/(B@c)[:,None]).std(0)
            return R[next(a for a in range(5) if m[a]-m[b]<=se[a]+1e-15)],False
        phys=np.stack([((Y-dm(-x/Sh[:,None]))**2).mean(1) for x in dens],1)
        fitd=[]
        for x in dens:
            X=dm(-x/1.); e=np.empty(N)
            for f in range(10):
                te=fold[s]==f; b=max(0,(X[~te]*Y[~te]).sum()/(X[~te]**2).sum()); e[te]=((Y[te]-b*X[te])**2).mean(1)
            fitd.append(e)
        nul=(Y**2).mean(1); return pick(phys,nul)[0],pick(np.stack(fitd,1),nul)[0]
    for Rt in(1.5,3.):
        for bias in(.6,1,1.6):
            for we in(0,1):
                r=[one(bias,we,Rt) for _ in range(25)]; print('true',Rt,'S estimate x',bias,'weather',we,'| draft',dict(sorted(collections.Counter(a for a,_ in r).items())),'| revised',dict(sorted(collections.Counter(b for _,b in r).items())),flush=True)
