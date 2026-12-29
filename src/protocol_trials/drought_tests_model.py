"""The drought-survival tests of the annex (H8) on invented wells under the real rainfall record.
Units: feet of water level; volumes are divided by S*A throughout. No real level, pumping or yield is read."""
import csv
from math import erf
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve()
R=next(p/'data/rainfall/kansas_division_precipitation.csv' for p in HERE.parents if (p/'data/rainfall').is_dir())
D={}
for r in csv.DictReader(open(R)): D.setdefault(r['division_name'],{})[int(r['year'])]=float(r['precipitation_inches'])
NAMES=['Southwest','West Central','Northwest','South Central','Central']
YRS=np.arange(1901,2026); P=np.array([[D[n][y] for y in YRS] for n in NAMES]); B=P[:,:100]
MEAN=B.mean(1); T3=np.quantile(B,1/3,axis=1); T5=np.quantile(B,.2,axis=1)
Y0=1990; LAST=2085; NY=LAST-Y0; SIDE=30.
def droughts(p,y0):
    """Runs of driest-third years holding a driest-fifth year, as (division, first year, last year)."""
    out=[]
    for d in range(5):
        dry=p[d]<=T3[d]; i=0
        while i<p.shape[1]:
            if dry[i]:
                j=i
                while j+1<p.shape[1] and dry[j+1]: j+=1
                if (p[d,i:j+1]<=T5[d]).any() and j+1<p.shape[1]: out.append((d,i+y0,j+y0))
                i=j+1
            else: i+=1
    return out
def rain(g):
    p=P[:,YRS>=Y0]
    while p.shape[1]<NY:
        a=g.integers(0,len(YRS)-15); p=np.c_[p,P[:,a:a+15]]
    return p[:,:NY]
cdf=np.vectorize(lambda z:.5*(1+erf(z/2**.5)))
def world(g,N,mmax=250.,persist=1.,tau=.5,serr=.25,sigma=.2,r_lo=-.5,r_hi=1.5,loss=.5,swap=False,tied=0.):
    """persist: share of a site's own baseline drift that carries through a drought; the rest is another site's.
    swap: in a drought and the year after, pumping and net inflow are both those of another site of the division.
    tied: correlation of a site's starting margin with its path (thin margins sink faster)."""
    p=rain(g); s_div=1-p/MEAN[:,None]; dr=droughts(p,Y0)
    div=np.arange(N)*5//N; cl=np.arange(N)//8; nc=cl.max()+1
    # clusters of eight at random places; each division is 60 miles wide per 1,000 sites and 100 deep
    w=60*N/1000; cx=(div[::8][:nc]+g.random(nc))*w; cy=100*g.random(nc)
    xy=np.c_[cx[cl]+g.uniform(-5,5,N),cy[cl]+g.uniform(-5,5,N)]
    U=lambda a,b:a+(b-a)*cdf(.3**.5*g.standard_normal(nc)[cl]+.7**.5*g.standard_normal(N))
    E=U(.2,1.5); Q=np.minimum(4,E*U(.7,3.)); r=g.uniform(r_lo,r_hi,N); s=s_div[div]
    u=tau*(.5**.5*g.standard_normal((nc,NY))[cl]+.5**.5*g.standard_normal((N,NY)))
    pump=Q[:,None]*np.exp(r[:,None]*s+.1*g.standard_normal((N,NY)))
    inflow=E[:,None]*(1-loss*s)+u
    for d,a,b in dr:
        k=np.where(div==d)[0]
        if swap:
            Y=np.arange(a-Y0,min(b-Y0+2,NY)); o=k[g.permutation(len(k))]
            pump[np.ix_(k,Y)]=pump[np.ix_(o,Y)]; inflow[np.ix_(k,Y)]=inflow[np.ix_(o,Y)]
        elif persist<1:
            Y=np.arange(a-Y0,b-Y0+1); o=k[g.permutation(len(k))]
            inflow[np.ix_(k,Y)]+=((1-persist)*((E-Q)[o]-(E-Q)[k]))[:,None]
    m0=g.uniform(0,mmax,N)
    if tied:
        rank=lambda v:v.argsort().argsort()
        mix=tied*(rank(E-Q)/N-.5)+(1-tied**2)**.5*(g.random(N)-.5); m0=np.sort(m0)[rank(mix)]
    h=np.c_[np.zeros(N),np.cumsum(inflow-pump,1)]+m0[:,None]
    return dict(H=h+sigma*g.standard_normal(h.shape),q=pump*np.exp(-serr*g.standard_normal(N))[:,None],s_div=s_div,
                rain=p,div=div,xy=xy,dr=dr)
def squares(xy,k):
    """Square of each site on grid k (0 plain, 1 east, 2 north, 3 both shifted by half a side)."""
    q=np.floor((xy+np.array([k%2,k//2])*SIDE/2)/SIDE).astype(int); return np.unique(q,axis=0,return_inverse=True)[1].ravel()
def low_point(M,path,drain):
    """Smallest over j=1..n of the larger of M(j), M(j+1); the last January added by the path alone."""
    n=drain.shape[1]; j=np.arange(1,n+1); m=M[:,None]+j*path[:,None]-np.cumsum(drain,1); m=np.c_[m,m[:,-1]+path]
    return np.maximum(m[:,:-1],m[:,1:]).min(1)
def cases(w):
    """One record per drought and division, in order of start: arrays over the sites that enter."""
    H,q,sd,p=w['H'],w['q'],w['s_div'],w['rain']; low=(H[:,:-1]<=0)&(H[:,1:]<=0); first=np.where(low.any(1),low.argmax(1),9999); out=[]
    for d,a,b in sorted(w['dr'],key=lambda x:(x[1],x[0])):
        t=a-Y0; e=b-Y0
        if a<1998 or e+7>=H.shape[1]: continue
        k=np.where((w['div']==d)&(first>=t)&(H[:,t]>0))[0]
        if not len(k): continue
        s=sd[d]; z=t-1                 # pumping years 0..z-1, the last being t-2
        E=(np.diff(H[k,:z+1],axis=1)+q[k,:z]).mean(1); Q=q[k,t-5:z].mean(1); path=E-Q
        sE=s[:z].mean(); sQ=s[t-5:z].mean(); dry=s[t:e+1]
        basis=np.maximum(E,0)[:,None]*(dry-sE)+Q[:,None]*(dry-sQ)
        x=s[:z]-sE; slope=(np.log(q[k,:z])@x)/(x@x) if z>=8 and (p[d,:z]<=T3[d]).sum()>=2 else None
        M=H[k,t]; f=first[k]; fell=f<=e+1
        xx=xy_=0.
        for c in out:
            if c['last']<a: xx+=(c['basis']**2).sum(); xy_+=(c['basis']*c['excess']).sum()
        rec=dict(d=d,start=a,last=b,site=k,M=M,path=path,slope=slope,fell=fell,basis=basis,excess=path[:,None]-np.diff(H[k,t:e+2],axis=1),beta=max(0.,xy_/xx) if xx>0 else None)
        if rec['beta'] is not None:
            dr=rec['beta']*basis; rec['L']=low_point(M,path,dr); rec['L0']=low_point(M,0*path,dr); rec['Lm']=low_point(M,0*path+path.mean(),dr)
        out.append(rec)
    return out
def group_pairs(c,test):
    """Fallen index, standing index, value of each pair in one drought and division, for one test."""
    f=np.where(c['fell'])[0]; v=np.where(~c['fell'])[0]
    if not len(f) or not len(v): return None
    half=lambda x,y:(x[:,None]>y[None,:])+.5*(x[:,None]==y[None,:])
    if test[0]=='o':
        if c['beta'] is None: return None
        other=c['Lm' if test=='order_mean' else 'L0']
        val=half(-c['L'][f],-c['L'][v])-half(-other[f],-other[v]); ok=np.ones(val.shape,bool)
    else:
        ok=np.abs(c['M'][f][:,None]-c['M'][v][None,:])<=(5 if test=='weak5' else 3)
        if test=='answer':
            if c['slope'] is None: return None
            ok&=np.abs(c['path'][f][:,None]-c['path'][v][None,:])<=.5; val=half(c['slope'][f],c['slope'][v])
        else: val=half(-c['path'][f],-c['path'][v])
    i,j=np.where(ok)
    return (c['site'][f[i]],c['site'][v[j]],val[i,j]) if len(i) else None
def evaluate(g,w,cs,final,tests,nb=500):
    """For each test and each last final January: estimate, interval, usable counts, gate. Four grids, envelope."""
    grids=[squares(w['xy'],k) for k in range(4)]; ns=[q.max()+1 for q in grids]
    W=[g.multinomial(n,np.full(n,1/n),nb).astype(np.float32) for n in ns]; out={}
    for t in tests:
        lo_u,hi_u=(-1.,1.) if t[0]=='o' else (0.,1.)
        gp=[(c['last']+7,group_pairs(c,t)) for c in cs]; gp=[(y,x) for y,x in gp if x is not None]
        for F in final:
            u=[x for y,x in gp if y<=F]
            if not u: out[t,F]=dict(est=None,lo=lo_u,hi=hi_u,fell=0,stood=0,groups=0,squares=0,undefined=1.,gate=False); continue
            a,b,v=(np.concatenate(z) for z in zip(*u)); los,his,und,sq=[],[],[],[]
            for q,n,ww in zip(grids,ns,W):
                key=q[a]*n+q[b]; N=np.bincount(key,v,n*n).reshape(n,n).astype(np.float32); C=np.bincount(key,minlength=n*n).reshape(n,n).astype(np.float32)
                den=((ww@C)*ww).sum(1); r=((ww@N)*ww).sum(1)/np.where(den>0,den,1); bad=den<=0
                los.append(np.quantile(np.where(bad,lo_u,r),.025)); his.append(np.quantile(np.where(bad,hi_u,r),.975)); und.append(bad.mean()); sq.append(len(np.unique(np.r_[q[a],q[b]])))
            nf,nv=len(np.unique(a)),len(np.unique(b))
            out[t,F]=dict(est=float(v.mean()),lo=float(min(los)),hi=float(max(his)),fell=nf,stood=nv,groups=len(u),squares=int(min(sq)),undefined=float(max(und)),gate=bool(nf>=20 and nv>=20 and len(u)>=5 and min(sq)>=20))
    return out
