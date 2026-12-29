"""Trials of the drought-survival rules on invented wells under the real rainfall record.
Units: feet of water level. No real level, pumping or yield is read."""
import csv
from pathlib import Path
import numpy as np
from math import erf
R=Path(__file__).resolve().parents[2]/'data/rainfall/kansas_division_precipitation.csv'
D={}
for r in csv.DictReader(open(R)): D.setdefault(r['division_name'],{})[int(r['year'])]=float(r['precipitation_inches'])
NAMES=['Southwest','West Central','Northwest','South Central','Central']
YRS=np.arange(1901,2026); P=np.array([[D[n][y] for y in YRS] for n in NAMES]); B=P[:,:100]
MEAN=B.mean(1); T3=np.quantile(B,1/3,axis=1); T5=np.quantile(B,.2,axis=1)
def droughts(p,y0):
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
Y0=1990; LAST=2085; NY=LAST-Y0
def rain(g):
    p=P[:,YRS>=Y0]
    while p.shape[1]<NY:
        a=g.integers(0,len(YRS)-15); p=np.c_[p,P[:,a:a+15]]
    return p[:,:NY]
cdf=np.vectorize(lambda z:.5*(1+erf(z/2**.5)))
def world(g,N,mmax,persist=1.,tau=.5,serr=.25,sigma=.2,r_lo=-.5,r_hi=1.5,loss=.5,swap=False):
    p=rain(g); s=1-p/MEAN[:,None]; dr=droughts(p,Y0)
    div=np.arange(N)*5//N; cl=np.arange(N)//8; sq=np.arange(N)//25
    U=lambda a,b:a+(b-a)*cdf(.3**.5*g.standard_normal(cl.max()+1)[cl]+.7**.5*g.standard_normal(N))
    E=U(.2,1.5); Q=np.minimum(4,E*U(.7,3.)); r=g.uniform(r_lo,r_hi,N)
    sh=s[div]
    u=tau*(.5**.5*g.standard_normal((cl.max()+1,NY))[cl]+.5**.5*g.standard_normal((N,NY)))
    pump=Q[:,None]*np.exp(r[:,None]*sh+.1*g.standard_normal((N,NY)))
    drift=np.broadcast_to((E-Q)[:,None],(N,NY)).copy()
    # in a drought the site's own drift persists with weight `persist`; the rest is another site's of the same division
    if persist<1:
        for d,a,b in dr:
            k=np.where(div==d)[0]; o=(E-Q)[g.permutation(k)]
            drift[np.ix_(k,np.arange(a-Y0,b-Y0+1))]=(persist*(E-Q)[k]+(1-persist)*o)[:,None]
    dh=drift+u-loss*E[:,None]*sh-(pump-Q[:,None])
    if swap:
        full=(E-Q)[:,None]+u-loss*E[:,None]*sh-(pump-Q[:,None]); dh=full.copy(); pp=pump.copy()
        for d,a,b in dr:
            k=np.where(div==d)[0]; o=k[g.permutation(len(k))]; Y=np.arange(a-Y0,min(b-Y0+2,NY))
            dh[np.ix_(k,Y)]=full[np.ix_(o,Y)]
    h=np.c_[np.zeros(N),np.cumsum(dh,1)]+g.uniform(0,mmax,N)[:,None]
    H=h+sigma*g.standard_normal(h.shape)
    qh=pump*np.exp(-serr*g.standard_normal(N))[:,None]
    return dict(H=H,q=qh,s=sh,div=div,sq=sq,dr=dr,r=r)
def bestcut(x,f):
    if not f.any() or f.all(): return np.nan
    o=np.argsort(x); j=np.cumsum(f[o])/f.sum()-np.cumsum(~f[o])/(~f).sum(); i=j.argmax()
    return .5*(x[o][i]+x[o][min(i+1,len(x)-1)])
def cases(w,lag=1):
    """Columns: 0 group 1 site 2 square 3 margin 4 -path 5 - 6 fell 7 later 8 own-path warning 9 margin-only warning
    10 scored 11 -score own path 12 start year 13 margin-only with drain, warning 14 -score without path."""
    H,q,s=w['H'],w['q'],w['s']; low=(H[:,:-1]<=0)&(H[:,1:]<=0); first=np.where(low.any(1),low.argmax(1),9999); rows=[]; tr=[]
    for d,a,b in sorted(w['dr'],key=lambda x:(x[1],x[0])):
        t=a-Y0; e=b-Y0
        if a<1998 or e+7>=H.shape[1]: continue
        k=np.where((w['div']==d)&(first>=t)&(H[:,t]>0))[0]
        if not len(k): continue
        z=t-lag                       # last pumping year whose report was out in January t is t-2
        E=(np.diff(H[k,:z+1],axis=1)+q[k,:z]).mean(1); Qb=q[k,t-5:z].mean(1); gg=E-Qb
        sE=s[d,:z].mean(); sQ=s[d,t-5:z].mean(); xx=s[d,:z]-sE; lq=np.log(q[k,:z]); slope=(lq@xx)/(xx@xx); sy=s[d,t:e+1]; br=np.maximum(E,0)[:,None]*(sy-sE)+Qb[:,None]*(sy-sQ)
        M=H[k,t]; n=e-t+1; f=first[k]; fell=f<=e+1; reg=H[k][:,e+1:e+7]>=M[:,None]; regy=np.where(reg.any(1),e+1+reg.argmax(1),9999); later=~fell&(f<=e+6)&(f<regy)
        def score(M,c,br,beta):
            j=np.arange(1,br.shape[1]+1); m=M[:,None]+j*c[:,None]-beta*np.cumsum(br,1); m=np.c_[m,m[:,-1]+c]
            return np.maximum(m[:,:-1],m[:,1:]).min(1)
        pr=[z for z in tr if z[0]<a]; so=sz=M; wo=wz=wm=np.zeros(len(k),bool); ok=False
        if pr:
            X=np.concatenate([z[1].ravel() for z in pr]); Y=np.concatenate([z[2].ravel() for z in pr]); beta=max(0,(X*Y).sum()/(X*X).sum())
            ff=np.concatenate([z[4] for z in pr]); co=bestcut(np.concatenate([score(z[3],z[5],z[1],beta) for z in pr]),ff)
            cz=bestcut(np.concatenate([score(z[3],0*z[5],z[1],beta) for z in pr]),ff); cm=bestcut(np.concatenate([z[3] for z in pr]),ff)
            so=score(M,gg,br,beta); sz=score(M,0*gg,br,beta)
            if np.isfinite(co): ok=True; wo=so<=co; wz=sz<=cz; wm=M<=cm
        tr.append((b,br,gg[:,None]-np.diff(H[k,t:e+2],axis=1),M,fell,gg))
        L=len(k); rows.append(np.c_[np.full(L,len(rows)),k,w['sq'][k],M,-gg,slope,fell,later,wo,wm,np.full(L,ok),-so,np.full(L,a),wz,-sz])
    return rows
def pairs(c,col,mode,width,nsq,keep=False,path=None):
    """Squares-by-squares sums of wins and pairs, collapse against survivor, same drought and division."""
    A=np.zeros((nsq,nsq)); W=A.copy(); used=set(); grp=0; nd=set(); ns=set()
    for z in c:
        z=z if keep else z[z[:,7]==0]; f=z[z[:,6]==1]; v=z[z[:,6]==0]
        if not len(f) or not len(v): continue
        ok=(np.abs(f[:,None,3]-v[None,:,3])<=width) if mode=='cal' else (f[:,None,3]//width==v[None,:,3]//width)
        if path: ok&=np.abs(f[:,None,4]-v[None,:,4])<=path
        if not ok.any(): continue
        grp+=1; nd|=set(f[ok.any(1),1]); ns|=set(v[ok.any(0),1])
        win=(f[:,None,col]>v[None,:,col])+.5*(f[:,None,col]==v[None,:,col])
        i,j=np.where(ok); np.add.at(A,(f[i,2].astype(int),v[j,2].astype(int)),win[i,j]); np.add.at(W,(f[i,2].astype(int),v[j,2].astype(int)),1)
    return A,W,len(nd),len(ns),grp
def boot(g,nsq,n): return g.multinomial(nsq,np.full(nsq,1/nsq),n).astype(float)
def rank_test(g,c,col,mode,width,nsq,nb=600,keep=False,path=None):
    A,W,nd,ns,grp=pairs(c,col,mode,width,nsq,keep,path)
    if W.sum()==0: return [np.nan]*3+[nd,ns,grp]
    w=boot(g,nsq,nb); den=((w@W)*w).sum(1); num=((w@A)*w).sum(1); v=np.where(den>0,num/np.where(den>0,den,1),np.nan)
    lo=np.quantile(np.where(np.isnan(v),0,v),.025); hi=np.quantile(np.where(np.isnan(v),1,v),.975)
    return [A.sum()/W.sum(),lo,hi,nd,ns,grp]
def dj_test(g,c,nsq,nb=600,keep=False,rival=9):
    c=[z[((z[:,7]==0)|bool(keep))&(z[:,10]==1)] for z in c]; c=[z for z in c if len(z)]
    grp=sum((z[:,6].any() and (z[:,6]==0).any()) for z in c)
    if not c: return [np.nan]*3+[0,0,0,np.nan,np.nan]
    z=np.concatenate(c); q=z[:,2].astype(int); f=z[:,6]
    S=[np.bincount(q,v,nsq) for v in (f,1-f,f*z[:,8],(1-f)*z[:,8],f*z[:,rival],(1-f)*z[:,rival])]
    def J(w):
        a=[w@x for x in S]
        with np.errstate(all='ignore'): return a[2]/a[0]-a[3]/a[1],a[4]/a[0]-a[5]/a[1]
    jg,j0=J(np.ones(nsq)); b=J(boot(g,nsq,nb)); d=np.nan_to_num(b[0]-b[1]); 
    return [jg-j0,np.quantile(d,.025),np.quantile(d,.975),len(set(z[f==1,1])),len(set(z[f==0,1])),grp,jg,j0]

def auc_gain(g,c,nsq,nb=600):
    c=[z[z[:,10]==1] for z in c]; c=[z for z in c if len(z)]
    Ao,W,nd,ns,grp=pairs(c,11,'cal',1e9,nsq,True); Az,_,_,_,_=pairs(c,14,'cal',1e9,nsq,True); D=Ao-Az
    if W.sum()==0: return [np.nan]*3+[0,0,0]
    w=boot(g,nsq,nb); den=((w@W)*w).sum(1); v=np.where(den>0,((w@D)*w).sum(1)/np.where(den>0,den,1),0)
    return [D.sum()/W.sum(),np.quantile(v,.025),np.quantile(v,.975),nd,ns,grp]
