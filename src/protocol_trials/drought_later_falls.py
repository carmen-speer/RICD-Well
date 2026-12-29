"""Sites that fell after a drought: would they have fallen by then without it? Truth is known on invented wells.
Run: python src/protocol_trials/drought_later_falls.py"""
import numpy as np
from drought_tests_model import rain,MEAN,droughts,Y0,NY,cdf
def run(seed,loss,rlo,rhi,tau=.5,serr=.25,N=4000):
    g=np.random.default_rng(seed); p=rain(g); s=1-p/MEAN[:,None]; dr=droughts(p,Y0)
    div=np.arange(N)*5//N; cl=np.arange(N)//8
    U=lambda a,b:a+(b-a)*cdf(.3**.5*g.standard_normal(cl.max()+1)[cl]+.7**.5*g.standard_normal(N))
    E=U(.2,1.5);Q=np.minimum(4,E*U(.7,3.));r=g.uniform(rlo,rhi,N);sh=s[div]
    u=tau*(.5**.5*g.standard_normal((cl.max()+1,NY))[cl]+.5**.5*g.standard_normal((N,NY)))
    ns=np.exp(.1*g.standard_normal((N,NY))); pump=Q[:,None]*np.exp(r[:,None]*sh)*ns
    dh=E[:,None]*(1-loss*sh)+u-pump; calm=E[:,None]+u-Q[:,None]*ns
    h=np.c_[np.zeros(N),np.cumsum(dh,1)]+g.uniform(0,250,N)[:,None]; H=h+.2*g.standard_normal(h.shape); q=pump*np.exp(-serr*g.standard_normal(N))[:,None]
    low=(H[:,:-1]<=0)&(H[:,1:]<=0); first=np.where(low.any(1),low.argmax(1),9999); out=[]
    for d,a,b in dr:
        t=a-Y0;e=b-Y0
        if a<1998 or a>2030: continue
        k=np.where((div==d)&(first>=t)&(H[:,t]>0))[0]; f=first[k]; M=H[k,t]
        reg=H[k][:,e+1:e+7]>=M[:,None]; ry=np.where(reg.any(1),e+1+reg.argmax(1),9999); L=(f>e+1)&(f<=e+6)&(f<ry)
        gg=(np.diff(H[k,:t+1],axis=1)+q[k,:t]).mean(1)-q[k,t-5:t].mean(1)
        # truth: replace the drought years alone by rainfall-neutral years, all else the same
        bite=np.sum(calm[k,t:e+1]-dh[k,t:e+1],1); hc=h[k]+bite[:,None]; lc=(hc[:,e+2:e+7]<=0)&(hc[:,e+3:e+8]<=0)
        own=lc.any(1)                                   # would have fallen by the same date limit anyway
        said=M+(e+6-t)*gg<=0
        for i in np.where(L)[0]: out.append((own[i],said[i],bite[i],M[i],-gg[i]))
    return out
for nm,a in (('ordinary',(.5,-.5,1.5)),('harsh',(1.,0.,3.)),('noisy',(.5,-.5,1.5,.8,.5))):
    x=np.array(sum([run(s,*a) for s in range(60)],[]),float); own=x[:,0]==1; said=x[:,1]==1
    print(nm,len(x),'tipped by drought (truth) %.2f'%(~own).mean(),'| read as tipped %.2f'%(~said).mean(),'| right when tipped %.2f, right when own course %.2f, right overall %.2f'%((~said)[~own].mean(),said[own].mean(),(own==said).mean()),'| of those read as tipped, truly %.2f'%((~own)[~said].mean()))
