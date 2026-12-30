"""H5: do binding limits come less often near the floor? Pairs of blocks with the same loss, one near the floor and one well above."""
import numpy as np
def world(g,N,pn,pa,fade):
    """pn, pa: chance of a limit set below use, within ten years of the signal, near the floor and well above. fade: use drops near the floor as wells weaken."""
    near=g.random(N)<.4; c=np.arange(N)//5; K=c.max()+1; z=.55*g.standard_normal(K)[c]+(1-.55**2)**.5*g.standard_normal(N)
    from scipy.stats import norm
    u0=np.exp(.3*g.standard_normal(N)); act=norm.cdf(z)<np.where(near,pn,pa); mild=~act&(g.random(N)<.35)
    lim=u0*g.uniform(1.15,2.5,N); lim=np.where(act,u0*g.uniform(.7,1.,N),np.where(mild,lim*g.uniform(.8,.95,N),lim))
    u1=u0*np.where(near&fade,g.uniform(.4,.9,N),1.); return near,c,lim<=1.1*u1,lim<=1.1*u0
def test(g,near,c,y):
    K=c.max()+1; W=g.multinomial(K,np.full(K,1/K),300)[:,c]; f=lambda w:(w*y*near).sum(-1)/np.maximum((w*near).sum(-1),1)-(w*y*~near).sum(-1)/np.maximum((w*~near).sum(-1),1)
    b=f(W); return f(np.ones(len(y))),np.quantile(b,.975)<0,np.quantile(b,.025)>0
print('blocks, world | measured against use at the end: diff, weaker, stronger | against use at the signal: diff, weaker, stronger')
for N in (100,300,600):
    for n,a in (('no difference',(.3,.3,1)),('weaker near the floor',(.15,.35,1)),('stronger near the floor',(.45,.25,1))):
        R=[]
        for r in range(300):
            g=np.random.default_rng([r,N]); near,c,y1,y0=world(g,N,*a); R.append(test(g,near,c,y1)+test(g,near,c,y0))
        print(N,n,np.round(np.mean(R,0),2))
