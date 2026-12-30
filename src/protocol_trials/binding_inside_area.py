"""H7 inside one order: blocks whose new limit lies below their use (binding) against blocks whose limit lies above it (paper).
Same area, same reports and penalties, same weather. Does a false yes arise when the order changes nothing?"""
import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import numpy as np, drought_tests_model as m
P=m.P[:,m.YRS>=1990]; S=1-P/m.MEAN[:,None]; NY=36
def area(g,B,div,start,effect,wander):
    """effect: 'binds' only where the limit is below use; 'everyone' all blocks cut alike; 'nobody'."""
    base=np.exp(.35*g.standard_normal(B)); w=np.zeros((B,NY)); 
    for t in range(1,NY): w[:,t]=.85*w[:,t-1]+wander*g.standard_normal(B)
    q=base[:,None]*np.exp(g.uniform(.2,1.2,B)[:,None]*S[div][None]+w+.1*g.standard_normal((B,NY)))
    lim=np.exp(.25*g.standard_normal(B))*np.exp(.35*.5*np.log(base)/.35)      # allocation follows ground and township, loosely tied to use
    if effect=='everyone': q[:,start:]*=.8
    if effect=='binds': q[:,start:]=np.minimum(q[:,start:],lim[:,None]*np.exp(.05*g.standard_normal((B,NY-start))))
    return q,lim
def stat(q,lim,start,early):
    a=slice(start-10,start-5) if early else slice(start-5,start)
    bind=lim<=1.1*q[:,a].mean(1); d=np.log(q[:,start:start+5].mean(1)/q[:,start-5:start].mean(1))
    return bind,d
def trial(g,B,effect,wander,early,placebo):
    start=28; div=2; q,lim=area(g,B,div,start,effect,wander); b,d=stat(q,lim,start,early)
    if min(b.sum(),(~b).sum())<5: return np.nan,0
    est=d[b].mean()-d[~b].mean()
    if placebo:     # the same sorting applied to blocks without an order, same years, pretending their limit had arrived
        q2,l2=area(g,B,div,start,'nobody',wander); b2,d2=stat(q2,l2,start,early); d=np.r_[d,d2]; b=np.r_[b,b2]; o=np.r_[np.ones(B),np.zeros(B)]; cl=np.r_[np.arange(B)//4,1000+np.arange(B)//4]
    else: o=np.ones(B); cl=np.arange(B)//4
    ids=np.unique(cl); idx=[np.where(cl==c)[0] for c in ids]; boot=[]
    f=lambda i:(d[i][(o[i]==1)&b[i]].mean()-d[i][(o[i]==1)&~b[i]].mean())-((d[i][(o[i]==0)&b[i]].mean()-d[i][(o[i]==0)&~b[i]].mean()) if placebo else 0)
    import warnings; warnings.simplefilter('ignore')
    est=f(np.arange(len(d))); half=len(ids)//2 if placebo else len(ids)
    for _ in range(200):
        pick=np.r_[g.integers(0,half,half),g.integers(half,len(ids),len(ids)-half)] if placebo else g.integers(0,half,half); boot.append(f(np.concatenate([idx[k] for k in pick])))
    return est,np.nanquantile(boot,.975)<0
if __name__=='__main__':
  print('blocks | sorted on, placebo | support % when: limit binds, all cut alike, nothing happens  (mean effect)')
  for wander in (.08,.15):
    for B in (20,40,100):
      for early,pl in ((0,0),(1,0),(0,1),(1,1)):
          R=[np.nanmean([trial(np.random.default_rng([r,B,early,pl]),B,e,wander,early,pl) for r in range(200)],0) for e in ('binds','everyone','nobody')]
          print(wander,B,'use 6-10 years before' if early else 'use 1-5 years before ','placebo' if pl else '-      ',' '.join(f'{100*x[1]:5.0f} ({x[0]:+.2f})' for x in R))
