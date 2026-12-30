"""H4 verdict: among blocks whose operation ended, how often are the rights still active on paper? Line: half. Clustered blocks."""
import numpy as np
W={'nobody acts':0.,'slow (about 1 in 10 a year)':.1,'fair (1 in 4 a year)':.25,'prompt (1 in 2 a year)':.5}
def trial(g,n,haz,lag,rho=.3,wrong=0.):
    """n ended blocks in clusters of about 3; haz = yearly chance that a right is ended once five years without use are complete."""
    c=np.arange(n)//3; u=np.sqrt(rho)*g.standard_normal(c.max()+1)[c]+np.sqrt(1-rho)*g.standard_normal(n)
    from math import erf
    p=np.array([.5*(1+erf(z/2**.5)) for z in u]); act=p<(1-haz)**lag
    if wrong: act=act|(g.random(n)<wrong)      # not really ended (missing report taken as no use): the right is rightly active
    W_=g.multinomial(c.max()+1,np.full(c.max()+1,1/(c.max()+1)),400)[:,c]; s=(W_*act).sum(1)/np.maximum(W_.sum(1),1)
    lo,hi=np.quantile(s,[.025,.975]); return act.mean(),lo>.5,hi<.5
for wrong in (0.,.2):
  print('share of blocks wrongly read as ended:',wrong); print('blocks, years after the five | for each speed: share active, says most active, says most ended')
  for n in (10,20,40,80):
    for lag in (0,3,5):
        print(n,lag,' | '.join(' '.join(f'{x:.2f}' for x in np.mean([trial(np.random.default_rng([r,n,lag]),n,h,lag,wrong=wrong) for r in range(300)],0)) for h in W.values()))
