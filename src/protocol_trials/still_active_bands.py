import numpy as np
from scipy.special import ndtr,ndtri
"""H4 bands: how often does the interval of the share still active lie wholly in one band (above 1/2; 1/4 to 1/2; below 1/4)?"""
def t(g,n,p,rho=.3):
    c=np.arange(n)//3; k=c.max()+1; a=ndtr(np.sqrt(rho)*g.standard_normal(k)[c]+np.sqrt(1-rho)*g.standard_normal(n))<p
    W=g.multinomial(k,np.full(k,1/k),400)[:,c]; lo,hi=np.quantile((W*a).sum(1)/np.maximum(W.sum(1),1),[.025,.975]); return lo>.5,lo>=.25 and hi<=.5,hi<.25,hi<=.5
print('blocks, true share | above half; quarter to half; below a quarter; at least "not above half"')
for n in (20,40,80,160,320):
    for p in (.1,.375,.7): print(n,p,np.round(np.mean([t(np.random.default_rng([r,n]),n,p) for r in range(400)],0),2))
