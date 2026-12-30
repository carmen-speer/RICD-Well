"""H4: which rule on reported pumping marks a block whose operation has collapsed? Made-up blocks, real rainfall."""
import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import numpy as np, drought_tests_model as m
P=m.P[:,m.YRS>=1990]; S=1-P/m.MEAN[:,None]; WET=P>np.quantile(m.B,2/3,axis=1)[:,None]; NY=36
def world(g,N,kind,R=6):
    """R rights a block. A right stops, rests or shrinks; pumping rises in dry years."""
    div=g.integers(0,5,N); s=S[div]; r=g.uniform(0,1.5,N)[:,None,None]
    share=g.dirichlet(np.ones(R)*2,N); q=share[:,:,None]*np.exp(r*s[:,None]+.1*g.standard_normal((N,1,NY))+.25*g.standard_normal((N,R,NY)))
    y=np.arange(NY)[None,None]; t0=g.integers(12,26,N)[:,None,None]
    if kind=='stops (true)': q*=np.where(y>=t0+g.integers(0,4,(N,R,1)),0.,1)
    if kind=='fails slowly (true)': q*=np.clip(1-(y-t0)*g.uniform(.08,.2,(N,1,1)),.1,1)
    if kind=='half lost (true, partial)': q*=np.where(y>=t0,g.uniform(.4,.6,(N,1,1)),1)
    if kind=='cut 20-40% by choice': q*=np.where(y>=t0,g.uniform(.6,.8,(N,1,1)),1)
    if kind=='rests 2-4 years': q*=np.where((y>=t0)&(y<t0+g.integers(2,5,N)[:,None,None]),.1,1)
    return q.sum(1),div,t0.ravel()
def runs(x,n):
    k=np.lib.stride_tricks.sliding_window_view(x,n,axis=1).all(-1); return k.any(1)
def rules(Q,div):
    out={}; T=np.arange(10,NY); wet=WET[div]
    peak=np.maximum.accumulate(Q,1); peak=np.c_[Q[:,:1],peak[:,:-1]]
    top=np.array([np.sort(Q[:,:t],1)[:,-5:].mean(1) for t in T]).T; low=np.array([Q[:,:t].min(1) for t in T]).T; q=Q[:,10:]
    for c in (.1,.25,.5): 
        out[f'<{c:.2f} of peak, 2y']=runs(q<c*peak[:,10:],2); out[f'<{c:.2f} of best five, 2y']=runs(q<c*top,2); out[f'<{c:.2f} of best five, 5y']=runs(q<c*top,5)
    # below its own earlier range: every year below the lowest year on record before the run began
    for n in (2,3,5):
        z=np.zeros(len(Q),bool); zw=z.copy()
        for a in range(10,NY-n+1):
            b=(Q[:,a:a+n]<Q[:,:a].min(1)[:,None]).all(1); z|=b; zw|=b&(~wet[:,a:a+n]).any(1)
        out[f'below own range, {n}y']=z; out[f'below own range, {n}y, not all wet']=zw
    return out
if __name__=='__main__':
    K=['steady','cut 20-40% by choice','rests 2-4 years','half lost (true, partial)','fails slowly (true)','stops (true)']; res={}
    for k in K:
        g=np.random.default_rng(sum(map(ord,k))); Q,d,_=world(g,6000,k); res[k]=rules(Q,d)
    print('% marked |',' | '.join(K))
    for r in res['steady']: print(f'{r:36s}',' '.join(f'{100*res[k][r].mean():6.1f}' for k in K))
