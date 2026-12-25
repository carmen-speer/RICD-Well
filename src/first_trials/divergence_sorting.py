import sys; sys.path.insert(0,str(__import__('pathlib').Path(__file__).resolve().parents[1]))
import numpy as np, well_model as M, well_worlds as W
from multiprocessing import Pool
V=('H9','dummy','trust','tracker','R7L')
def f(j):
    a,r=j; w=W.generate(a,W.CENTRAL,r); out={}; ids=np.arange(200)
    for t in range(12,30,2):
        h,q,l=W.cutoff(w,t); S=W.site_draws(w,ids,t,'full')[:,:100]; g=M.fit(h,q,.2,np.random.default_rng([r,t]),draws=100,s_draws=S)
        o=M.tracker(h,q,g['S'],g['E'],l); d=M.tracker(h,q,g['S'],g['E'],(np.zeros_like(l[0]),l[1],l[2]))['H9']['flag']
        rec=q[:,-2:].mean(1)[:,None]; st,rt,_,_=M.changing(q); R=(h[:,None]-30)*S[:,:,None]
        trust=np.where((st==1)&(rt<=.8),((R[:,:,-1]-5*(rec-g['E'])<=0).mean(1)>=.5).astype(float),o['tracker']['flag'])
        fl=dict(H9=o['H9']['flag'],dummy=d,trust=trust,tracker=o['tracker']['flag'],R7L=o['R7L']['flag'])
        md=lambda x:-np.median(np.nanmin(x['projected'],-1)*1.0/S,1)
        base=np.min(np.concatenate([(h[:,-1]-30)[:,None]],1),1)
        def low(name,lim):
            wp,ep,dp,ok_,_=M.predictions(np.broadcast_to(q[:,None],(200,100,t)),np.broadcast_to(g['E'][:,:,None],(200,100,t)))
            z=dp if name=='tracker' else M.h9_projection(q,wp,ep,dp,ok_,lim)[0]
            return -np.median((R[:,:,-1]-np.maximum.accumulate(np.cumsum(z,-1),-1)[:,:,-1])/S,1)
        pr=dict(H9=low('H9',l),dummy=low('H9',(np.zeros_like(l[0]),l[1],l[2])),tracker=low('tracker',l),R7L=-np.minimum(M.trend(h,True)['projected'][:,-1],h[:,-1]))
        y=M.outcomes(w['h_obs'],t); ok=M.risk_set(h,q)[:,-1]&(st==1)&(rt<=.8)&np.logical_and.reduce([np.isfinite(x) for x in fl.values()])
        for v in ('H9','dummy','tracker','R7L'): out.setdefault(v,[]).append(np.c_[pr[v][ok&np.isfinite(y)],y[ok&np.isfinite(y)]])
    return a,out
V=('H9','dummy','tracker','R7L')
def auc(x):
    p=np.concatenate(x); s=p[:,0]; y=p[:,1]; w=p[:,2]; o=np.argsort(s,kind='stable'); s,y,w=s[o],y[o],w[o]
    neg=np.cumsum(w*(y==0))-w*(y==0); return float(np.sum(w*(y==1)*neg)/(np.sum(w*(y==1))*np.sum(w*(y==0))))
def best(x):
    p=np.concatenate(x); o=np.argsort(-p[:,0]); y,w=p[o,1],p[o,2]; return float(np.max(np.cumsum(w*(y==1))/np.sum(w*(y==1))-np.cumsum(w*(y==0))/np.sum(w*(y==0))))
if __name__=='__main__':
    T={}
    with Pool(2) as p:
        for a,o in p.imap_unordered(f,[(a,r) for a in ('A3','A4','A5') for r in range(7200,7225)]):
            for k,v in o.items(): T.setdefault((a,k),[]).extend(v)
    print('sorting ability (1 = perfect, 0.5 = coin toss), then best reachable score'); print('share rebound',V)
    for s in (0,.25,.5,.75,1):
        m={v:[np.c_[x,np.full(len(x),c)] for a,c in (('A3',1.),('A4',s),('A5',1-s)) if c for x in T[a,v]] for v in V}
        print(s,*['%.4f'%auc(m[v]) for v in V],'|',*['%.3f'%best(m[v]) for v in V])
