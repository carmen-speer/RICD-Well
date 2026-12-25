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
        y=M.outcomes(w['h_obs'],t); ok=M.risk_set(h,q)[:,-1]&(st==1)&(rt<=.8)&np.logical_and.reduce([np.isfinite(x) for x in fl.values()])
        for v in V: out[v]=out.get(v,0)+M.confusion(fl[v],y,ok)
    return a,out
if __name__=='__main__':
    T={}
    with Pool(2) as p:
        for a,o in p.imap_unordered(f,[(a,r) for a in ('A3','A4','A5') for r in range(7100,7115)]):
            for k,v in o.items(): T[a,k]=T.get((a,k),0)+v
    print('sites where pumping was cut: hit rate, false alarms, score')
    for a in ('A3','A4','A5'): print(a,{v:[round(float(x),3) for x in M.scores(T[a,v])] for v in V},int(T[a,'H9'][1]))
    print('share rebound',V)
    for s in (0,.25,.5,.75,1): print(s,*['%.3f'%M.scores(T['A3',v]+s*T['A4',v]+(1-s)*T['A5',v])[2] for v in V])
