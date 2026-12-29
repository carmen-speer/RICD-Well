"""Trials of the drought-survival tests as registered. Invented wells, real rainfall. Run: python src/protocol_trials/drought_tests.py OUT.jsonl"""
import sys,json,numpy as np
from multiprocessing import Pool
import drought_tests_model as h8
HOR=(2020,2026,2040,2055,2077)
KIND={'ordinary':{},'harsh':dict(loss=1.,r_lo=0.,r_hi=3.),'noisy':dict(tau=.8,serr=.5)}
TRUTH={'full':{},'half':dict(persist=.5),'false':dict(swap=True)}
def one(a):
    kind,truth,N,rep=a; g=np.random.default_rng([rep,N,list(KIND).index(kind),list(TRUTH).index(truth),8])
    w=h8.world(g,N,250,**KIND[kind],**TRUTH[truth]); nsq=N//25; c=h8.cases(w); out=[]
    for H in HOR:
        q=[z for z in c if z[0,12]<H]; f=lambda k:float(sum(z[z[:,10]>=k][:,6].sum() for z in q))
        out.append(dict(kind=kind,truth=truth,N=N,H=H,rep=rep,falls=f(0),scored=f(1),weak=h8.rank_test(g,q,4,'cal',3,nsq,keep=1),order=h8.auc_gain(g,q,nsq),answer=h8.rank_test(g,q,5,'cal',3,nsq,keep=1,path=.5)))
    return out
if __name__=='__main__':
    J=[(k,t,N,r) for r in range(200) for k in KIND for t in TRUTH for N in (1000,2000,4000)]
    with Pool(2) as p,open(sys.argv[1],'w') as o:
        for x in p.imap_unordered(one,J,4):
            for y in x: o.write(json.dumps(y,default=float)+'\n')
