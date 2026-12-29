"""Trials of the tests on invented wells. Run: python src/protocol_trials/drought_tests.py OUT.jsonl [first repeat] [last repeat]"""
import json,sys,zlib
from multiprocessing import Pool
import numpy as np
import drought_tests_model as m
FINAL=(2026,2030,2045,2060,2080)     # last January that is final: eight droughts are ready in 2026, twelve in 2030
TESTS=('weak','weak5','order','order_mean','answer')
KIND={'ordinary':{},'harsh':dict(loss=1.,r_lo=0.,r_hi=3.),'noisy':dict(tau=.8,serr=.5)}
TRUTH={'full':{},'half':dict(persist=.5),'quarter':dict(persist=.25),'false':dict(swap=True),'false_tied':dict(swap=True,tied=.6)}
CELLS=[(k,t) for t in ('full','half','false') for k in KIND]+[('ordinary','quarter'),('ordinary','false_tied')]
def one(a):
    kind,truth,N,rep=a; g=np.random.default_rng([rep,N,zlib.crc32(f'{kind} {truth}'.encode())])
    w=m.world(g,N,**KIND[kind],**TRUTH[truth]); r=m.evaluate(g,w,m.cases(w),FINAL,TESTS)
    return [dict(kind=kind,truth=truth,N=N,rep=rep,final=F,**{t:r[t,F] for t in TESTS}) for F in FINAL]
if __name__=='__main__':
    lo,hi=(int(x) for x in (sys.argv[2:4] or (0,150)))
    J=[(k,t,N,r) for r in range(lo,hi) for k,t in CELLS for N in (1000,2000,4000)]
    with Pool(2) as p,open(sys.argv[1],'a') as o:
        for x in p.imap_unordered(one,J,4):
            for y in x: o.write(json.dumps(y)+'\n')
