import sys; from trial_core import *; from multiprocessing import Pool
def f(a): return a[0],run(a[0],W.CENTRAL,a[1],(2,3,5,7),times=range(12,30,2))
if __name__=='__main__':
    tot={}
    with Pool(2) as p:
        for arm,o in p.imap_unordered(f,[(a,r) for a in ARMS for r in range(1000,1012)]):
            for k,v in o.items(): tot[k]=tot.get(k,0)+v
    for g in ('all','changing'): print(g,{n:round(float(M.scores(tot[(n,g)])[2]),4) for n in ('T2','T3','T5','T7','N2','N3','N5','N7','old','R7','R7L')})
    print('cover',tot[('cover','all')][0]/tot[('cover','all')][1])
