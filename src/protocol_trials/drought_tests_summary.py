"""Tables from drought_tests.py. Run: python src/protocol_trials/drought_tests_summary.py OUT.jsonl
The unit is an invented world: one that reaches a band at several final Januaries counts once, at the first."""
import json,sys
import numpy as np
X=[json.loads(l) for l in open(sys.argv[1])]
B=[(10,20),(20,30),(30,45),(45,60),(60,80),(80,100),(100,130),(130,170),(170,250),(250,400)]
LINE=dict(weak=.5,weak5=.5,order=0,order_mean=0,answer=.5)
NAME=dict(weak='WEAKNESS FIRST (3 feet)',weak5='weakness first with pairs within 5 feet',order='PREDICTION',order_mean='prediction against a rival that gives every site the average path',answer='ANSWER TO DRY YEARS')
CELLS=list(dict.fromkeys((x['truth'],x['kind']) for x in X)); ORDER=['full','half','quarter','false','false_tied']; CELLS.sort(key=lambda c:(ORDER.index(c[0]),['ordinary','harsh','noisy'].index(c[1])))
clear=lambda x,t:x[t]['lo']>LINE[t]
ok=lambda x,t:x[t]['gate'] and clear(x,t)
def pick(tr,k,t,lo,hi,need=()):
    seen=set(); out=[]
    for x in X:
        if (x['truth'],x['kind'])==(tr,k) and lo<=x[t]['fell']<hi and all(x[n]['gate'] for n in (t,*need)) and (x['N'],x['rep']) not in seen: seen.add((x['N'],x['rep'])); out.append(x)
    return out
def wilson(p,n):
    z=1.96; c=(p+z*z/2/n)/(1+z*z/n); h=z*np.sqrt(p*(1-p)/n+z*z/4/n/n)/(1+z*z/n); return max(0,c-h),min(1,c+h)
if __name__=='__main__':
    print(f"{len({(x['truth'],x['kind'],x['N'],x['rep']) for x in X})} invented worlds.\n")
    print('% of worlds with the verdict SUPPORTED among those that meet the least evidence, with the 95% range of that figure and the number of worlds,\nby distinct sites that fell in droughts and that the test could use\n')
    for t in LINE:
        print(NAME[t]); print(f"{'':20s}"+''.join(f'{str(a)+"-"+str(b-1):>16s}' for a,b in B[1:]))
        for c in CELLS:
            r=''
            for b in B[1:]:
                v=pick(*c,t,*b); n=len(v)
                if n<30: r+=f"{'-':>16s}"; continue
                p=np.mean([ok(x,t) for x in v]); lo,hi=wilson(p,n); r+=f"{f'{100*p:.0f} [{100*lo:.0f}-{100*hi:.0f}] {n}':>16s}"
            print(f"{c[0]+' '+c[1]:20s}"+r)
        print()
    KS=('ordinary','harsh','noisy'); TS=('full','half','false')
    def table(title,sel,t,lo,hi,need=()):
        print(f'{title}, {lo} to {hi-1} sites')
        for k in KS:
            v=[pick(tr,k,t,lo,hi,need) for tr in TS]; n=[len(a) for a in v]
            if min(n)<30: print(f'   {k:9s} too few worlds {n}'); continue
            p=np.array([np.mean([sel(x) for x in a]) for a in v])
            print(f'   {k:9s} seen in: full {p[0]:.3f} half {p[1]:.3f} false {p[2]:.3f} of {n} -> share of full, half, false: '+(', '.join(f'{100*q:.0f}' for q in p/p.sum()) if p.sum() else '-'))
    print('PROBABILITY OF EACH VERSION, equal weights of one third within the band\n')
    for b in B[2:7]: table('Weakness not supported',lambda x:not ok(x,'weak'),'weak',*b)
    for b in B[5:]: table('Weakness supported and prediction not',lambda x:ok(x,'weak') and not ok(x,'order'),'order',*b,need=('weak',))
    print('\nBY SIZE: distinct usable sites that fell (weakness, prediction, answer); % meeting the least evidence; % supported')
    for c in CELLS:
        for N in (1000,2000,4000):
            for F in (2026,2030):
                v=[x for x in X if (x['truth'],x['kind'],x['N'],x['final'])==(*c,N,F)]; T=('weak','order','answer')
                print(f"{c[0]+' '+c[1]:20s}{N} sites, records final to {F}: "+'; '.join(f"{np.mean([x[t]['fell'] for x in v]):.0f}, {100*np.mean([x[t]['gate'] for x in v]):.0f}%, {100*np.mean([ok(x,t) for x in v]):.0f}%" for t in T))
