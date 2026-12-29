"""Summary of drought_tests.py. Run: python drought_tests_summary.py OUT.jsonl"""
import sys,json,numpy as np
X=[json.loads(l) for l in open(sys.argv[1])]
B=[(10,20),(20,30),(30,45),(45,60),(60,80),(80,100),(100,130),(130,170),(170,250),(250,400)]
KS=('ordinary','harsh','noisy'); TS=('full','half','false')
print(len(X),'readings. Share of trials supported, % (number of trials), by collapses in droughts available to the test\n')
def pick(k,t,c,lo,hi): return [x for x in X if x['kind']==k and x['truth']==t and lo<=x[c]<hi]
for nm,key,c,thr in (('WEAKNESS FIRST','weak','falls',.5),('PREDICTION','order','scored',0),('ANSWER TO FEEDBACK','answer','falls',.5)):
    print(nm); print(f"{'':16s}"+''.join(f'{str(a)+"-"+str(b-1):>12s}' for a,b in B))
    for t in TS:
        for k in KS:
            print(f'{t:6s}{k:10s}'+''.join((lambda v:f"{100*np.mean([x[key][1]>thr for x in v]):6.0f} ({len(v):4d})" if len(v)>=30 else f"{'-':>13s}"[1:])(pick(k,t,c,*b)) for b in B))
    print()
def post(sel,c,lo,hi):
    for k in KS:
        p=[]
        for t in TS:
            v=pick(k,t,c,lo,hi); p.append(np.mean([sel(x) for x in v]) if len(v)>=30 else np.nan)
        p=np.array(p); print(f'   {k:9s} how often seen: full {p[0]:.3f} half {p[1]:.3f} false {p[2]:.3f} -> probability full, half, false:',np.round(100*p/p.sum(),0) if p.sum() else '-', 'from',[len(pick(k,t,c,lo,hi)) for t in TS])
w=lambda x:x['weak'][1]>.5; o=lambda x:x['order'][1]>0
for lo,hi in ((30,45),(45,60),(60,80),(80,130)): print(f'Weakness not supported, {lo} to {hi-1} collapses'); post(lambda x:not w(x),'falls',lo,hi)
for lo,hi in ((60,100),(100,170),(170,250),(250,400)): print(f'Weakness supported, prediction not, {lo} to {hi-1} scored collapses'); post(lambda x:w(x) and not o(x),'scored',lo,hi)
print('\nBy size: collapses in droughts, share meeting the least of 20, share supported')
for t in TS:
    for k in KS:
        for N in (1000,2000,4000):
            for H,l in ((2020,'to 2013'),(2026,'to 2022')):
                v=[x for x in X if x['kind']==k and x['truth']==t and x['N']==N and x['H']==H]
                print(f"{t:6s}{k:10s}{N} sites, droughts {l}: {np.mean([x['falls'] for x in v]):.0f} ({np.mean([x['scored'] for x in v]):.0f} scored), least met {100*np.mean([x['weak'][3]>=20 and x['weak'][5]>=5 for x in v]):.0f}%, weakness {100*np.mean([w(x) for x in v]):.0f}%, prediction {100*np.mean([o(x) for x in v]):.0f}%")
