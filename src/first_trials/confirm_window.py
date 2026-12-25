import sys,json; from trial_core import *; from multiprocessing import Pool
KW=int(sys.argv[1]); C=W.CENTRAL
JOBS=[('central',a,C,.25,1.,r) for a in ARMS for r in range(5000,5020)]
for i,(n,st,e,b) in enumerate([('S error .10',C,.10,1.),('S error .40',C,.40,1.),('S 30% high',C,.25,1.3),('S 30% low',C,.25,.7),('tau .2',replace(C,tau=.2),.25,1.),('tau .8',replace(C,tau=.8),.25,1.),('kappa .25',replace(C,kappa=.25),.25,1.),('wet-dry runs phi .4',replace(C,phi=.4),.25,1.),('level error .5',replace(C,sigma=.5),.25,1.)]):
    JOBS+=[(n,a,st,e,b,r) for a in ARMS for r in range(6000+100*i,6000+100*i+4)]
def f(j): return j[0],j[1],run(j[1],j[2],j[5],(KW,),j[3],j[4],times=range(12,30,1 if j[0]=='central' else 3))
if __name__=='__main__':
    tot={};win={}
    with Pool(2) as p:
        for s,a,o in p.imap_unordered(f,JOBS,chunksize=2):
            J={n:M.scores(o[(n,'all')])[2] for n in ('T%d'%KW,'R7','R7L')}
            if s=='central': win.setdefault(a,[]).append(J['T%d'%KW]>max(J['R7'],J['R7L']))
            for k,v in o.items():
                for key in ((s,a)+k,(s,'POOLED')+k): tot[key]=tot.get(key,0)+v
    N=('T%d'%KW,'N%d'%KW,'old','R7','R7L')
    for g in ('all','changing'):
        print('\ncentral,',g,'sites   ',*['%7s'%n for n in N],'  share of 200-site runs beating both')
        for a in ARMS+('POOLED',): print('%-12s'%a,' '*10,*['%7.3f'%M.scores(tot[('central',a,n,g)])[2] for n in N],'   %.2f'%(np.mean(win[a]) if a in win else np.mean(sum(win.values(),[]))) if g=='all' else '')
    print('\npooled, other conditions'); 
    for s in dict.fromkeys(j[0] for j in JOBS): c=tot[(s,'POOLED','cover','all')]; print('%-22s'%s,*['%7.3f'%M.scores(tot[(s,'POOLED',n,'all')])[2] for n in N],'  interval covers %.2f'%(c[0]/c[1]))
    print('TPR FPR pooled central',{n:[round(float(x),3) for x in M.scores(tot[('central','POOLED',n,'all')])[:2]] for n in N})
