"""Hand-worked checks of the drought tests. Run: python src/protocol_trials/drought_tests_checks.py"""
import csv,numpy as np
import drought_tests_model as m
def group(M,path,fell,**k): return dict(site=np.arange(len(M)),M=np.array(M,float),path=np.array(path,float),fell=np.array(fell,bool),beta=None,slope=None,**k)
n=0
# 1 ten sinking and ten steady sites, five of each toppled at random, the rest counted as standing: 50 in 100
c=group([8]*20,[-1]*10+[0]*10,([1]*5+[0]*5)*2); assert m.group_pairs(c,'weak')[2].mean()==.5; n+=1
# 2 pairs farther apart than 3 feet are not used
c=group([2,5,5.1],[-1,0,0],[1,0,0]); assert len(m.group_pairs(c,'weak')[2])==1 and len(m.group_pairs(c,'weak5')[2])==2; n+=1
# 3 low point: 8 feet, two dry years, drain 3 a year. Sinking 1 a year: 4, 0, -1 -> 0. Steady: 5, 2, 2 -> 2
L=m.low_point(np.array([8.,8.]),np.array([-1.,0.]),np.full((2,2),3.)); assert np.allclose(L,[0,2]); n+=1
# 4 droughts agree with the committed list
ref={(m.NAMES.index(r['division_name']),int(r['first_year']),int(r['last_year'])) for r in csv.DictReader(open(m.R.with_name('droughts_found.csv')))}
assert set(m.droughts(m.P,1901))==ref; n+=1
# 5 EVERY division reads its own rain: without noise or a pumping response, the path and the drain are recovered in all of them
class Still(np.random.Generator):
    def standard_normal(self,*a,**k): return 0*super().standard_normal(*a,**k)
w=m.world(Still(np.random.PCG64(1)),1000,r_lo=0,r_hi=0,serr=0); cs=m.cases(w); assert {c['d'] for c in cs}==set(range(5))
for c in cs:
    s=w['s_div'][c['d']]; assert np.allclose(s,1-w['rain'][c['d']]/m.MEAN[c['d']]); t=c['start']-m.Y0; z=t-1; k=c['site']
    q=w['q'][k,0]; E=(np.diff(w['H'][k,:z+1],axis=1)+w['q'][k,:z]).mean(1); true=E/(1-.5*s[:z].mean())
    assert np.allclose(c['path'],E-q) and np.allclose(np.diff(w['H'][k,:t+1],axis=1),true[:,None]*(1-.5*s[:t])-q[:,None])
    dry=s[t:t+c['excess'].shape[1]]; assert np.allclose(c['basis'],np.maximum(E,0)[:,None]*(dry-s[:z].mean())+q[:,None]*(dry-s[t-5:z].mean()))
    assert np.allclose(c['excess'],.5*true[:,None]*(s[t:t+c['excess'].shape[1]]-s[:z].mean()))
# the answer to dry years is recovered in every division when pumping responds without noise
w2=m.world(Still(np.random.PCG64(3)),1000,r_lo=.7,r_hi=.7,serr=0); got=[(c['d'],c['slope']) for c in m.cases(w2) if c['slope'] is not None]
assert {d for d,_ in got}==set(range(5)) and all(np.allclose(x,.7) for _,x in got)
n+=1
# 6 the drain's strength is learned from earlier droughts alone, and the first ones have none
assert all(c['beta'] is None for c in cs if c['start']==min(x['start'] for x in cs)) and any(c['beta'] for c in cs); n+=1
# 7 in the false world levels and pumping change hands together: level change plus pumping is still a real site's inflow
w=m.world(Still(np.random.PCG64(2)),1000,swap=True,serr=0); inflow=np.diff(w['H'],axis=1)+w['q']; d=w['div']
yr=2012-m.Y0; a=np.sort(inflow[d==1,yr])/(1-.5*w['s_div'][1,yr]); b=np.sort(inflow[d==1,0])/(1-.5*w['s_div'][1,0]); assert np.allclose(a,b); n+=1
# 8 a site belongs to one square on each grid, and shifted grids differ
q=[m.squares(w['xy'],k) for k in range(4)]; assert all(len(x)==1000 and x.max()+1>=20 for x in q) and not np.array_equal(q[0],q[1]); n+=1
# 9 a test below the least evidence never passes its gate
r=m.evaluate(np.random.default_rng(1),w,m.cases(w),(2026,),('weak',),50)['weak',2026]; assert r['gate']==(r['fell']>=20 and r['stood']>=20 and r['groups']>=5 and r['squares']>=20); n+=1
print(n,'checks passed')
