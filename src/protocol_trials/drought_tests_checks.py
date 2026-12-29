"""Hand-worked checks of the drought tests. Run: python src/protocol_trials/drought_tests_checks.py"""
import csv,numpy as np,pathlib
import drought_tests_model as h8
def row(site,M,g,fell,later,own=0,none=0): return [0,site,site%3,M,-g,0,fell,later,0,0,1,-own,2002,0,-none]
# ten sinking and ten steady sites, five of each toppled at random; the other sinking ones fall later
z=np.array([row(i,8,-1 if i<10 else 0,int(i<5 or 10<=i<15),int(5<=i<10)) for i in range(20)],float)
A,W,*_=h8.pairs([z],4,'cal',3,3,False); assert A.sum()/W.sum()==.75
A,W,*_=h8.pairs([z],4,'cal',3,3,True); assert A.sum()/W.sum()==.50
# pairs farther apart than 3 feet are not used
q=np.array([row(0,2,-1,1,0),row(1,5,0,0,0),row(2,5.1,0,0,0)],float); assert h8.pairs([q],4,'cal',3,3,True)[1].sum()==1
# droughts agree with the committed list
p=pathlib.Path(h8.R).with_name('droughts_found.csv')
ref={(h8.NAMES.index(r['division_name']),int(r['first_year']),int(r['last_year'])) for r in csv.DictReader(open(p))}
assert set(h8.droughts(h8.P,1901))==ref
# readiness, cutoff and drain on a noiseless world: the path and beta are recovered
class Still(np.random.Generator):
    def standard_normal(self,*a,**k): return 0*super().standard_normal(*a,**k)
g=Still(np.random.PCG64(1)); w=h8.world(g,1000,250,r_lo=0,r_hi=0,loss=.5,serr=0); H,qq,s=w['H'],w['q'],w['s']
c=h8.cases(w); z=c[0]; k=z[:,1].astype(int); t=int(z[0,12])-h8.Y0; d=w['div'][k[0]]
# without noise the level change is E(1-.5 s)-Q, so E fitted over the pre-start years is E(1-.5 mean s)
E=(np.diff(H[k,:t],axis=1)+qq[k,:t-1]).mean(1); Et=E/(1-.5*s[d,:t-1].mean()); assert np.allclose(-z[:,4],E-qq[k,0])
assert np.allclose(np.diff(H[k,:t],axis=1),Et[:,None]*(1-.5*s[d,:t-1])-qq[k,:t-1])
print('5 checks passed')
