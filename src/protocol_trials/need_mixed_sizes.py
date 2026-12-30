"""Groups of need on farms of every size, and pumps chosen to fit the ground. Made-up wells only.
The earlier trials used farms of exactly 60, 125 and 250 acres (third review, A1), and pumps too small at the same
rate everywhere (A6). Run: python src/protocol_trials/need_mixed_sizes.py"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import measured_floor as F
REP=np.array(list(F.GROUPS.values())); LOW=np.array([0,90,180]); K=590/50**2      # typical ground gives 590 gallons at 50 feet
def sizes(g,n,tail=.35,step=True):
    """Acres each well serves: heaps at 65, 125 and 250, a spread between them, and a long upper tail."""
    a=g.choice([65,125,250],n,p=[.2,.65,.15])*np.exp(tail*.5*g.standard_normal(n)); return np.clip(np.round(a/5)*5 if step else a,20,700)
def floors(g,n=3000):
    T=g.uniform(15,180,n); a=sizes(g,n); c=K*np.exp(.35*g.standard_normal(n)); Y=np.minimum(c*T**2,F.standard(a)*np.exp(.15*g.standard_normal(n)+.15))*np.exp(.1*g.standard_normal(n))
    return np.array([F.floor(T,(Y>=F.standard(x)).astype(float),np.ones(n))[0] for x in REP])
def run(g,tied=False,N=1000):
    H=floors(g); a=sizes(g,N); u=g.standard_normal(N); 
    if tied: u=.5*(np.log(a)-np.log(a).mean())/np.log(a).std()+.75**.5*u          # large farms stand on better ground
    c=K*np.exp(.35*u); h=np.maximum(g.uniform(40,150,N)-g.uniform(0,80,N),8); lost=c*h**2<F.standard(a); k=F.need_group(a)
    by_group=h<=H[k]; one=h<=H[1]; exact=h<=(F.standard(a)/K)**.5                       # a floor for the very size, on typical ground
    near=np.abs(a/np.array([90,90,180])[k]-1)<.1; near|=np.abs(a/180-1)<.1
    e=lambda z,m=slice(None):np.mean((z!=lost)[m]); half=(a>90)&(a<=125)
    return [e(one),e(by_group),e(exact)]+[e(by_group,k==i) for i in range(3)]+[e(by_group,near),e(one,near),np.mean(by_group[lost]),np.mean(near)]+[np.mean((by_group&~lost)[k==i])-np.mean((~by_group&lost)[k==i]) for i in range(3)]
if __name__=="__main__":
    print("farms of every size | wrong: one standard, by group, a floor for the exact size | by group: up to 90, 90-180, above 180 | within 10% of a limit: by group, one standard | lost sites found | share near a limit | wrongly lost less wrongly standing, by group")
    for tied in (False,True):
        r=np.array([run(np.random.default_rng([s,int(tied)]),tied) for s in range(200)]).mean(0); print("large farms on better ground" if tied else "size and ground unrelated   ",np.round(r,3))
    print("pumps and ground | floor found | true floor | supported")
    # The ground never limits a well; farmers over thicker aquifer simply buy larger pumps.
    def pumps(g,rise,n=3000):
        T=g.uniform(15,180,n); able=g.random(n)<np.interp(T,[15,60,180],rise); return dict(T=T,gpm=np.where(able,800.,200.),town=g.integers(0,300,n).astype(str).astype(object))
    for name,rise in (("pump size unrelated to thickness",(.6,.6,.6)),("larger pumps over thicker aquifer, mild",(.4,.5,.7)),("the same, strong",(.1,.3,.9))):
        f=[F.fit(pumps(np.random.default_rng([s,9]),rise),590.,200) for s in range(40)]; print(f"{name} | {np.mean([x['floor_feet'] for x in f]):.0f} | none | {np.mean([x['supported'] for x in f]):.0%}")
