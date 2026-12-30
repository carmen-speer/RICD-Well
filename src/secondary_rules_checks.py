"""Checks of secondary_rules.py by hand, each also run with an old error put back. Run: python src/secondary_rules_checks.py"""
import numpy as np, secondary_rules as s
n=np.nan
def level_does_not_move():
    """The review's example: 100, 100, 100, 1, 1 in the early years, then use of 14."""
    q=np.array([[100,100,100,1,1,1,1,1,1,1,14,14,14,14,14,14.]]); f,l=s.low_use(q); assert f[0]==10 and abs(l[0]-60.4)<1e-9
    q=np.array([[100.]*10+[30]+[24]*5+[24]*5]); f,l=s.low_use(q); assert f[0]==11 and s.still_low(q,f,l)[0]==1
    q=np.array([[100.]*10+[24]*5+[24,24,60,24,24]]); f,l=s.low_use(q); assert s.still_low(q,f,l)[0]==0
    q=np.array([[100.]*10+[24]*4+[n]+[24]*6]); assert s.low_use(q)[0][0]==15      # a missing report ends a run, and is never no use
    q=np.array([[100.]*10+[24]*8]); f,l=s.low_use(q); assert f[0]==10 and np.isnan(s.still_low(q,f,l)[0])
def rights_without_use():
    """Five zeros after some use; never a missing report, nor a right that never pumped."""
    assert s.no_use([[5,0,0,0,0,0,0],[0,0,0,0,0,0,0],[5,0,0,n,0,0,0],[5,0,0,1,0,0,0]]).tolist()==[1,-1,-1,-1]
def zero_width():
    """Twenty squares that all agree leave room for doubt; equal squares, one case each, give the exact interval."""
    p,lo,hi=s.share_interval(np.ones(20),np.arange(20)); assert p==1 and hi==1 and abs(lo-.025**(1/20))<.01
    p,lo,hi=s.share_interval(np.ones(200),np.r_[np.zeros(180,int),np.arange(1,21)]); assert lo<.2      # nine tenths of the cases in one square
    assert s.share_interval(np.ones(5),np.zeros(5,int))[1:]==(0.,1.)
def one_order_one_unit():
    """Blocks answered by one order are one unit, wherever they lie."""
    assert len(np.unique(s.merge(np.arange(20),np.zeros(20,int))))==1 and len(np.unique(s.merge([0,0,1,2,3],[-1,5,5,-1,-1])))==3
def bands_by_hand():
    """Closed interval: every band it touches is named."""
    assert s.bands(.25,.5)==["medium"] and s.bands(.5,.61)==["medium","high"] and s.bands(.2,.7)==["low","medium","high"] and s.bands(.51,.8)==["high"] and s.bands(.1,.24)==["low"]
    assert s.share_verdict(.5,.9,30,30)=="not yet known" and s.share_verdict(.2,.5,30,30)=="not yet known" and s.share_verdict(.6,.9,19,30)=="described"
def both_counts():
    """H4 needs both counts above half."""
    up,down,mid=(.6,.9,30,40),(.1,.4,30,40),(.4,.7,30,40)
    assert [s.h4_verdict(*x) for x in ((up,up),(up,down),(up,mid),(up,(.6,.9,12,40)))]==["supported","counts against","not yet known","described"]
def one_verdict_each():
    """No interval is both supported and counted against."""
    for v,x in ((s.h7_verdict,(-.08,-.01)),(s.h9_verdict,(.01,.08))): assert v(*x).startswith("supported in direction;")
    assert s.h7_verdict(-.3,-.01)=="supported" and s.h7_verdict(-.08,.02).startswith("counts against a fall") and s.h7_verdict(-.3,.02)=="not yet known" and s.h7_verdict(np.log(.9),.02)=="not yet known"
    assert s.h9_verdict(.01,.3)=="supported" and s.h9_verdict(-.05,.08).startswith("counts against a diff") and s.h9_verdict(-.05,.3)=="not yet known"
def ties_half():
    """Tied scores sort nothing."""
    assert s.ranked_above([0,0,1,1],[3,3,3,3])==.5==s.ranked_above([1,1,0,0],[3,3,3,3]) and s.ranked_above([0,1,1],[1,1,2])==.75
def lost_from_view():
    """The review's world: held blocks that would rebound and unheld ones that would not both vanish."""
    u=np.array([1,n]*20); h=np.array([n,0]*20); a,b=s.lost_against(u,h); assert np.nanmean(u)-np.nanmean(h)==1 and a.mean()-b.mean()==0
def tight_and_pressed():
    """110% of recent use; then between 90 and 110% of the limit, both ends included."""
    t=s.h7_groups([110,111,80],[100,100,100]); assert t.tolist()==[True,False,True] and s.pressed([110,111,80],[99,111,71],t).tolist()==[True,False]
    assert s.pressed([100]*4,[90,110,111,130],np.ones(4,bool)).tolist()==[True,True,False,False]
def larger_use():
    """The review's world: 100 early, 150 before the signal, a limit cut to 135; and a weakened well, 100 early and 50 later, cut to 90."""
    assert (np.array([135,90])<=1.1*s.held_against(np.array([100.,100]),np.array([150.,50]))).all() and np.isnan(s.held_against(np.array([100.]),np.array([n])))[0]
CHECKS=(larger_use,level_does_not_move,rights_without_use,zero_width,one_order_one_unit,bands_by_hand,both_counts,one_verdict_each,ties_half,lost_from_view,tight_and_pressed)
def moving(Q,quarter=.25,run=5,known=10):
    f=np.full(len(Q),-1); l=np.full(len(Q),n)
    for i,q in enumerate(Q):
        low=[t>=known and q[t]<quarter*np.sort(q[:t])[-5:].mean() for t in range(len(q))]
        for a in range(known,len(q)-run+1):
            if all(low[a:a+run]): f[i],l[i]=a,np.sort(q[:a])[-5:].mean(); break
    return f,l
def percentile(x,unit,level=.95):
    x=np.asarray(x,float); k=np.unique(unit,return_inverse=True)[1]; K=k.max()+1; W=np.random.default_rng(1).multinomial(K,np.full(K,1/K),500); d=(W@np.bincount(k,x))/np.maximum(W@np.bincount(k),1); return x.mean(),*np.quantile(d,[.025,.975])
def ERRORS(): return (("the earlier level read again each year",("low_use",moving),level_does_not_move),("a missing report taken as no use",("no_use",lambda q,run=5:old_no(np.nan_to_num(np.asarray(q,float)))),rights_without_use),
    ("interval of resampled squares alone",("share_interval",percentile),zero_width),("one order counted once for each square",("merge",lambda q,o=None:np.asarray(q)),one_order_one_unit),
    ("either count enough for H4",("h4_verdict",lambda a,b:"supported" if "supported" in (s.share_verdict(*a),s.share_verdict(*b)) else "x"),both_counts),("tied scores given different ranks",("rankdata",lambda x:np.asarray(x).argsort().argsort()+1.),ties_half),
    ("blocks lost from view left out",("lost_against",lambda u,h:(u[u==u],h[h==h])),lost_from_view),("an old overlap: supported and against at once",("h7_verdict",lambda lo,hi:"counts against" if lo>np.log(.9) else "supported"),one_verdict_each),
    ("a cut held against early use alone",("held_against",lambda a,b:a),larger_use),("a cut held against recent use alone",("held_against",lambda a,b:b),larger_use),("against use at any level",("PRESSED",(0.,1.10)),tight_and_pressed),("a place far above its limit counted as held",("PRESSED",(.90,np.inf)),tight_and_pressed))
old_no=s.no_use
if __name__=="__main__":
    for c in CHECKS: c(); print("PASS",c.__name__,"-",c.__doc__.split("\n")[0])
    for name,(k,v),check in ERRORS():
        old=getattr(s,k); setattr(s,k,v)
        try: check()
        except AssertionError: print("CAUGHT",name)
        else: raise SystemExit(f"NOT CAUGHT: {name}")
        finally: setattr(s,k,old)
    print("ALL CHECKS PASSED, EVERY OLD ERROR CAUGHT")
