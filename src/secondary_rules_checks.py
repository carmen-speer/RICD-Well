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
    p,lo,hi=s.share_interval(np.ones(20),np.arange(20)); assert p==1 and hi==1 and abs(lo-s.TAIL**(1/20))<.01
    p,lo,hi=s.share_interval(np.ones(200),np.r_[np.zeros(180,int),np.arange(1,21)]); assert lo<.2      # nine tenths of the cases in one square
    assert s.share_interval(np.ones(5),np.zeros(5,int))[1:]==(0.,1.)
def one_large_unit():
    """The fourth review's world: a true share of one half, and one square with 100 of 119 cases. No false majority."""
    u=np.repeat(np.arange(20),[100]+[1]*19); z=np.random.default_rng(4522).integers(0,2,(400,20)); v=np.array([s.share_interval(x[u],u)[1:] for x in z]); assert (v[:,0]>.5).mean()<=.03 and (v[:,1]<.5).mean()<=.03
    x,k=np.repeat([1.,0],[32,8]),np.arange(40); assert s.share_interval(x,k)[1]>.6                                   # equal squares keep their power
def large_units_unlike_the_rest():
    """The fifth review's world: 34 units of 27 always yes, 30 of 16 always no, 3 of 466 by chance, so that exactly half are yes. All four outcomes, by their exact chances: a false majority in less than 2.5%, there and in the worst world our own search found."""
    from math import comb
    for M,L,A,a,B,b in ((3,466,34,27,30,16),(3,268,92,8,103,5),(2,1203,104,28,127,12)):
        u=np.repeat(np.arange(A+B+M),[a]*A+[b]*B+[L]*M); p=((A*a+B*b+M*L)/2-A*a)/(M*L); false=sum(comb(M,k)*p**k*(1-p)**(M-k) for k in range(M+1) if s.share_interval(np.repeat([1.,0,1,0],[A*a,B*b,k*L,(M-k)*L]),u)[1]>.5); assert false<=.025,false
def same_blocks_for_both():
    """The review's three blocks: two scores that agree wherever both exist differ by nothing."""
    assert s.ranked_gain([1,0,1],[3,2,n],[3,2,1])[0]==0 and s.ranked_gain([1,0,1,n],[3,2,1,5],[1,2,3,5])==(0.,.5,.5,3) and s.ranked_gain([1,0,0],[3,2,1],[1,2,3])[0]==1 and s.yardsticks("a","a","a")!=s.yardsticks("a","b","a")
def one_order_one_unit():
    """Blocks answered by one order are one unit, wherever they lie."""
    assert len(np.unique(s.merge(np.arange(20),np.zeros(20,int))))==1 and len(np.unique(s.merge([0,0,1,2,3],[-1,5,5,-1,-1])))==3
def figures_that_cannot_be():
    """Use below zero is no report; and a status that is not known decides nothing by itself."""
    assert s.no_use([[5,0,0,-1,0,0,0]])[0]==-1 and s.low_use([[100.]*10+[-5]*8])[0][0]==-1
    a,low,high=s.still_listed([[1,1,0,0,n,n],[1,1,1,0,0,n],[0,0,0,0,n,n],[1,0,0,0,0,0]],[[1]*6,[1]*6,[1]*6,[1,1,0,0,0,0]]); np.testing.assert_array_equal(a,[n,1,0,1]); assert low[0]==0 and high[0]==1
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
    # H9 with lost blocks: 14 rebounded, 56 lasted and 30 vanished on both sides. The true difference may be anywhere from -30 to +30 points.
    x=np.r_[np.ones(14),np.zeros(56),np.full(30,n)]; mean=lambda p:p[0].mean()-p[1].mean(); assert abs(mean(s.lost_against(x,x))+.30)<1e-9 and abs(mean(s.lost_for(x,x))-.30)<1e-9
    assert s.h9_verdict(mean(s.lost_against(x,x)),mean(s.lost_for(x,x)))=="not yet known"
    assert s.h9_verdict(.01,.3)=="supported" and s.h9_verdict(-.05,.08).startswith("counts against a diff") and s.h9_verdict(-.05,.3)=="not yet known"
def ties_half():
    """Tied scores sort nothing."""
    assert s.ranked_above([0,0,1,1],[3,3,3,3])==.5==s.ranked_above([1,1,0,0],[3,3,3,3]) and s.ranked_above([0,1,1],[1,1,2])==.75
def danger_ranks_high():
    """The review's example: the block that collapses has the lower margin. Unknown outcomes and empty paths take no part."""
    m=np.array([[[1.,-2,0]]*4,[[5.,4,3]]*4,[[n,n,n]]*4,[[9.,9,9],[9,9,9],[n,1,1],[n,1,1]]]); r=s.risk(m); assert r[0]==2 and r[1]==-3 and np.isnan(r[2]) and r[3]==-9
    assert s.ranked_above([1,0,1,n],r)==1 and np.isnan(s.ranked_above([1,1],[1,2]))
def uses_must_agree():
    """H2 and H5: no verdict that turns round with the use a cut is held against; and a draw without one side is no answer of zero."""
    assert s.h5_verdict((-.4,-.1),(-.5,-.2),(-.05,.05)).startswith("not yet known") and s.h5_verdict((-.4,-.1),(-.5,-.2),(-.3,-.05))=="supported" and s.h5_verdict((.1,.3),(.1,.3),(-.1,.1))=="counts against" and s.h5_verdict((n,n),(0,1),(0,1))=="described"
    assert s.h2_verdict("counts against","counts against","supported").startswith("not yet known") and s.h2_verdict("counts against","not yet known","counts against")=="counts against"
    # Two groups of need with opposite make-up: inside each, both sides answered alike.
    cell=np.repeat([0,0,1,1],[40,10,10,40]); near=np.repeat([True,False,True,False],[40,10,10,40]); y=np.where(cell==0,0,1)*1.; d=s.difference(y,near,cell,np.arange(100),np.random.default_rng(1),200); assert d[0]==0 and y[near].mean()<y[~near].mean()
    d=s.difference(np.ones(22),np.arange(22)<1,np.zeros(22,int),np.arange(22),np.random.default_rng(1),400); assert d[3]>.2 and np.isnan(d[1])
def few_losses_still_count():
    """The review's pairs: 500 for and 420 against remain of 1,000 where 80 against were lost. True of those left on record, not of all."""
    x=np.r_[np.ones(500),np.zeros(420)]; low=lambda k,N:k/N-1.96*(k/N*(1-k/N)/N)**.5; assert low(500,920)>.5>low(500,1000)
    assert s.reciprocal_verdict(low(500,920),low(500,1000),True)=="supported among wells still on record" and s.reciprocal_verdict(.52,.51,True)=="supported" and s.reciprocal_verdict(.6,.6,False)=="described" and s.reciprocal_verdict(.4,.4,True)=="not yet known"
def lost_from_view():
    """The review's world: held blocks that would rebound and unheld ones that would not both vanish."""
    u=np.array([1,n]*20); h=np.array([n,0]*20); a,b=s.lost_against(u,h); assert np.nanmean(u)-np.nanmean(h)==1 and a.mean()-b.mean()==0
def tight_and_pressed():
    """110% of recent use; then between 90 and 110% of the limit, both ends included."""
    t=s.h7_groups([110,111,80],[100,100,100]); assert t.tolist()==[1,0,1] and s.pressed([110,111,80],[99,111,71],t).tolist()==[1,0]
    assert np.isnan(s.h7_groups([n,100,0],[100,n,100])).all() and np.isnan(s.pressed([0],[0],[1]))[0]                 # nothing known, nothing sorted; a limit of zero has no ratio
    p=s.pressed([100]*3,[100,n,100],[1]*3); assert s.share_pressed(p)==(2/3,1.,2,3)
    assert s.pressed([100]*4,[90,110,111,130],np.ones(4,bool)).tolist()==[True,True,False,False]
def larger_use():
    """The review's world: 100 early, 150 before the signal, a limit cut to 135; and a weakened well, 100 early and 50 later, cut to 90."""
    assert (np.array([135,90])<=1.1*s.held_against(np.array([100.,100]),np.array([150.,50]))).all() and np.isnan(s.held_against(np.array([100.]),np.array([n])))[0]
CHECKS=(one_large_unit,large_units_unlike_the_rest,same_blocks_for_both,figures_that_cannot_be,danger_ranks_high,uses_must_agree,few_losses_still_count,larger_use,level_does_not_move,rights_without_use,zero_width,one_order_one_unit,bands_by_hand,both_counts,one_verdict_each,ties_half,lost_from_view,tight_and_pressed)
def moving(Q,quarter=.25,run=5,known=10):
    f=np.full(len(Q),-1); l=np.full(len(Q),n)
    for i,q in enumerate(Q):
        low=[t>=known and q[t]<quarter*np.sort(q[:t])[-5:].mean() for t in range(len(q))]
        for a in range(known,len(q)-run+1):
            if all(low[a:a+run]): f[i],l[i]=a,np.sort(q[:a])[-5:].mean(); break
    return f,l
def percentile(x,unit,tail=None):
    x=np.asarray(x,float); k=np.unique(unit,return_inverse=True)[1]; K=k.max()+1; W=np.random.default_rng(1).multinomial(K,np.full(K,1/K),500); d=(W@np.bincount(k,x))/np.maximum(W@np.bincount(k),1); return x.mean(),*np.quantile(d,[.025,.975])
def no_ceiling(x,unit,tail=s.TAIL):
    keep=s.independent_cases; s.independent_cases=lambda k:float(np.sum(k))
    try: return S_interval(x,unit,tail)
    finally: s.independent_cases=keep
def zero_for_nothing(*a,**k): d=S_difference(*a,**k); return (d[0],-.1,.1,0.)
def one_mean(y,side,cell,*a,**k): return (y[side].mean()-y[~side].mean(),0,0,0)
S_interval,S_difference=s.share_interval,s.difference
def ERRORS(): return (("each end of the share interval at 2.5%",("share_interval",lambda x,u:S_interval(x,u,.025)),large_units_unlike_the_rest),("each score ranked on its own blocks",("ranked_gain",lambda y,a,b:(s.ranked_above(y,a)-s.ranked_above(y,b),0,0,0)),same_blocks_for_both),
    ("a large unit counted as many independent cases",("share_interval",no_ceiling),one_large_unit),("use below zero read as low use",("reported",lambda Q:np.asarray(Q,float)),figures_that_cannot_be),
    ("an unknown status read as ended",("still_listed",lambda a,o:((np.nan_to_num(a)*o).sum(1)/np.sum(o,1)>=.5,)*3),figures_that_cannot_be),("a high margin ranked as danger",("risk",lambda m:np.nanmedian(np.nanmin(m,-1),-1)),danger_ranks_high),
    ("H5 on the larger use alone",("h5_verdict",lambda a,b,c:"supported" if a[1]<0 else "counts against" if a[0]>0 else "not yet known"),uses_must_agree),("H2 on the larger use alone",("h2_verdict",lambda a,b,c:a),uses_must_agree),
    ("groups of need mixed in H5",("difference",one_mean),uses_must_agree),("a draw without one side read as zero",("difference",zero_for_nothing),uses_must_agree),("size of H9 judged with lost blocks counted against it",("lost_for",lambda u,h:s.lost_against(u,h)),one_verdict_each),
    ("lost pairs below one in ten passed over",("reciprocal_verdict",lambda a,b,e:"supported" if a>.5 else "x"),few_losses_still_count),("an unknown use counted as not pressed, unsaid",("share_pressed",lambda p:(np.nansum(p)/len(p),)*2+(len(p),)*2),tight_and_pressed),
    ("the earlier level read again each year",("low_use",moving),level_does_not_move),("a missing report taken as no use",("no_use",lambda q,run=5:old_no(np.nan_to_num(np.asarray(q,float)))),rights_without_use),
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
        except (AssertionError,TypeError): print("CAUGHT",name)
        else: raise SystemExit(f"NOT CAUGHT: {name}")
        finally: setattr(s,k,old)
    print("ALL CHECKS PASSED, EVERY OLD ERROR CAUGHT")
