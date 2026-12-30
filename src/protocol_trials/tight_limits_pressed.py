"""H7 after the ruling of December 30: does pumping fall more under tight limits, and does it end up pressed against them?
Invented blocks of one area, real rainfall (the world of binding_inside_area.py), with the control ten years earlier.
pressed: more than half of the tight-limit blocks use, on average over the five years from the order, between 90 and 110% of their limit (upper end ruled December 30, after this trial).
Run: python src/protocol_trials/tight_limits_pressed.py"""
import sys,os,warnings; sys.path[:0]=[os.path.dirname(os.path.abspath(__file__)),os.path.join(os.path.dirname(os.path.abspath(__file__)),"..")]
import numpy as np, binding_inside_area as c, secondary_rules as s
START,BACK=28,10
def area(g,B,world,wander=.1):
    q,lim=c.area(g,B,2,START,"nobody",wander); before=q[:,START-5:START].mean(1); tight=s.h7_groups(lim,before)==1; y=slice(START,START+5); n=B; noise=np.exp(.05*g.standard_normal((B,5)))
    if world in ("limits hold","limits hold, and a shock"): q[:,y]=np.minimum(q[:,y],lim[:,None]*np.exp(-abs(np.log(noise))))
    if world=="all cut alike": q[:,y]*=.8
    if world=="shock on tight places, order without effect": q[tight,y]*=.7        # a pest, a price or a broken pump that has nothing to do with the order
    if world=="limits hold, and a shock": q[tight,y]*=.7
    if world=="tight places move to another crop": q[tight,y]=before[tight,None]*.3*noise[tight]
    if world=="wells give out under tight places": q[tight,y]*=np.clip(1-.12*np.arange(1,6),.1,1)[None]
    if world=="limits ignored, and a mild shock": q[tight,y]=np.maximum(q[tight,y]*.85,lim[tight,None]*1.15)
    return q,lim
def trial(g,B,world,line=.9,boots=200):
    q,lim=area(g,B,world); d={}
    for k,t in (("now",START),("then",START-BACK)): b=q[:,t-5:t].mean(1); d[k]=(s.h7_groups(lim,b)==1,np.log(q[:,t:t+5].mean(1)/b))
    if min(min(x[0].sum(),(~x[0]).sum()) for x in d.values())<5: return None
    cl=np.arange(B)//4; K=cl.max()+1; W=np.r_[np.ones((1,B)),g.multinomial(K,np.full(K,1/K),boots)[:,cl]]
    f=lambda b,x:(W@(b*x))/np.maximum(W@b.astype(float),1e-9)-(W@(~b*x))/np.maximum(W@(~b).astype(float),1e-9)
    e=f(*d["now"])-f(*d["then"]); lo,hi=np.quantile(e[1:],[.025,.975]); tight=d["now"][0]; use=q[:,START:START+5].mean(1)/lim
    return [e[0],s.h7_verdict(lo,hi).startswith("supported"),*[(use[tight]>=x).mean()>.5 for x in (.8,.85,.9,.95)],np.mean((use[tight]>=.9)&(use[tight]<=1.05))>.5,s.pressed(lim,q[:,START:START+5].mean(1),tight).mean()>.5,np.mean(use[tight]>=.9),np.mean(use[tight]>1.1)]
if __name__=="__main__":
    warnings.simplefilter("ignore"); print("blocks | world | mean effect | pumping fell more under tight limits (supported) | and pressed, line at 80, 85, 90, 95% | and within 90 to 105%, 90 to 110% | share of tight places at 90% or more, share above 110%")
    for B in (40,100):
        for w in ("limits hold","limits hold, and a shock","order changes nothing","all cut alike","shock on tight places, order without effect","tight places move to another crop","wells give out under tight places","limits ignored, and a mild shock"):
            R=np.array([x for x in (trial(np.random.default_rng([r,B,11]),B,w) for r in range(300)) if x is not None],float); sup=R[:,1]
            print(f"{B} | {w} | {R[:,0].mean():+.2f} | {sup.mean():.0%} | "+", ".join(f"{(sup*R[:,k]).mean():.0%}" for k in (2,3,4,5))+" | "+", ".join(f"{(sup*R[:,k]).mean():.0%}" for k in (6,7))+f" | {R[:,8].mean():.0%}, {R[:,9].mean():.0%}")
