"""H9, first question: blocks that leave the record after a cut. Made-up blocks, four to a square, equal numbers of each kind.
survivors: only blocks still in view are read. worst: the interval is taken with every lost block counted
against the prediction (an unheld one as not rebounding, a held one as rebounding), and support needs it above zero. Run: python src/protocol_trials/rebound_lost_blocks.py"""
import sys; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np, secondary_rules as s
def run(g,n,pu,pb,lost,linked):
    """linked: held blocks that would rebound, and unheld ones that would not, are the ones that leave."""
    k=n//4; draw=lambda p:(g.random(n)<np.repeat(np.clip(p+.15*g.standard_normal(k),0,1),4)).astype(float); u,b=draw(pu),draw(pb)
    go=lambda x,bad:np.where(g.random(n)<(np.where(x==bad,2*lost,0) if linked else lost),np.nan,x); u,b=go(u,0),go(b,1); sq=np.arange(n)//4
    W=g.multinomial(k,np.full(k,1/k),300)[:,sq]; m=lambda x:(W@np.nan_to_num(x))/np.maximum(W@np.isfinite(x),1); q=lambda u,b:np.quantile(m(u)-m(b),[.025,.975])
    one,low,high=q(u,b),q(*s.lost_against(u,b)),q(*s.lost_for(u,b)); size=lambda hi:"10 points or more" in s.h9_verdict(-1,hi)
    return one[0]>0,low[0]>0,size(one[1]),size(low[1]),size(high[1])
if __name__=="__main__":
    print("blocks of each kind | share rebounding, unheld and held | share lost | lost at random: survivors, worst | lost blocks chosen by how they behave: survivors, worst")
    for n in (40,80,160):
        for pu,pb in ((.3,.3),(.3,.1),(.5,.1)):
            for lost in (0,.05,.1,.2):
                r=[np.mean([run(np.random.default_rng([i,n,int(10*pu),int(10*pb),int(100*lost),l]),n,pu,pb,lost,l)[:2] for i in range(400)],0) for l in (0,1)]; print(f"{n} | {pu:.0%}, {pb:.0%} | {lost:.0%} | {r[0][0]:.0%}, {r[0][1]:.0%} | {r[1][0]:.0%}, {r[1][1]:.0%}")
    # Ruling out a difference of 10 points where the true one is 20: only the end with lost blocks counted for the prediction may do it.
    print("size | blocks of each kind | share rebounding | share lost | wrongly rules out 10 points: survivors, against the prediction, for it (the rule) | lost: held that last and unheld that rebound")
    def hides(g,n,lost):
        k=n//4; f=lambda p:(g.random(n)<np.repeat(np.clip(p+.15*g.standard_normal(k),0,1),4)).astype(float); u,b=f(.3),f(.1); u=np.where((u==1)&(g.random(n)<lost/.3),np.nan,u); b=np.where((b==0)&(g.random(n)<lost/.9),np.nan,b)
        W=g.multinomial(k,np.full(k,1/k),300)[:,np.arange(n)//4]; m=lambda x:(W@np.nan_to_num(x))/np.maximum(W@np.isfinite(x),1); return ["10 points or more" in s.h9_verdict(-1,np.quantile(m(x)-m(y),.975)) for x,y in ((u,b),s.lost_against(u,b),s.lost_for(u,b))]
    for n in (80,160,400):
        for lost in (0,.1,.2): r=np.mean([hides(np.random.default_rng([i,n,int(100*lost)]),n,lost) for i in range(400)],0); print(f"{n} | 30%, 10% | {lost:.0%} | "+", ".join(f"{x:.0%}" for x in r))
    print("the same where no difference exists (10%, 10%), lost at random")
    for n in (160,400,1000):
        for lost in (0,.05): r=np.mean([run(np.random.default_rng([i,n,7,int(100*lost)]),n,.1,.1,lost,0)[2:] for i in range(200)],0); print(f"{n} | 10%, 10% | {lost:.0%} | "+", ".join(f"{x:.0%}" for x in r))
