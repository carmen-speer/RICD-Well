"""H9, first question: blocks that leave the record after a cut. Made-up blocks, four to a square, equal numbers of each kind.
survivors: only blocks still in view are read. worst: the interval is taken with every lost block counted
against the prediction (an unheld one as not rebounding, a held one as rebounding), and support needs it above zero. Run: python src/protocol_trials/rebound_lost_blocks.py"""
import sys; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np, secondary_rules as s
def run(g,n,pu,pb,lost,linked):
    """linked: held blocks that would rebound, and unheld ones that would not, are the ones that leave."""
    k=n//4; draw=lambda p:(g.random(n)<np.repeat(np.clip(p+.15*g.standard_normal(k),0,1),4)).astype(float); u,b=draw(pu),draw(pb)
    go=lambda x,bad:np.where(g.random(n)<(np.where(x==bad,2*lost,0) if linked else lost),np.nan,x); u,b=go(u,0),go(b,1); sq=np.arange(n)//4
    W=g.multinomial(k,np.full(k,1/k),300)[:,sq]; m=lambda x:(W@np.nan_to_num(x))/np.maximum(W@np.isfinite(x),1); low=lambda u,b:np.quantile(m(u)-m(b),.025)>0; return low(u,b),low(*s.lost_against(u,b))
if __name__=="__main__":
    print("blocks of each kind | share rebounding, unheld and held | share lost | lost at random: survivors, worst | lost blocks chosen by how they behave: survivors, worst")
    for n in (40,80,160):
        for pu,pb in ((.3,.3),(.3,.1),(.5,.1)):
            for lost in (0,.05,.1,.2):
                r=[np.mean([run(np.random.default_rng([i,n,int(10*pu),int(10*pb),int(100*lost),l]),n,pu,pb,lost,l) for i in range(400)],0) for l in (0,1)]; print(f"{n} | {pu:.0%}, {pb:.0%} | {lost:.0%} | {r[0][0]:.0%}, {r[0][1]:.0%} | {r[1][0]:.0%}, {r[1][1]:.0%}")
