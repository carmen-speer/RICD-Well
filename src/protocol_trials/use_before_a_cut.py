"""H2 and H5: which use is a lowered limit held against? Made-up blocks whose use fades, holds or grows before the signal.
early: mean of the first five known years. recent: mean of the five years before the signal. larger: the larger of the two.
Run: python src/protocol_trials/use_before_a_cut.py"""
import sys; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np, secondary_rules as s
from scipy.special import ndtr
def blocks(g,N,act,grow,fade,near=None,need=None):
    """act: chance that managers set a limit 10 to 30% below what the block would now use with water enough. Others keep or trim an ample limit."""
    sq=np.arange(N)//5; z=.55*g.standard_normal(sq.max()+1)[sq]+(1-.55**2)**.5*g.standard_normal(N)
    early=np.exp(.3*g.standard_normal(N)); wish=early*np.where(g.random(N)<grow,g.uniform(1.2,1.7,N),g.uniform(.95,1.05,N)); recent=wish*np.where(g.random(N)<fade,g.uniform(.4,.9,N),1.)*np.exp(.05*g.standard_normal(N))
    real=ndtr(z)<act; ample=np.maximum(early,wish)*g.uniform(1.15,2.5,N); trim=~real&(g.random(N)<.35)
    limit=np.where(real,wish*g.uniform(.7,.9,N),np.where(trim,ample*g.uniform(.8,.95,N),ample)); cut=real|trim
    return sq,real,{k:cut&(limit<=1.1*u) for k,u in (("early",early),("recent",recent),("larger",s.held_against(early,recent)))}
K=("early","recent","larger")
if __name__=="__main__":
    print("H2, 100 blocks | true share answered | use that grew, faded | read as answered: early, recent, larger | says high entropy (share without an answer above half): early, recent, larger")
    for act in (.15,.7):
        for grow,fade in ((0,0),(.5,0),(0,.5),(.4,.4)):
            R=[]
            for r in range(300):
                sq,real,b=blocks(np.random.default_rng([r,int(100*act),int(10*grow),int(10*fade)]),100,act,grow,fade); R.append([real.mean()]+[b[k].mean() for k in K]+[s.share_verdict(*s.share_interval(~b[k],sq)[1:],20,100)=="supported" for k in K])
            m=np.mean(R,0); print(f"  | {m[0]:.2f} | {grow:.0%}, {fade:.0%} | "+", ".join(f"{x:.2f}" for x in m[1:4])+" | "+", ".join(f"{x:.0%}" for x in m[4:]))
    print("H5, 300 blocks, managers answer alike near the floor and above it | world | says weaker near the floor: early, recent, larger; larger within groups of need")
    for name in ("alike in everything","use near the floor grew first","use near the floor faded","small farms answered less, and lie near the floor"):
        R=[]
        for r in range(300):
            g=np.random.default_rng([r,len(name)]); near=np.arange(300)%5<2; small=g.random(300)<np.where(near,.8,.2) if name.startswith("small") else np.zeros(300,bool)
            act=np.where(small,.1,.6) if name.startswith("small") else .4
            sq,real,b=blocks(g,300,act,np.where(near,.8,0.) if "grew" in name else 0.,np.where(near,.8,0.) if "faded" in name else 0.); W=g.multinomial(60,np.full(60,1/60),400)[:,sq].astype(float)
            d=lambda y,m:(W@(y*near*m))/np.maximum(W@(near*m*1.),1e-9)-(W@(y*~near*m))/np.maximum(W@(~near*m*1.),1e-9)
            v=[np.quantile(d(b[k],np.ones(300,bool)),.975)<0 for k in K]; w=[(near&(small==q)).sum() for q in (0,1)]; v.append(np.quantile(sum(w[q]*d(b["larger"],small==q) for q in (0,1) if w[q])/sum(w),.975)<0); R.append(v)
        print("  |",name,"|",", ".join(f"{x:.0%}" for x in np.mean(R,0)))
