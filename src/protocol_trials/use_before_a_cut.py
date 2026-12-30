"""H2 and H5: which use is a lowered limit held against? Made-up blocks whose use fades, holds, grows, or is cut by choice before the signal.
early: mean of the first five known years. recent: mean of the five years before the signal. larger: the larger of the two.
rule: H5 as registered, the larger use within groups of need, and support only if early and recent use taken alone say the same.
Run: python src/protocol_trials/use_before_a_cut.py"""
import sys; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np, secondary_rules as s
from scipy.special import ndtr
def blocks(g,N,act,grow,fade,shrink=0.,idle=0.):
    """act: chance that managers set a limit 10 to 30% below what the block would now use with water enough. Others keep or trim an ample limit.
    shrink: chance that the farm needs only 40 to 60% of its early water, by its own choice, before any signal.
    idle: chance that managers only take back water nobody uses any more, down to 1.3 to 1.6 times recent use."""
    sq=np.arange(N)//5; z=.55*g.standard_normal(sq.max()+1)[sq]+(1-.55**2)**.5*g.standard_normal(N)
    early=np.exp(.3*g.standard_normal(N)); wish=early*np.where(g.random(N)<grow,g.uniform(1.2,1.7,N),g.uniform(.95,1.05,N)); ample=np.maximum(early,wish)*g.uniform(1.15,2.5,N)
    wish=wish*np.where(g.random(N)<shrink,g.uniform(.4,.6,N),1.); recent=wish*np.where(g.random(N)<fade,g.uniform(.4,.9,N),1.)*np.exp(.05*g.standard_normal(N))
    real=ndtr(z)<act; trim=~real&(g.random(N)<.35); limit=np.where(real,wish*g.uniform(.7,.9,N),np.where(trim,ample*g.uniform(.8,.95,N),ample)); cut=real|trim
    if idle: back=~real&(g.random(N)<idle); limit=np.where(back,np.minimum(ample,recent*g.uniform(1.3,1.6,N)),limit); cut|=back
    return sq,real,{k:cut&(limit<=1.1*u) for k,u in (("early",early),("recent",recent),("larger",s.held_against(early,recent)))}
K=("early","recent","larger")
if __name__=="__main__":
    print("H2, 100 blocks | true share answered | use that grew, faded, was cut by choice | read as answered: early, recent, larger | says high entropy (share without an answer above half) | counts against: early, recent, larger | rule: supported, counts against")
    for act in (.15,.7):
        for grow,fade,shrink,idle in ((0,0,0,0),(.5,0,0,0),(0,.5,0,0),(.4,.4,0,0),(0,0,.5,0),(0,0,.8,.8)):
            R=[]
            for r in range(300):
                sq,real,b=blocks(np.random.default_rng([r,int(100*act),int(10*grow),int(10*fade),int(10*shrink)]),100,act,grow,fade,shrink,idle); v=[s.share_verdict(*s.share_interval(~b[k],sq)[1:],20,100) for k in K]; R.append([real.mean()]+[b[k].mean() for k in K]+[x=="supported" for x in v]+[x=="counts against" for x in v]+[s.h2_verdict(v[2],v[0],v[1])==x for x in ("supported","counts against")])
            m=np.mean(R,0); print(f"  | {m[0]:.2f} | {grow:.0%}, {fade:.0%}, {shrink:.0%}{', and unused water taken back' if idle else ''} | "+", ".join(f"{x:.2f}" for x in m[1:4])+" | "+", ".join(f"{x:.0%}" for x in m[4:7])+" | "+", ".join(f"{x:.0%}" for x in m[7:10])+" | "+", ".join(f"{x:.0%}" for x in m[10:]),flush=True)
    print("H5, 300 blocks | managers answer | world | says weaker near the floor: early, recent, larger; larger within groups of need; rule | counts against: rule | draws without a value")
    for gap,said in ((0.,"alike"),(.3,"less near the floor")):
        for name in ("alike in everything","use near the floor grew first","use near the floor faded","use well above the floor was cut by choice","use well above the floor was cut by choice, and unused water taken back everywhere","small farms answered less, and lie near the floor"):
            R=[]
            for r in range(300):
                g=np.random.default_rng([r,len(name),int(10*gap)]); near=np.arange(300)%5<2; small=g.random(300)<np.where(near,.8,.2) if name.startswith("small") else np.zeros(300,bool)
                act=np.where(small,.15,.65) if name.startswith("small") else np.full(300,.5); act=np.where(near,np.maximum(act-gap,.05),act)
                at=lambda word,side:np.where(side,.8,0.) if word in name else 0.; sq,real,b=blocks(g,300,act,at("grew",near),at("faded",near),at("by choice",~near),.8 if "taken back" in name else 0.)
                one=np.zeros(300,int); d=lambda k,c,q:s.difference(b[k],near,c,sq,np.random.default_rng(q),400); v=[d(k,one,1) for k in K]; w=[d(k,small,2) for k in ("larger","early","recent")]
                say=s.h5_verdict(*(x[1:3] for x in w)); R.append([x[2]<0 for x in v]+[w[0][2]<0,say=="supported",say=="counts against",w[0][3]])
            m=np.mean(R,0); print("  |",said,"|",name,"|",", ".join(f"{x:.0%}" for x in m[:5]),"|",f"{m[5]:.0%} | {m[6]:.1%}",flush=True)
