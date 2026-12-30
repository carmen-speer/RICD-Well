"""H6: how many separate events does a forward test need? Made-up places whose sites collapse in groups.
An event is a group of neighbours that fall together; forecasts of neighbours tend to be right or wrong together.
Run: python src/protocol_trials/forward_events.py"""
import sys; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.special import ndtri
def world(g,events,quiet,lead,hit=.80,false=.05,alike=.6,size=2.):
    """Hits and false alarms of tracker, straight line and constant percentage. lead: what the tracker truly scores above both."""
    n=1+g.poisson(np.exp(.8*g.standard_normal(events))*(size-1)); u=np.r_[np.repeat(np.arange(events),n),events+np.arange(quiet)//8]; y=np.r_[np.ones(n.sum()),np.zeros(quiet)]; K=u.max()+1
    f=[]
    common=g.standard_normal((K,1))*.7+g.standard_normal((K,3))*.51**.5; own=g.standard_normal((len(u),1))*.7+g.standard_normal((len(u),3))*.51**.5
    z=alike**.5*common[u]+(1-alike)**.5*own; base=np.array([0,0,0]) if lead==0 else np.array([lead,0,0])
    return y,z<ndtri(np.clip(np.where(y[:,None]==1,hit+base,false),0,.999)),u
def J(w,y,f): a=w*(y==1); b=w*(y==0); return (a@f)/np.maximum(a.sum(-1),1e-9)[...,None]-(b@f)/np.maximum(b.sum(-1),1e-9)[...,None]
if __name__=="__main__":
    print("separate events | collapses | tracker no better: scores above both, by chance; and by 10 points or more | tracker truly 4 points ahead: scores above both; scores below one of them | spread of the lead over the stronger rival (points)")
    for e in (3,5,10,20,40,80):
        out=[]
        for lead in (0,.04):
            T=[]
            for r in range(1500):
                y,f,u=world(np.random.default_rng([r,e,int(100*lead)]),e,40*e,lead); j=J(np.ones(len(y)),y,f.astype(float)); d=j[0]-j[1:].max(); T.append((d>0,d>=.1,d<0,d,y.sum()))
            out.append(np.array(T,float))
        a,b=out; print(f"{e} | {a[:,4].mean():.0f} | {a[:,0].mean():.0%}; {a[:,1].mean():.0%} | {b[:,0].mean():.0%}; {b[:,2].mean():.0%} | {100*b[:,3].std():.0f}")
