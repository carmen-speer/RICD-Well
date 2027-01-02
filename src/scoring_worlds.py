"""Made-up places with whole histories, for src/scoring.py: sites, water rights, dated copies, droughts. No Kansas record."""
import numpy as np
from calibration import ACRES, distances
from scoring import Copy, Place
def place(seed,sites=250,first=1990,last=2026,truth="balance",gaps=.01,copies=True,size=(150,200),windfall=.3,bad_floor=.05,whole_block=False,wrong=(.1,.12),late=0.,leak=0.,hint="fall",start=(45,110),change=.4,poor=(0.,1.5),slow_truth=0.,first_reports=False,ground_of=None,rain=None):
    """truth 'balance': the level answers to pumping less inflow. 'unrelated': it wanders by itself and pumping says nothing,
    so that the tracker has no advantage to show. windfall: share of sites with extra inflow for some years, then none.
    whole_block: the level answers to every right within the block, neighbours' rights included, which matters once sites lie close.
    wrong: share of first reports later corrected, and the size of the correction; late: share missing at first and reported later.
    leak: corrected reports carry a hint of the fall still to come, so that only a reader of corrected reports can use it.
    hint: what it leans toward: "fall", over the next three years; "far", over the three years after those; "floor", raised only at sites that
    reach their floor within six years, lowered a little elsewhere; "one report", the fall again, but in one report of four and four times as strong;
    "zeros", a share of reports (leak) turned into zeros where the site falls less than most; "inside", the fall within its own third alone,
    so that the thirds as wholes show nothing.
    slow_truth: first reports understate pumping where the site goes on to fall, by this much, and the correction is honest and right.
    first_reports: returns the reports as first said, for every year, in place of the made-up place.
    start: thickness at first, lowest and highest; change: share of sites whose pumping changes for good.
    ground_of: None, yields that rest on no material; "table", every material gives exactly the table's value; "off", each has a value of its own, the same
    at every site that holds it, somewhere in the table's range. Sites hold a few of the table's entries, alike among neighbours, and the logs
    know their shares only roughly. The place then carries `holds`.
    rain: ({division: {year: index}}, effect on inflow, effect on pumping, droughts), as `weather` makes it; each effect a share for one standard deviation; the droughts are then those of this record.
    poor: share of Januaries measured badly, and their error in feet; the place then carries an error for each January."""
    g=np.random.default_rng([seed,77]); N=last-first+1; T=N-1; xy=g.uniform(0,1,(sites,2))*size; div=(xy[:,0]//50).astype(int); dist=np.where(xy[:,1]>190,-1,(xy[:,1]//40).astype(int)); R=2.
    m=g.integers(4,9,sites); right=np.arange(m.sum()); owner=np.repeat(np.arange(sites),m); P=xy[owner]+g.uniform(-1.2,1.2,(len(owner),2)); year=np.arange(first,last)
    dry=[(d,y,y+n-1) for d in range(3) for y,n in ((2002,2),(2011,2),(2022,1))]; short=np.zeros((3,T))
    if rain: dry=rain[3]
    for d,a,b in dry: short[d,(year>=a)&(year<=b)]=not rain
    S=np.clip(.15+.03*g.standard_normal(sites),.06,.28); holds=None
    if ground_of: S,holds,read=ground_shares(seed,xy,ground_of)
    inflow=g.uniform(.05,.25,sites); total=g.lognormal(np.log(.32),.35,sites)
    step=g.integers(6,T-6,sites); kind=g.choice(4,sites,p=[.6,.15,.15,.1] if change==.4 else [1-change,change*3/8,change*3/8,change/4]); f=np.ones((sites,T)); col=np.arange(T)
    for i in range(sites):
        if kind[i]==1: f[i,col>=step[i]]=.6
        if kind[i]==2: f[i,col>=step[i]]=1.5
    wet=np.zeros((sites,T)); w=g.random(sites)<windfall; a=g.integers(4,T-8,sites)
    for i in np.flatnonzero(w): wet[i,a[i]:a[i]+7]=g.uniform(.6,1.)*total[i]
    weather=g.standard_normal((3,T)); q=total[:,None]*f*np.exp(.25*short[div]+.08*g.standard_normal((sites,T))); e=inflow[:,None]*(1-.6*short[div])+wet+.03*weather[div]
    if rain: x=np.array([[rain[0][d][y] for y in year] for d in range(3)])[div]; q=q*np.exp(-rain[2]*x); e=e+inflow[:,None]*rain[1]*x
    if whole_block:
        g2=np.random.default_rng([seed,8]); size_=g2.lognormal(0,.6,len(owner)); size_/=np.bincount(owner,size_)[owner]; mine=(q*np.pi*R*R*ACRES)[owner]*size_[:,None]; near=distances(xy,P)<=R; mine=mine*q.mean()/((near@mine).mean()/(np.pi*R*R*ACRES)); q=(near@mine)/(np.pi*R*R*ACRES)     # the same pumping on average as without neighbours
    dh=(e-q)/S[:,None] if truth=="balance" else -1.1+1.6*g.standard_normal((sites,T))+np.cumsum(.25*g.standard_normal((sites,T)),1)
    h0=g.uniform(*start,sites); h=np.maximum(h0[:,None]+np.c_[np.zeros(sites),np.cumsum(dh,1)],2.)+.1*g.standard_normal((sites,N)); h[g.random(h.shape)<gaps]=np.nan
    error=np.full(h.shape,.1)
    if poor[0]: g3=np.random.default_rng([seed,10]); error=np.where(g3.random(h.shape)<poor[0],poor[1],.1); h=h+np.sqrt(error**2-.1**2)*g3.standard_normal(h.shape)
    # What a block pumps, seen through the rights of every site inside it: split its use among its own rights.
    share=g.dirichlet(np.ones(1)*2,len(owner)).ravel(); own=g.lognormal(0,.6,len(owner)); own/=np.bincount(owner,own)[owner]
    Q=mine if whole_block else (q*np.pi*R*R*ACRES)[owner]*own[:,None]; true=Q.copy(); force=np.ones(Q.shape,bool); Q[g.random(Q.shape)<gaps/2]=np.nan
    old=[]; honest=Q
    if leak:
        ahead=lambda a,b:np.array([-(h[:,min(t+b,T)]-h[:,min(t+a,T)])/max(min(t+b,T)-min(t+a,T),1) for t in range(T)]).T
        fall=ahead(1,4) if hint!="far" else ahead(4,7)
        if hint=="floor": fall=np.array([(np.nan_to_num(h[:,t+1:t+7],nan=1e9)<=30).any(1) for t in range(T)]).T.astype(float)
        if hint=="inside":
            third=np.digitize(fall,np.nanquantile(fall,(1/3,2/3)))
            for c in range(3): k=(third==c)&np.isfinite(fall); fall[k]=(fall[k]-fall[k].mean())/fall[k].std()
        fall=np.nan_to_num((fall-np.nanmean(fall))/np.nanstd(fall)); lean=leak*np.clip(fall,-2,2)[owner]
        if hint=="one report": lean=lean*4*(np.random.default_rng([seed,11]).random(lean.shape)<.25)
        Q=honest*np.exp(lean) if hint!="zeros" else np.where((fall[owner]<0)&(np.random.default_rng([seed,12]).random(honest.shape)<leak),honest*0,honest)
    first_said=honest
    if slow_truth: a=np.array([-(h[:,min(t+4,T)]-h[:,min(t+1,T)])/max(min(t+4,T)-min(t+1,T),1) for t in range(T)]).T; first_said=honest*np.exp(-slow_truth*np.clip(np.nan_to_num((a-np.nanmean(a))/np.nanstd(a)),-2,2)[owner])
    if first_reports: return first_said
    if copies:
        for y in (2018,2021,2024):
            c=np.where(year[None]>=y-3,first_said,Q); off=(np.random.default_rng([seed,5]).random(Q.shape)<wrong[0])&(year[None]>=y-3); c=np.where(off,c*np.exp(np.random.default_rng([seed,6]).normal(0,wrong[1],Q.shape)),c); c=np.where((np.random.default_rng([seed,9]).random(Q.shape)<late)&(year[None]>=y-3),np.nan,c); c[:,year>=y]=np.nan; old.append(Copy(y,c,force&(year<y),np.broadcast_to(year<y,c.shape).copy()))
    floor=np.where(g.random(sites)<.2,22.,30.); since=np.full(sites,1994); lost=g.random(sites)<bad_floor; floor[lost]=np.nan; since[lost]=-1; bed=g.uniform(2000,2600,sites)
    S1=np.repeat((np.clip(S+.02*g.standard_normal(sites),.05,.3) if holds is None else read)[:,None],N,1); S2=np.full((sites,N),.02); ground=lambda change:dict(s_mean=S1,s_error=S2,floor=floor,since=since,**({} if holds is None else dict(holds=np.repeat(holds[:,None],N,1))))          # yields and floors here rest on no log, so that a change of the rock leaves them
    return Place(name=np.array([f"site {i}" for i in range(sites)]),xy=xy,division=div,district=dist,first=first,level=h+bed[:,None],bed=bed,floor=floor,since=since,q=Q,force=force,
        points=dict(right=right,xy=P,share=np.ones((len(right),T))),radius=R,s_mean=S1,s_error=S2,ground=ground,droughts=tuple(dry),range_miles=10.,side=24.,copies=tuple(old),sigma=error if poor[0] else .1,holds=None if holds is None else np.repeat(holds[:,None],N,1))
def weather(seed,effect_in=.4,effect_pumping=.12):
    """A made-up climate: the real rainfall of three Kansas divisions, moved round by a number of years of its own, so that wet and dry years follow one another as they do there. Gives the `rain` of `place`."""
    import climate
    from find_droughts import droughts, load
    r=load(); shift=int(np.random.default_rng([seed,23]).integers(0,125)); x={}; dry=[]
    for d,k in enumerate(sorted(r)[:3]):
        y=sorted(r[k]); v={a:r[k][y[(i+shift)%len(y)]] for i,a in enumerate(y)}; x[d]=climate.index(v); dry+=[(d,a[0],a[-1]) for a in droughts(v)[0] if a[-1]>=1990]
    return x,effect_in,effect_pumping,dry
def ground_shares(seed,xy,how):
    """how: "table", the table is right; "off", each material has a value of its own; "ends", one that lies mostly near an end of its range; "together", they lean the same way.
    True yield of each site, the shares of materials as five rough logs have them, and the yield that they and the table give."""
    from materials import ENTRIES, VALUE, drawn
    g=np.random.default_rng([seed,21]); E=len(ENTRIES); B=len(xy); cell=np.unique(np.floor(xy/30).astype(int),axis=0,return_inverse=True)[1].ravel(); near=g.dirichlet(np.full(E,.12),cell.max()+1); w=np.stack([g.dirichlet(40*near[c]+1e-3) for c in cell]); seen=np.stack([g.dirichlet(60*x+1e-3) for x in w])
    v=VALUE if how=="table" else drawn(1,lambda *a:np.random.default_rng([seed,22]+[ord(c) for c in str(a[-1])]),**{"off":{},"ends":dict(weight=1.),"together":dict(together=.8)}[how])[:,0]; return w@v,seen,seen@VALUE
