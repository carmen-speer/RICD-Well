"""How to read the state of a site before a drought. Made-up sites only."""
import numpy as np  # run: python src/protocol_trials/drought_weakness.py
g=np.random.default_rng(20261227)
def auc_in_bands(x,y,m,width=5.):
    """Chance that a site that collapses is ranked above one of similar margin that does not."""
    num=den=0
    for b in np.unique(m//width):
        k=m//width==b; a,c=x[k&y],x[k&~y]
        if len(a) and len(c):
            r=(a[:,None]>c).mean()+.5*(a[:,None]==c).mean(); w=len(a)*len(c); num+=w*r; den+=w
    return num/den if den else np.nan
def world(N,before,respond):
    T=20; d0=14                                   # 14 years, then a drought of 3
    S=g.uniform(.08,.25,N); E=g.uniform(.15,.6,N)/1.0; mult=g.uniform(.6,3.2,N); Q=np.minimum(E*mult,.75)
    u=g.standard_normal((N,T))*.4+.6*g.standard_normal(T)
    short=np.zeros(T); short[d0:d0+3]=[1.,1.2,.8]
    if before=="wet": u[:,d0-5:d0]+=1.6
    if before=="dry": u[:,d0-5:d0]-=1.0
    r=g.uniform(-.25,.45,N) if respond else np.full(N,.15)     # how pumping answers a dry year
    dry=short-.35*u
    inflow=E[:,None]*(1+.30*u)-.55*E[:,None]*short; pump=Q[:,None]*np.exp(r[:,None]*dry+.10*g.standard_normal((N,T)))
    h=np.zeros((N,T+1)); h[:,0]=g.uniform(4,60,N)
    drop=(inflow-pump)/S[:,None]; h[:,1:]=h[:,[0]]+np.cumsum(drop,1); H=h+.2*g.standard_normal(h.shape)
    m=H[:,d0]; live=(H[:,:d0+1]>0).all(1)&(m<30)
    dead=((H[:,d0+1:d0+4]<=0)&(H[:,d0+2:d0+5]<=0)).any(1)
    late=~dead&((H[:,d0+4:T]<=0)&(H[:,d0+5:T+1]<=0)).any(1)
    x=np.arange(5); sl=np.median(np.stack([(H[:,d0-4+j]-H[:,d0-4+i])/(j-i) for i in x for j in x if j>i],1),1)
    Sh=S*np.exp(.3*g.standard_normal(N)); Ehat=(np.diff(H[:,:d0+1],axis=1)*Sh[:,None]+pump[:,:d0]).mean(1)
    bal=(Ehat-pump[:,d0-5:d0].mean(1))/Sh; debt=np.maximum(0,-(H[:,d0]-H[:,0]))
    past=np.array([np.polyfit(dry[i,:d0],np.log(pump[i,:d0]),1)[0] for i in range(N)])
    k=live; return [a[k] for a in (m,dead,late,-sl,-bal,past,r)]
for before in("ordinary","wet","dry"):
    for respond in(False,True):
        out=[]
        for _ in range(12):
            m,dead,late,sl,bal,past,r=world(1500,before,respond)
            z=lambda v:(v-v.mean())/v.std()
            out.append([len(m),dead.sum(),late.sum(),auc_in_bands(sl,dead,m),auc_in_bands(bal,dead,m),auc_in_bands(past,dead,m),auc_in_bands(r,dead,m),auc_in_bands(sl,(late)[~dead],m[~dead]) if False else auc_in_bands(sl[~dead],late[~dead],m[~dead]),auc_in_bands(bal[~dead],late[~dead],m[~dead])])
        a=np.nanmean(out,0); print(f"{before:9s} years before, answers differ {respond}: sites {a[0]:.0f}, fell in drought {a[1]:.0f}, fell later {a[2]:.0f} | in drought: falling level {a[3]:.3f}, balance {a[4]:.3f}, own past answer {a[5]:.3f} (true {a[6]:.3f}) | later: level {a[7]:.3f}, balance {a[8]:.3f}")
