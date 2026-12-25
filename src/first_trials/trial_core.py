import sys,numpy as np
sys.path.insert(0,str(__import__('pathlib').Path(__file__).parent/'model_v0_2'))
import well_model as M, well_worlds as W
from dataclasses import replace
ARMS=('A1','A2','A3','A4','A5','A6','A7','A8_gain','A8_decline','A10','A18','A19')
def gen(arm,st,rep):
    if arm!='A19': return W.generate(arm,st,rep)
    w=W.generate('A5',st,rep); s0=w['S'][:,None]; q0=w['qstar']; base=q0[:,:1]; r=np.random.default_rng([19,rep]); up=1+r.uniform(.3,.6,(len(q0),1))
    new=np.where(q0<base*.999,base*up,q0); fac=w['weather_factor']; Q=new*fac; h=np.empty_like(w['h']); h[:,0]=w['h'][:,0]
    h[:,1:]=h[:,:1]+np.cumsum((w['E']-Q)/s0,1); w['h_obs']=w['h_obs']-w['h']+h; w['h']=h; w['Q']=w['Q_obs']=w['final_Q']=Q; w['qstar']=new; w['arm']='A19'; return w
def site_fit(h,q,sig,S,rg):
    """renewal given S drawn from an independent site estimate; S is never updated"""
    B,T=q.shape; K=S.shape[1]; d=np.diff(h,axis=1); P,w,prec,ld=M.covariance_tools(tuple(range(T)),float(sig),tuple(M.TAU_GRID))
    dd=np.einsum('bi,tij,bj->bt',d,P,d); dx=np.einsum('bi,tij,bj->bt',d,P,q); xx=np.einsum('bi,tij,bj->bt',q,P,q); iv=1/S
    lw=-.5*(dd[:,:,None]+2*dx[:,:,None]*iv[:,None]+xx[:,:,None]*iv[:,None]**2+(ld+np.log(prec))[None,:,None]); p=np.exp(lw-lw.max(1,keepdims=True)); c=np.cumsum(p/p.sum(1,keepdims=True),1)
    ti=(c<rg.random((B,1,K))).sum(1).clip(0,len(prec)-1)
    am=((d@w.T)[:,:,None]+(q@w.T)[:,:,None]*iv[:,None])/prec[None,:,None]
    return S*(np.take_along_axis(am,ti[:,None],1)[:,0]+rg.standard_normal((B,K))/np.sqrt(prec[ti]))
def run(arm,st,rep,ks,err=.25,bias=1.,K=100,times=range(12,30)):
    w=gen(arm,st,rep); rg=np.random.default_rng([rep,77]); est=w['S']*bias*np.exp(rg.normal(0,err,200)); out={}
    def add(n,c): out[n]=out.get(n,0)+c
    for t in times:
        h,q,_=W.cutoff(w,t); y=M.outcomes(w['h_obs'],t); r=M.risk_set(h,q)[:,-1]; ch=M.changing(q)[0]
        S=est[:,None]*np.exp(rg.normal(0,err,(200,K))); E=site_fit(h,q,st.sigma,S,rg); R=(h[:,None]-30)*S[:,:,None]; Wv=np.broadcast_to(q[:,None],(200,K,t)); Ev=np.broadcast_to(E[:,:,None],Wv.shape)
        b=M.ledger(R,Wv,Ev); f={}
        for k in ks:
            dp=np.broadcast_to((q[:,-k:].mean(1)[:,None]-E)[:,:,None],(200,K,5)); f['T%d'%k]=M.project(R,b,dp)['flag']; f['N%d'%k]=M.project(R,b,dp,'margin')['flag']
        f['old']=M.project(R,b,M.predictions(Wv,Ev)[2])['flag']; f['R7']=M.trend(h)['flag']; f['R7L']=M.trend(h,True)['flag']
        for n in f:
            add((n,'all'),M.confusion(f[n],y,r)); add((n,'changing'),M.confusion(f[n],y,r&(ch==1)))
        lo,hi=np.percentile(E,[5,95],axis=1); tr=w['mean'][:,:t].mean(1); add(('cover','all'),np.array([((tr>=lo)&(tr<=hi)).sum(),200,0,1.]))
    return out
