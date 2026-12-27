import sys; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np, collections
from concurrent.futures import ProcessPoolExecutor
import well_worlds as W
from well_model import fit,tracker,risk_set,outcomes,FLOOR
D=200
def rights(world,seed,m,n=12):
    g=np.random.default_rng([seed,5]); Q=world['Q_obs']; B,T=Q.shape
    w=g.lognormal(0,.8,(B,n)); w/=w.sum(1,keepdims=True)
    x=w[:,:,None]*np.exp(.25*g.standard_normal((B,n,T))); x/=x.sum(1,keepdims=True)
    q=x*Q[:,None,:]; gone=np.random.default_rng([seed,6,int(m*1e4)]).random(q.shape)<m
    return np.where(gone,np.nan,q)
def fill(q,cover):
    B,n,T=q.shape; full=np.isfinite(q).all(1); out=np.where(full,np.nansum(q,1),np.nan)
    for t in range(3,T):
        past=q[:,:,max(0,t-5):t]; k=np.isfinite(past).sum(2); mu=np.where(k>=3,np.nansum(past,2)/np.maximum(k,1),np.nan)
        here=np.isfinite(q[:,:,t]); c=np.nansum(np.where(here,mu,0),1)/np.nansum(mu,1)
        ok=~full[:,t]&(c>=cover)&(here|(mu>0)).all(1)
        out[ok,t]=np.nansum(np.where(here,q[:,:,t],mu),1)[ok]
    return full,out
def interp(h):
    h=h.copy(); x=np.arange(h.shape[1])
    for r in h:
        k=np.isfinite(r)
        if k.any(): i=x[k]; r[i[0]:i[-1]+1]=np.interp(x[i[0]:i[-1]+1],i,r[k])
    return h
def job(a):
    arm,rep,m,mj=a; w=W.generate(arm,W.CENTRAL,rep); q=rights(w,rep,m); hh=w['h_obs'].copy()
    hh=np.where(np.random.default_rng([rep,9]).random(hh.shape)<mj,np.nan,hh); res=collections.Counter()
    full,_=fill(q,2); raw=np.where(full,np.nansum(q,1),np.nan)
    rules=dict(all_present=(raw,0),fill95=(fill(q,.95)[1],1),fill80=(fill(q,.80)[1],1),fill50=(fill(q,.5)[1],1))
    for t in range(12,30,3):
        y=outcomes(hh,t); el=risk_set(interp(hh[:,:t+1]),np.nan_to_num(raw[:,:t]))[:,-1]&np.isfinite(hh[:,t])
        S=w['estimate'][:,None]*np.exp(.25*np.random.default_rng([rep,t]).standard_normal((200,D)))
        f=fit(hh[:,:t+1],raw[:,:t],.2,np.random.default_rng([rep,t,1]),draws=D,minimum=8,s_draws=S)
        for name,(qq,ii) in rules.items():
            h=interp(hh[:,:t+1]) if ii else hh[:,:t+1]
            o=tracker(h,qq[:,:t],f['S'],f['E'])
            a1=o['tracker']['flag']; b1=o['R7L']['flag']; use=el&np.isfinite(y); s=use&np.isfinite(a1)&np.isfinite(b1)
            res[name,'use']+=use.sum(); res[name,'scored']+=s.sum()
            for k,fl in (('T',a1),('L',b1)):
                res[name,k,'tp']+=((fl==1)&(y==1)&s).sum(); res[name,k,'p']+=((y==1)&s).sum(); res[name,k,'fp']+=((fl==1)&(y==0)&s).sum(); res[name,k,'n']+=((y==0)&s).sum()
    return (m,mj),res
if __name__=='__main__':
    jobs=[(arm,r,m,mj) for arm in('A1','A3','A4','A7','A18') for r in range(4) for m,mj in((0,0),(.005,.0),(.02,.02),(.05,.03))]
    tot=collections.defaultdict(collections.Counter)
    with ProcessPoolExecutor(2) as ex:
        for k,r in ex.map(job,jobs): tot[k].update(r)
    for k,c in sorted(tot.items()):
        for n in('all_present','fill95','fill80','fill50'):
            J=lambda z:c[n,z,'tp']/max(1,c[n,z,'p'])-c[n,z,'fp']/max(1,c[n,z,'n'])
            print('missing reports %.1f%%, Januaries %.0f%%'%(100*k[0],100*k[1]),n,'scored %.2f'%(c[n,'scored']/c[n,'use']),'J %.3f line %.3f'%(J('T'),J('L')))
