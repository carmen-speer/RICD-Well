"""Part A: synthetic aquifers, exclusively generated from simulation v0.3.
No real-data input path. A predictor sees a cutoff-specific copy, never a World.
"""
from __future__ import annotations
import argparse
import hashlib
from dataclasses import asdict, dataclass, replace
from pathlib import Path
from time import perf_counter
import numpy as np
from well_model import (rng, fit, tracker, benchmarks, med, changing, risk_set,
    outcomes, limit_history, confusion, scores, clustered_counts, bootstrap_pair,
    write_results, OUT, SEED, DRAWS, FLOOR)

BLOCKS=200
CLUSTER=8
YEARS=35
FORECASTS=tuple(range(12,30))
REPEATS=200
SENSITIVITY_REPEATS=100
PILOT=5
BATCH=25
BOOTSTRAPS=1000
LENGTHS=(8,10,12,15,20)
CUTS=((.90,1.11),(.80,1.25),(.70,1.43))
VERSIONS=("tracker","R7","R7L","H9","H9_lapse","H9_dummy","margin","credit","oracle_yearly","oracle_mean")
GROUPS=("all","changing","steady")

@dataclass(frozen=True)
class Settings:
    tau:float=.5
    phi:float=0.
    omega:float=.5
    kappa:float=.10
    sigma:float=.2
    site_error:float=.25    # typical (log) error of the independent specific-yield estimate
    stated_error:float=.25  # the error the forecaster is told
    site_shared:float=0.    # share of that error's variance common to a cluster (a coarse map)

CENTRAL=Settings()
def seed_key(settings):
    """The site-error fields stay out of the seeds: those conditions share every other draw."""
    return tuple((k,v) for k,v in asdict(settings).items() if k not in ("site_error","stated_error","site_shared"))
ARMS=("A1","A2","A3","A4","A5","A6","A7","A8_gain","A8_decline",
      "A9_pair","A10","A11","A12_share","A12_amount","A12_drift",
      "A13_first","A13_vintage","A13_final","A14","A15","A16","A17_outside","A17_change","A18","A19")
LENGTH_ARMS=("A1","A2","A3","A4","A5","A6")

def settings_grid():
    yield CENTRAL
    for field,values in dict(tau=(.2,.8),phi=(.4,),omega=(0.,.8),
                             kappa=(0.,.25),sigma=(.05,.5)).items():
        for value in values: yield replace(CENTRAL,**{field:value})
    yield replace(CENTRAL,site_error=.5,stated_error=.5)                  # larger, and known to be
    yield replace(CENTRAL,site_error=.5,stated_error=.25)                 # larger, not recognized
    yield replace(CENTRAL,site_error=.5,stated_error=.5,site_shared=.8)   # larger, neighbours wrong together

def ar1(z,phi):
    z=np.array(z,copy=True)
    for y in range(1,z.shape[-1]):
        z[...,y]=phi*z[...,y-1]+np.sqrt(1-phi*phi)*z[...,y]
    return z

def generate(arm,settings=CENTRAL,repeat=0,B=BLOCKS,floors=FLOOR):
    """Synthetic generation only; A9_gain/fade and A13 vintages share draws.
    floors: one floor, or one for each site; wells fail (A18) and drop out (A14) near their own."""
    if B%CLUSTER: raise ValueError("whole clusters required")
    root=arm.split("_")[0]
    key=seed_key(settings)
    # All variants of a world use common random numbers, including A9 and A13.
    def block_draw(purpose,method,*args,**kwargs):
        return np.stack([getattr(rng("A",root,key,repeat,"block",i,purpose),method)(*args,**kwargs)
                         for i in range(B)])
    def U(p,a,b): return block_draw(p,"uniform",a,b)
    def I(p,a,b): return block_draw(p,"integers",a,b)
    def Z(p,n): return block_draw(p,"standard_normal",n)
    y=np.arange(YEARS)
    h0=U("initial_h",35,90); mean0=U("mean_inflow",.2,1.5)
    base=np.minimum(4,mean0*U("base_multiplier",1,4))
    if root=="A10": mean0=U("negative_inflow",-.5,0)
    s0=U("S",.05,.25)
    z=Z("site_estimate",1)[:,0]
    if settings.site_shared:
        common=np.array([rng("A",root,key,repeat,"cluster",i,"site_estimate").standard_normal() for i in range(B//CLUSTER)])
        z=np.sqrt(settings.site_shared)*common[np.arange(B)//CLUSTER]+np.sqrt(1-settings.site_shared)*z
    estimate=s0*np.exp(settings.site_error*z)
    if arm=="A17_outside": estimate*=1.4  # the independent estimates run 40% high
    s=np.broadcast_to(s0[:,None],(B,YEARS)).copy()
    if arm=="A17_change": s*=1-.3*y/(YEARS-1)
    change=I("intervention",8,25)
    after=y[None,:]>=change[:,None]
    cut=base*(1-U("cut_size",.3,.6))
    qstar=np.broadcast_to(base[:,None],(B,YEARS)).copy()
    if root=="A2": qstar*=1.03**np.maximum(0,y[None,:]-change[:,None]+1)
    if root=="A19": qstar=np.where(after,(base*(1+U("rise_size",.3,.6)))[:,None],qstar)
    if root in ("A3","A4","A5"): qstar=np.where(after,cut[:,None],qstar)
    if root=="A4":
        begin=change+I("rebound_delay",2,6)
        # CHOICE: return begins with halfway step; second year reaches base.
        f=np.clip((y[None,:]-begin[:,None]+1)/2,0,1)
        qstar=np.where(after,cut[:,None]+f*(base-cut)[:,None],qstar)
    mean=np.broadcast_to(mean0[:,None],(B,YEARS)).copy()
    if root=="A7":
        start=I("wet_start",8,21); duration=I("wet_length",4,9)
        # "then minus 1tau for as long": same duration as wet run.
        delta=y[None,:]-start[:,None]
        mean+=settings.tau*np.where((delta>=0)&(delta<duration[:,None]),1.5,
                 np.where((delta>=duration[:,None])&(delta<2*duration[:,None]),-1,0))
    if arm=="A8_gain": mean*=np.where(after,1.5,1)
    if arm=="A8_decline": mean*=np.where(after,.5,1)
    if root=="A9":
        gain=(y>=14)&((y<20) if arm=="A9_fade" else True)
        mean*=np.where(gain[None,:],1.5,1)
    clusters=np.arange(B)//CLUSTER
    c=ar1(np.stack([rng("A",root,key,repeat,"cluster",i,"inflow").standard_normal(YEARS)
                     for i in range(B//CLUSTER)]),settings.phi)
    b=ar1(Z("local_inflow",YEARS),settings.phi)
    u=settings.tau*(np.sqrt(settings.omega)*c[clusters]+np.sqrt(1-settings.omega)*b)
    inflow=mean+u
    v=Z("pumping_noise",YEARS)*(.02 if root=="A11" else .10)
    kappa=0 if root=="A11" else settings.kappa
    weather_factor=np.exp(-kappa*u/settings.tau+v)
    unconstrained=qstar*weather_factor
    failure_factor=np.ones_like(unconstrained)
    # Limit records include January 35 metadata, never realized future compliance.
    annual=base*U("initial_ceiling",1.1,2)
    kind=np.ones((B,YEARS+1),int)
    amount=np.broadcast_to(annual[:,None],kind.shape).copy()
    start=np.zeros(kind.shape,int)
    if root in ("A3","A6"):
        multi=I("new_limit_kind",0,2)==1
        new=np.where(multi,5,1)
        for t in range(YEARS+1):
            a=t>=change
            kind[:,t]=np.where(a,new,1)
            amount[:,t]=np.where(a,np.where(multi,5*cut,cut),annual)
            start[:,t]=np.where(a,change,0)
    actual=np.empty((B,YEARS)); h=np.empty((B,YEARS+1)); h[:,0]=h0
    spent=np.zeros(B)
    for t in range(YEARS):
        q=unconstrained[:,t].copy()
        if root=="A18":
            failure_factor[:,t]=np.where(h[:,t]<1.2*floors,np.maximum(.2,(h[:,t]-.6*floors)/(.6*floors)),1)
            q*=failure_factor[:,t]
        if root=="A3":
            # CHOICE: A3 follows the initial ceiling as well as new order
            # so the requested no-breach validation applies to its full history.
            reset=(kind[:,t]!=5)|((t-start[:,t])%5==0)
            spent=np.where(reset,0,spent)
            q=np.minimum(q,np.maximum(amount[:,t]-spent,0)); spent+=q
        actual[:,t]=q; h[:,t+1]=h[:,t]+(inflow[:,t]-q)*s0/s[:,t]
    observed_h=h+settings.sigma*Z("measurement",YEARS+1)
    if root=="A16": observed_h+=.5*ar1(Z("center_error",YEARS+1),.8)
    observed_q=actual.copy()
    if arm=="A12_share": observed_q*=.8
    if arm=="A12_amount": observed_q=np.maximum(0,observed_q-.3)
    if arm=="A12_drift": observed_q*=np.linspace(1,.7,YEARS)
    final_q=observed_q.copy(); published=np.full((B,YEARS),-1,int)
    if root=="A13":
        correction=block_draw("correction_occurs","random",YEARS)<.1
        factor=block_draw("correction_factor","uniform",.7,1.3,YEARS)
        delay=block_draw("correction_delay","integers",1,4,YEARS)
        final_q=np.where(correction,observed_q*factor,observed_q)
        # First publication at t=y+1. Correction 1–3 years afterward.
        published=np.where(correction,y[None,:]+1+delay,1000)
    if root=="A14":
        leave=block_draw("dropout","random",YEARS+1)
        chance=np.where(observed_h<=(floors if np.ndim(floors)==0 else floors[:,None]),.25,.01)
        # CHOICE: the triggering January remains observed; subsequent pumping
        # and Januaries are unavailable. No resurrection.
        drop=leave<chance
        first=np.min(np.where(drop,np.arange(YEARS+1),YEARS+1),axis=1)
        observed_h=np.where(np.arange(YEARS+1)[None,:]<=first[:,None],observed_h,np.nan)
        observed_q=np.where(y[None,:]<first[:,None],observed_q,np.nan)
        final_q=observed_q.copy()
    if root=="A15":
        observed_q=np.where(block_draw("missing_Q","random",YEARS)<.10,np.nan,observed_q)
        observed_h=np.where(block_draw("missing_h","random",YEARS+1)<.05,np.nan,observed_h)
        final_q=observed_q.copy()
    rain=u/settings.tau+.75*Z("rain_noise",YEARS)
    return dict(arm=arm,settings=settings,repeat=repeat,estimate=estimate,h=h,Q=actual*s0[:,None],
                E=inflow*s0[:,None],mean=mean*s0[:,None],S=s0,qstar=qstar*s0[:,None],
                h_obs=observed_h,Q_obs=observed_q*s0[:,None],final_Q=final_q*s0[:,None],
                corrected_at=published,kind=kind,amount=amount*s0[:,None],start=start,
                rain=rain,clusters=clusters,weather_u=u,pumping_noise=v,
                weather_factor=weather_factor,failure_factor=failure_factor,S_path=s)

def cutoff(world,t):
    """Only data at the cutoff, copied before invoking any predictor."""
    # CHOICE: A13_final is a separate counterfactual version of the recording
    # process: final values are deemed initially published, not asserted to
    # have been available historically. Neither primary vintage uses them early.
    q=world["Q_obs"][:,:t].copy()
    if world["arm"]=="A13_vintage":
        q=np.where(world["corrected_at"][:,:t]<=t,world["final_Q"][:,:t],q)
    elif world["arm"]=="A13_final": q=world["final_Q"][:,:t].copy()
    limits=tuple(world[k][:,:t+1].copy() for k in ("kind","amount","start"))
    return world["h_obs"][:,:t+1].copy(),q,limits

def true_change(world,t):
    q=world["qstar"]
    a=q[:,t-1]; b=q[:,t-6]
    return (np.abs(a-b)>=.2*b-1e-12)&(np.abs(a-b)>1e-12)

def fit_random(arm,settings,rep,t,ids,tag):
    root=arm.split("_")[0]; key=seed_key(settings)
    arrays=[rng("A",root,key,rep,"block",int(i),"fit",t,tag) for i in ids]
    return np.stack([r.random(DRAWS) for r in arrays]),np.stack([r.standard_normal(DRAWS) for r in arrays])

def site_draws(world,ids,t,tag):
    """Draws of S from the site estimate and its stated error only."""
    root=world["arm"].split("_")[0]; key=seed_key(world["settings"])
    z=np.stack([rng("A",root,key,world["repeat"],"block",int(i),"site",t,tag).standard_normal(DRAWS) for i in ids])
    return world["estimate"][ids][:,None]*np.exp(world["settings"].stated_error*z)

def metrics_sum(abs_error,cover,width,status,cross,dist,flag1,flag2):
    # Each metric carries own numerator and denominator.
    ans={}
    for k,a in dict(E_abs_error=abs_error,E_covered=cover,E_width=width,status_correct=status,
                    crossing_abs_error=cross,distance_abs_error=dist,flag_agrees=flag1,
                    flag_agrees_mean=flag2).items():
        a=np.asarray(a,float); good=np.isfinite(a)
        ans[k]=[float(a[good].sum()),int(good.sum())]
    return ans

def add_metrics(dst,src):
    for k,v in src.items():
        if k not in dst: dst[k]=np.asarray(v,float)
        else: dst[k]+=v

def safe_eq(a,b):
    return np.where(np.isfinite(a)&np.isfinite(b),(a==b).astype(float),np.nan)

def quant(x,q):
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",RuntimeWarning)
        return np.nanpercentile(x,q,axis=1)

def identify(f,read,oracle,mean_oracle,true_record_mean,true_current):
    E=f["E"]; mean=f["mean_E"]; low,high=quant(E,[5,95])
    b=read["book"]; ref=oracle["book"]; refmean=mean_oracle["book"]
    def code_median(st):
        # CHOICE: compare posterior majority status across the four categories;
        # ties use numerical ordering of status, missing stays missing.
        count=np.stack([(st==v).sum(1) for v in (-1,0,1,2)],axis=-1)
        return count.argmax(-1)-1
    st=code_median(b["status"][...,-1])
    refstatus=refmean["status"][:,0,-1]
    status=np.where((st>=0)&(refstatus>=0),(st==refstatus).astype(float),np.nan)
    cross=med(np.where(b["cross"]>=0,b["cross"],np.nan),axis=1)
    ocross=np.where(ref["cross"][:,0]>=0,ref["cross"][:,0],np.nan)
    dist=med(b["distance"],axis=1)
    ans=metrics_sum(np.abs(mean-true_record_mean),
       np.where(np.isfinite(low),((true_record_mean>=low)&(true_record_mean<=high)).astype(float),np.nan),
       high-low,status,np.abs(cross-ocross),np.abs(dist-ref["distance"][:,0]),
       safe_eq(read["flag"],oracle["flag"]),safe_eq(read["flag"],mean_oracle["flag"]))
    # Preserve both target-specific metrics; generic E fields refer to historical mean.
    hist=np.abs(mean-true_record_mean); hc=np.where(np.isfinite(low),
         ((true_record_mean>=low)&(true_record_mean<=high)).astype(float),np.nan)
    for key,v in (("E_abs_error_record",hist),("E_covered_record",hc),
                  ("E_signed_error_record",mean-true_record_mean),
                  ("E_signed_error_current",mean-true_current),
                  ("E_abs_error_current",np.abs(mean-true_current)),
                  ("E_covered_current",np.where(np.isfinite(low),((true_current>=low)&(true_current<=high)).astype(float),np.nan))):
        ans[key]=[float(np.nansum(v)),int(np.isfinite(v).sum())]
    ans["candidate_records"]=[len(mean),len(mean)]
    ratio=med(b["residual_history"][...,-1],axis=1)
    # CHOICE: use absolute residual / abs current margin where nonzero,
    # and separately absolute spread; exact zero margins counted separately.
    return ans,ratio

def short_record(h,q,n):
    """Keep the most recent n complete annual balance intervals on their
    original calendar indices; preceding observations are unavailable.
    """
    complete=np.isfinite(q)&np.isfinite(h[:,:-1])&np.isfinite(h[:,1:])
    rev=np.cumsum(complete[:,::-1],axis=1)[:,::-1]
    # CHOICE: record length counts complete intervals rather than elapsed
    # calendar years; intervening gaps remain explicitly missing.
    chosen=complete&(rev<=n)
    T=q.shape[1]
    first=np.min(np.where(chosen,np.arange(T)[None,:],T),axis=1)
    # If fewer than n complete intervals, fit will return unavailable.
    return (np.where(np.arange(T+1)[None,:]>=first[:,None],h,np.nan),
            np.where(np.arange(T)[None,:]>=first[:,None],q,np.nan),first,chosen)


def evaluate(world,archive=None):
    B=len(world["S"]); settings=world["settings"]; rep=world["repeat"]; arm=world["arm"]
    times=(20,) if arm.startswith("A9") else FORECASTS
    N=len(times)
    flags={v:np.full((B,N),np.nan) for v in VERSIONS}
    yy=np.full((B,N),np.nan); true_y=yy.copy(); risk=np.zeros((B,N),bool)
    observed=yy.copy(); types={k:np.full((B,N),np.nan) for k in CUTS}
    truth=yy.copy(); failure=np.zeros((B,N),bool); weather=np.zeros((B,N),bool)
    rain_condition=np.zeros((B,N),int)
    ident={}; lengths={}; diagnostic={}; archive_data={}
    residuals=yy.copy(); residual_spread=yy.copy(); margins=yy.copy()
    h9_labels=np.full((B,N),"unavailable",dtype="<U12")
    event_counts=dict(isolated_dip=0,collapse=0,recovery=0,initial_below=0,
                      reopened=0,missing_episode=0,zero_zero=0,zero_negative=0,
                      overspent_total=0,nearly_spent_total=0)
    hh=world["h_obs"]
    event_counts["isolated_dip"]=int(np.sum((hh[:,:-2]>FLOOR)&(hh[:,1:-1]<=FLOOR)&(hh[:,2:]>FLOOR)))
    event_counts["collapse"]=int(np.sum((hh[:,1:-1]<=FLOOR)&(hh[:,2:]<=FLOOR)&(hh[:,:-2]>FLOOR)))
    event_counts["recovery"]=int(np.sum((hh[:,:-3]<=FLOOR)&(hh[:,1:-2]<=FLOOR)&(hh[:,2:-1]>FLOOR)&(hh[:,3:]>FLOOR)))
    event_counts["initial_below"]=int(np.sum(hh[:,0]<=FLOOR))
    for col,t in enumerate(times):
        h,q,limits=cutoff(world,t)
        risk[:,col]=risk_set(h,q)[:,-1]
        yy[:,col]=outcomes(hh,t); true_y[:,col]=outcomes(world["h"],t)
        for pair in CUTS: types[pair][:,col]=changing(q,*pair)[0]
        observed[:,col]=types[(.8,1.25)][:,col]
        truth[:,col]=true_change(world,t)
        # CHOICE: separately label a 20% change in the latent weather/noise
        # multiplier over the observed seven-year windows, absent deliberate
        # change. Use that same threshold for downward failure-multiplier
        # changes. These labels describe the generator, not inferred causes.
        wf=world["weather_factor"]
        wr=wf[:,t-2:t].mean(1)/wf[:,t-7:t-2].mean(1)
        ff=world["failure_factor"]
        fr=ff[:,t-2:t].mean(1)/ff[:,t-7:t-2].mean(1)
        weather[:,col]=(~truth[:,col].astype(bool))&(np.abs(wr-1)>=.2)
        failure[:,col]=(~truth[:,col].astype(bool))&(fr<=.8)
        rainfall=world["rain"][:,t-2:t].mean(1)
        # CHOICE: unusual rain in synthetic units is +/- one standardized
        # index unit averaged over the two latest years.
        rain_condition[:,col]=np.where(rainfall<=-1,-1,np.where(rainfall>=1,1,0))
        for first in range(0,B,BATCH):
            ids=np.arange(first,min(first+BATCH,B))
            hs=h[ids]; qs=q[ids]; lim=tuple(a[ids] for a in limits)
            f=fit(hs,qs,settings.sigma,fit_random(arm,settings,rep,t,ids,"full"),s_draws=site_draws(world,ids,t,"full"))
            out=tracker(hs,qs,f["S"],f["E"],lim)
            # CHOICE: the oracle's current mean is the last completed flow
            # year's structural mean (not a new regime in the unobserved year).
            oracle,oracle_mean=benchmarks(world["h"][ids,:t+1],world["Q"][ids,:t],
                         world["S"][ids],world["E"][ids,:t],world["mean"][ids,t-1])
            out["oracle_yearly"]=oracle; out["oracle_mean"]=oracle_mean
            for name in VERSIONS: flags[name][ids,col]=out[name]["flag"]
            h9_labels[ids,col]=out["H9"]["label"]
            b=out["tracker"]["book"]
            validfit=f["n"]>=10
            diagnostic["fit_unavailable"]=diagnostic.get("fit_unavailable",0)+int((~validfit).sum())
            diagnostic["risk_ineligible"]=diagnostic.get("risk_ineligible",0)+int((~risk[ids,col]).sum())
            diagnostic["late_or_missing_terminal_balance"]=diagnostic.get("late_or_missing_terminal_balance",0)+int((~np.isfinite(qs[:,-1])|~np.isfinite(hs[:,-1])|~np.isfinite(hs[:,-2])).sum())
            diagnostic["unknown_episode_draws"]=diagnostic.get("unknown_episode_draws",0)+int(b["unknown"].sum())
            diagnostic["identity_checked"]=diagnostic.get("identity_checked",0)+b["checks"]+sum(out[name]["checks"] for name in ("tracker","H9","H9_lapse","H9_dummy","credit"))
            diagnostic["identity_undefined"]=diagnostic.get("identity_undefined",0)+b["undefined"]
            diagnostic["H9_fallback_draws"]=diagnostic.get("H9_fallback_draws",0)+int(out["H9"]["fallback_draws"].sum())
            event_counts["reopened"]+=int(np.sum(b["ended"].any(-1)&b["active"]))
            event_counts["missing_episode"]+=int(b["unknown"].sum())
            event_counts["zero_zero"]+=int((b["case"]==5).sum())
            event_counts["zero_negative"]+=int((b["case"]==4).sum())
            m,r=identify(f,out["tracker"],oracle,oracle_mean,
                         world["mean"][ids,:t].mean(1),world["mean"][ids,t-1])
            # Parameter recovery and a prior-use diagnostic; interval
            # concentration does not by itself establish identification.
            for label,target,draws_ in (
                ("S_start",world["S"][ids],f["S"]),
                ("S_current",world["S_path"][ids,t-1],f["S"]),
                ("a_current",world["mean"][ids,t-1]/world["S_path"][ids,t-1],f["a"])):
                est=med(draws_,axis=1); lower,upper=quant(draws_,[5,95])
                for name,value in (("abs_error",np.abs(est-target)),("interval_width",upper-lower),
                  ("covered",np.where(np.isfinite(lower),((target>=lower)&(target<=upper)).astype(float),np.nan))):
                    m[label+"_"+name]=[float(np.nansum(value)),int(np.isfinite(value).sum())]
            add_metrics(ident,m)
            residuals[ids,col]=r
            margins[ids,col]=(hs[:,-1]-FLOOR)*med(f["S"],axis=1)
            lo,hi=quant(b["residual_history"][...,-1],[5,95])
            residual_spread[ids,col]=hi-lo
            if archive is not None:
                # Store exact float64 draws; hashed in metadata when written.
                archive_data[f"t{t}_b{first}_S"]=f["S"]
                archive_data[f"t{t}_b{first}_E"]=f["E"]
                archive_data[f"t{t}_b{first}_h"]=hs
                archive_data[f"t{t}_b{first}_q"]=qs
            if t>=20 and settings==CENTRAL and arm in LENGTH_ARMS:
                for n in LENGTHS:
                    short_h,short_q,begin,selected=short_record(hs,qs,n)
                    short=fit(short_h,short_q,settings.sigma,
                              fit_random(arm,settings,rep,t,ids,("short",n)),minimum=n,s_draws=site_draws(world,ids,t,("short",n)))
                    if archive is not None:
                        archive_data[f"t{t}_b{first}_n{n}_S"]=short["S"]
                        archive_data[f"t{t}_b{first}_n{n}_E"]=short["E"]
                        archive_data[f"t{t}_b{first}_n{n}_h"]=short_h
                        archive_data[f"t{t}_b{first}_n{n}_q"]=short_q
                    hist_mean=np.divide(np.sum(np.where(selected,world["mean"][ids,:t],0),axis=1),
                        selected.sum(1),out=np.full(len(ids),np.nan),where=selected.sum(1)>0)
                    for mode in ("fit_only","fit_ledger"):
                        h1,q1=(hs,qs) if mode=="fit_only" else (short_h,short_q)
                        read=tracker(h1,q1,short["S"],short["E"])["tracker"]
                        if mode=="fit_ledger":
                            true_h=np.where(np.arange(t+1)[None,:]>=begin[:,None],world["h"][ids,:t+1],np.nan)
                            true_q=np.where(np.arange(t)[None,:]>=begin[:,None],world["Q"][ids,:t],np.nan)
                            ref,refmean=benchmarks(true_h,true_q,world["S"][ids],world["E"][ids,:t],world["mean"][ids,t-1])
                        else: ref,refmean=oracle,oracle_mean
                        mm,_=identify(short,read,ref,refmean,hist_mean,world["mean"][ids,t-1])
                        add_metrics(lengths.setdefault((n,mode),{}),mm)
        # Late terminal balance makes every primary prediction unavailable in
        # the adapter, rather than moving the forecast origin back a year.
        latest=np.isfinite(q[:,-1])&np.isfinite(h[:,-1])&np.isfinite(h[:,-2])
        for name in VERSIONS:
            flags[name][:,col]=np.where(risk[:,col]&latest,flags[name][:,col],np.nan)
        breach,spent=limit_history(q,limits[0][:,:t],limits[1][:,:t],limits[2][:,:t])
        event_counts["overspent_total"]+=int(np.sum(breach[:,-1]&(limits[0][:,t-1]==5)))
        event_counts["nearly_spent_total"]+=int(np.sum((limits[0][:,t-1]==5)&(spent>=.9*limits[1][:,t-1])&~breach[:,-1]))
    digest=None
    if archive is not None:
        archive.parent.mkdir(parents=True,exist_ok=True); np.savez_compressed(archive,**archive_data)
        with archive.open("rb") as f: digest=hashlib.file_digest(f,"sha256").hexdigest()
    return dict(flags=flags,y=yy,true_y=true_y,risk=risk,observed=observed,types=types,
                truth=truth,failure=failure,weather=weather,rain_condition=rain_condition,ident=ident,lengths=lengths,
                diagnostics=diagnostic,events=event_counts,residual=residuals,residual_spread=residual_spread,
                margin=margins,h9_labels=h9_labels,clusters=world["clusters"],archive_sha256=digest)

def unknown_bounds(f1,f2,y,risk):
    """Conservative bounds across identical assignments of unknown windows."""
    # CHOICE: independent unresolved windows form an outer envelope (may
    # include incompatible overlapping horizons); never claim exact paths.
    m=risk&np.isfinite(f1)&np.isfinite(f2)
    delta=(f1-f2)[m]; o=y[m]
    P=int(np.sum(o==1)); N=int(np.sum(o==0))
    ap=delta[o==1].sum(); an=delta[o==0].sum()
    unknown=np.sort(delta[~np.isfinite(o)])
    U=len(unknown)
    lower=np.r_[0,np.cumsum(unknown)]; upper=np.r_[0,np.cumsum(unknown[::-1])]
    k=np.arange(U+1)
    good=(P+k>0)&(N+U-k>0)
    def d(v):
        with np.errstate(divide="ignore",invalid="ignore"):
            return (ap+v)/(P+k)-(an+unknown.sum()-v)/(N+U-k)
    if not np.any(good): return np.nan,np.nan,U
    return float(np.min(d(lower)[good])),float(np.max(d(upper)[good])),U

def summaries(rec):
    flags=rec["flags"]; y=rec["y"]; truth=rec["true_y"]; cluster=rec["clusters"]
    risk=rec["risk"]; obs=rec["observed"]
    groups=dict(all=risk,changing=risk&(obs==1),steady=risk&(obs==0),
                dry=risk&(rec["rain_condition"]==-1),
                wet=risk&(rec["rain_condition"]==1),
                ordinary=risk&(rec["rain_condition"]==0))
    counts={}; pairs={}; dis={}; sample={}; bounds={}
    for outcome,outname in ((y,"recorded"),(truth,"true")):
        for group,mask in groups.items():
            for name,f in flags.items():
                k=(outname,group,name)
                counts[k]=clustered_counts(f,outcome,cluster,mask)
                sample[k]=dict(unavailable_flag=int((mask&~np.isfinite(f)).sum()),
                               unknown_outcome=int((mask&np.isfinite(f)&~np.isfinite(outcome)).sum()))
            for name,f in flags.items():
                if name in ("R7","R7L"): continue
                for rival in ("R7","R7L"):
                    other=flags[rival]; common=mask&np.isfinite(f)&np.isfinite(other)
                    k=(outname,group,name,rival)
                    pairs[k]=(clustered_counts(f,outcome,cluster,common),
                              clustered_counts(other,outcome,cluster,common))
                    good=common&np.isfinite(outcome)
                    diff=good&(f!=other)
                    dis[k]=np.array([int(diff.sum()),int((diff&(f==outcome)).sum()),
                        int((diff&(other==outcome)).sum()),int((diff&(outcome==1)).sum()),
                        int((diff&(outcome==0)).sum())])
        # H9 comparison: same changing sample across four versions, plus lapse.
        common=groups["changing"]&np.logical_and.reduce([np.isfinite(flags[n]) for n in ("H9","H9_dummy","tracker","R7","R7L")])
        for a,b in (("H9","H9_dummy"),("H9","tracker"),("H9","R7"),("H9","R7L"),
                    ("tracker","R7"),("tracker","R7L")):
            k=(outname,"H9_common",a,b)
            pairs[k]=(clustered_counts(flags[a],outcome,cluster,common),
                      clustered_counts(flags[b],outcome,cluster,common))
        for name in ("H9","H9_dummy","tracker","R7","R7L"):
            k=(outname,"H9_common",name)
            counts[k]=clustered_counts(flags[name],outcome,cluster,common)
        # Windfall-credit direction, using measured cumulative residual.
        for group,mask in (("windfall_all",risk),("windfall_positive",risk&(rec["residual"]>0)),
                ("windfall_nonpositive",risk&(rec["residual"]<=0))):
            a,b=flags["tracker"],flags["credit"]; common=mask&np.isfinite(a)&np.isfinite(b)
            k=(outname,group,"tracker","credit")
            pairs[k]=(clustered_counts(a,outcome,cluster,common),clustered_counts(b,outcome,cluster,common))
            good=common&np.isfinite(outcome)
            diff=good&(a!=b)
            dis[k]=np.array([int(diff.sum()),int((diff&(a==outcome)).sum()),
                            int((diff&(b==outcome)).sum()),int((diff&(outcome==1)).sum()),
                            int((diff&(outcome==0)).sum())])
    for rival in ("R7","R7L"):
        bounds[rival]=unknown_bounds(flags["tracker"],flags[rival],y,risk)
    bounds["tracker"]=unknown_bounds(flags["tracker"],np.zeros_like(y),y,risk)
    change_metrics={}
    for pair,f in rec["types"].items():
        active=np.where(f==2,np.nan,f)
        change_metrics[pair]=dict(counts=confusion(active,rec["truth"]),
           unknown=int((~np.isfinite(active)).sum()),weather_marked=int(np.sum((active==1)&rec["weather"])),
           weather_total=int(np.sum(np.isfinite(active)&rec["weather"])),
           failure_marked=int(np.sum((active==1)&rec["failure"])),
           failure_total=int(np.sum(np.isfinite(active)&rec["failure"])))
    return counts,pairs,dis,sample,bounds,change_metrics

def accumulate(agg,rec):
    counts,pairs,dis,sample,bounds,cm=summaries(rec)
    for k,v in counts.items(): agg["counts"].setdefault(k,[]).append(v)
    for k,(a,b) in pairs.items():
        agg["pairs"].setdefault(k,[]).append((a,b))
        j1=scores(a.sum(0))[2]; j2=scores(b.sum(0))[2]
        agg["wins"].setdefault(k,[]).append(bool(np.isfinite(j1)&np.isfinite(j2)&(j1>j2)))
    for k,v in dis.items(): agg["dis"][k]=agg["dis"].get(k,np.zeros(5,int))+v
    for k,v in sample.items():
        d=agg["sample"].setdefault(k,{})
        for name,value in v.items(): d[name]=d.get(name,0)+value
    for k,v in bounds.items(): agg["bounds"].setdefault(k,[]).append(v)
    for pair,v in cm.items():
        d=agg["change"].setdefault(pair,{})
        for k,x in v.items(): d[k]=d.get(k,0)+x
    add_metrics(agg["ident"],rec["ident"])
    for k,v in rec["lengths"].items(): add_metrics(agg["lengths"].setdefault(k,{}),v)
    for k,v in rec["diagnostics"].items(): agg["diagnostics"][k]=agg["diagnostics"].get(k,0)+v
    for k,v in rec["events"].items(): agg["events"][k]=agg["events"].get(k,0)+v
    for k in ("residual","residual_spread","margin"):
        x=rec[k]; valid=np.isfinite(x); agg["residual"][k].append(x[valid])
    rr=rec["residual"]; mm=rec["margin"]
    ratio=np.abs(rr)/np.where(mm!=0,np.abs(mm),np.nan)
    agg["residual"]["ratio"].append(ratio[np.isfinite(ratio)])
    good=np.isfinite(rr)&np.isfinite(mm)
    agg["diagnostics"]["zero_margin_with_residual"]=agg["diagnostics"].get("zero_margin_with_residual",0)+int(np.sum(good&(mm==0)))
    # Joint binding win across each comparator's separate common sample.
    agg["both"].append(all(agg["wins"][("recorded","all","tracker",r)][-1] for r in ("R7","R7L")))
    agg["h9_all"].append(all(agg["wins"][("recorded","H9_common","H9",r)][-1] for r in ("tracker","R7","R7L")))
    for label in np.unique(rec["h9_labels"]):
        agg["labels"][label]=agg["labels"].get(label,0)+int((rec["h9_labels"]==label).sum())
    agg["archive"].append(rec["archive_sha256"])

def new_agg():
    return dict(counts={},pairs={},wins={},dis={},sample={},bounds={},change={},ident={},lengths={},
                diagnostics={},events={},labels={},both=[],h9_all=[],archive=[],
                residual={k:[] for k in ("residual","residual_spread","margin","ratio")})

def metric_rows(metrics,base):
    rows=[]
    for k,(num,den) in metrics.items():
        rows.append(dict(**base,metric=k,numerator=num,denominator=den,value=num/den if den else None))
    return rows

def summarize(agg,arm,settings,nreps):
    base=dict(world=arm,**asdict(settings),repeats=nreps,
              retrospective_counterfactual=(arm=="A13_final"))
    rows=[]
    for k,values in agg["counts"].items():
        outcome,group,name=k
        total=np.concatenate(values).sum(0); tpr,fpr,j=scores(total)
        rows.append(dict(**base,kind="performance",outcome=outcome,group=group,version=name,
                    TP=total[0],P=total[1],FP=total[2],N=total[3],TPR=tpr,FPR=fpr,J=j,
                    **agg["sample"].get(k,{})))
    for k,values in agg["pairs"].items():
        outcome,group,a,b=k
        ca=np.concatenate([x[0] for x in values]); cb=np.concatenate([x[1] for x in values])
        x,y=ca.sum(0),cb.sum(0); ja=scores(x)[2]; jb=scores(y)[2]
        iv=None; bad=BOOTSTRAPS
        if np.isfinite(ja)&np.isfinite(jb):
            # CHOICE: pooled-world interval resamples independent repeat x
            # cluster units; each paired sample uses identical weights.
            iv,_,bad=bootstrap_pair(ca,cb,rng("A","pooled_boot",arm,seed_key(settings),k),BOOTSTRAPS)
        extra={}
        if k in agg["dis"]:
            extra=dict(zip(("disagreements","first_right","second_right","positive_disagreements","negative_disagreements"),agg["dis"][k]))
        rows.append(dict(**base,kind="paired",outcome=outcome,group=group,version=a,rival=b,
                    TP=x[0],P=x[1],FP=x[2],N=x[3],rival_TP=y[0],rival_P=y[1],rival_FP=y[2],rival_N=y[3],
                    J=ja,rival_J=jb,delta_J=ja-jb,interval=iv,bad_bootstrap=bad,
                    chance_strict_win=np.mean(agg["wins"][k]),**extra))
    for (lo,hi),d in agg["change"].items():
        c=d["counts"]; a,b,j=scores(c)
        rows.append(dict(**base,kind="changing_threshold",lower=lo,upper=hi,
                         TPR=a,FPR=b,J=j,TP=c[0],P=c[1],FP=c[2],N=c[3],
                         **{k:v for k,v in d.items() if k!="counts"}))
    rows+=metric_rows(agg["ident"],dict(**base,kind="identifiability"))
    for (n,mode),m in agg["lengths"].items():
        rows+=metric_rows(m,dict(**base,kind="length",length=n,mode=mode))
    for k,parts in agg["residual"].items():
        v=np.concatenate(parts) if parts else np.array([])
        rows.append(dict(**base,kind="residual",metric=k,n=len(v),
                         quantiles=np.percentile(v,[5,25,50,75,95]) if len(v) else None))
    for name,vals in agg["bounds"].items():
        ary=np.asarray(vals)
        good=np.all(np.isfinite(ary[:,:2]),axis=1)
        rows.append(dict(**base,kind="unknown_outcome_bounds",version="tracker",rival=name,
                         mean_lower=np.mean(ary[good,0]) if good.any() else None,
                         mean_upper=np.mean(ary[good,1]) if good.any() else None,
                         unknown_windows=int(ary[:,2].sum()),defined_runs=int(good.sum()),
                         lower_positive_runs=int(np.sum(good&(ary[:,0]>0)))))
    rows.append(dict(**base,kind="diagnostic",p_beats_both=np.mean(agg["both"]),
                     p_H9_beats_all=np.mean(agg["h9_all"]),**agg["diagnostics"],
                     events=agg["events"],event_count_unit="physical observations plus draw-forecast occurrences for ledger cases",
                     H9_labels=agg["labels"],draw_archive_sha256=agg["archive"]))
    return rows

def mix_h9(rows):
    """Rates from pooled class counts; never means of J."""
    out=[]
    for settings in settings_grid():
        select=[r for r in rows if r.get("kind")=="paired" and r.get("group")=="H9_common"
                and r.get("outcome")=="recorded" and r.get("version")=="H9"
                and r["world"] in ("A4","A5") and all(r[k]==v for k,v in asdict(settings).items())]
        for rival in ("H9_dummy","tracker","R7","R7L"):
            r4=next((r for r in select if r["world"]=="A4" and r["rival"]==rival),None)
            r5=next((r for r in select if r["world"]=="A5" and r["rival"]==rival),None)
            if r4 is None or r5 is None: continue
            for share in np.linspace(0,1,11):
                c4=np.array([r4[k] for k in ("TP","P","FP","N")])/r4["repeats"]
                c5=np.array([r5[k] for k in ("TP","P","FP","N")])/r5["repeats"]
                b4=np.array([r4["rival_"+k] for k in ("TP","P","FP","N")])/r4["repeats"]
                b5=np.array([r5["rival_"+k] for k in ("TP","P","FP","N")])/r5["repeats"]
                a,b,j=scores(share*c4+(1-share)*c5); x,y,z=scores(share*b4+(1-share)*b5)
                out.append(dict(kind="H9_mixture",**asdict(settings),share_rebound=share,rival=rival,
                           TPR=a,FPR=b,J=j,rival_TPR=x,rival_FPR=y,rival_J=z,delta_J=j-z))
    return out

def decision_rows(rows):
    central=[r for r in rows if all(r.get(k)==v for k,v in asdict(CENTRAL).items())]
    qualifying=[]
    for n in LENGTHS:
        vals={}
        for metric in ("E_covered_record","status_correct"):
            m=[r for r in central if r.get("kind")=="length" and r.get("length")==n
               and r.get("mode")=="fit_only" and r.get("world") in ("A1","A2","A3","A4","A5","A6")
               and r.get("metric")==metric]
            den=sum(r["denominator"] for r in m)
            vals[metric]=sum(r["numerator"] for r in m)/den if den else np.nan
        if vals["E_covered_record"]>=.85 and vals["status_correct"]>=.8: qualifying.append(n)
    # CHOICE: select on pooled central changing classification counts;
    # tie chooses middle/provisional pair first, then tighter pair.
    change=[]
    for lo,hi in CUTS:
        m=[r for r in central if r.get("kind")=="changing_threshold" and r["lower"]==lo and r["upper"]==hi]
        total=np.sum([[r[k] for k in ("TP","P","FP","N")] for r in m],axis=0) if m else np.zeros(4)
        j=scores(total)[2]; change.append((lo,hi,float(j)))
    best=max(change,key=lambda r:(np.nan_to_num(r[2],nan=-np.inf),r[0]==.8,r[0]),default=None)
    return dict(minimum_fit=min(qualifying,default=None),cutoffs=best if best and np.isfinite(best[2]) else None,
                cutoffs_candidates=change)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pilot",action="store_true",help="five repeats per world and setting")
    p.add_argument("--archive",action="store_true",help="save every posterior draw (very large); seeds reproduce them otherwise")
    args=p.parse_args()
    tick=perf_counter(); allrows=[]; timing=[]
    for settings in settings_grid():
        target=REPEATS if settings==CENTRAL else SENSITIVITY_REPEATS
        reps=PILOT if args.pilot else target
        for arm in ARMS:
            arms=("A9_gain","A9_fade") if arm=="A9_pair" else (arm,)
            aggs={a:new_agg() for a in arms}; start=perf_counter()
            for rep in range(reps):
                paired=[]
                for a in arms:
                    world=generate(a,settings,rep)
                    key=hashlib.sha256(str(asdict(settings)).encode()).hexdigest()[:12]
                    archive=OUT/("pilot_draws" if args.pilot else "draws")/key/a/f"{rep:04d}.npz"
                    rec=evaluate(world,archive if args.archive else None)
                    paired.append(rec)
                    accumulate(aggs[a],rec)
                if len(paired)==2:
                    # Compare raw predictions independent of future observed outcome.
                    for name in VERSIONS:
                        if not np.array_equal(paired[0]["flags"][name],paired[1]["flags"][name],equal_nan=True):
                            raise AssertionError("A9 paired forecast diverged")
            for a in arms: allrows.extend(summarize(aggs[a],a,settings,reps))
            elapsed=perf_counter()-start
            timing.append(dict(world=arm,**asdict(settings),repeats=reps,seconds=elapsed,
                              estimated_full_seconds=elapsed*target/reps))
            print(f"{arm} {settings} {reps} repeats: {elapsed:.2f}s; full estimate {elapsed*target/reps:.2f}s",flush=True)
    allrows.extend(mix_h9(allrows))
    write_results("well_worlds_pilot" if args.pilot else "well_worlds",
        dict(pilot=args.pilot,blocks=BLOCKS,years=YEARS,forecasts=FORECASTS,draws=DRAWS,
             central_repeats=REPEATS,sensitivity_repeats=SENSITIVITY_REPEATS,seed=SEED),
        allrows,timing=timing,decisions={} if args.pilot else decision_rows(allrows),
        elapsed_seconds=perf_counter()-tick,estimated_full_seconds=sum(x["estimated_full_seconds"] for x in timing))
    print(f"Elapsed {perf_counter()-tick:.2f}s; estimated full {sum(x['estimated_full_seconds'] for x in timing):.2f}s")

if __name__=="__main__": main()
