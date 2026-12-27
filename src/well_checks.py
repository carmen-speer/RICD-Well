"""Required v0.3 §6 checks. No pilot/full simulation is run by this script."""
from __future__ import annotations
import hashlib
import argparse
from time import perf_counter
import numpy as np
from well_divergence import sorting,best,depth
from well_model import (rng,fit,tracker,trend,ledger,identity_check,flag_summary,
    risk_set,outcomes,limit_history,h9_projection,flex_readings,predictions,changing,write_results,
    OUT,SEED,FLOOR,med,DRAWS)
from well_reference import reading,aggregate,rival
from well_worlds import generate,cutoff,CENTRAL,fit_random,site_draws,short_record,evaluate,new_agg,accumulate,summarize
from well_power import steady_cases,requirement,go_ahead,STEADY_LEAD,FULL_STEADY_LEAD,cases,feasible,decisions,PLANNED_LEAD,EARLIER_LEAD,Case,calibrate,agreement,paired_flags,cohort,changing_status,latent

RANDOM_RECORDS=1000
RANDOM_DRAWS=3
CALIBRATION_N=250000
PILOT_RUN=False
LOG=[]

def check(name,detail=""):
    print("PASS",name,detail,flush=True)
    LOG.append(dict(check=name,status="PASS",detail=str(detail)))

def assert_equal(a,b):
    np.testing.assert_array_equal(a,b)

def close(a,b,atol=1e-9):
    np.testing.assert_allclose(a,b,rtol=1e-9,atol=atol,equal_nan=True)

def five_examples():
    names=["steady","cut","wet","gain_refit","gain_not_refit"]
    Q=np.array([[3]*15,[3.4]*10+[3.2,2.8,2.2,1.7,1.4],
        [2.4,2.4,2.5,2.5,2.6,2.6,2.7,2.7,2.8,2.8,3,3.1,3.2,3.3,3.4],
        [2.2]*15,[2.2]*15])
    U=np.array([[1]*15,[1]*15,[1]*11+[2.6,2.7,2.8,2.6],[1]*9+[1.9]*6,[1]*9+[1.9]*6])
    start=np.array([90,62,54,50,50])
    H=np.c_[start,start[:,None]+np.cumsum(U-Q,axis=1)]
    E=np.array([1,1,1.45,1.36,1])[:,None]
    result=tracker(H,Q,np.ones((5,1)),E)
    actual=np.c_[H[:,-1],result["R7"]["projected"][:,-1],result["R7L"]["projected"][:,-1],
                 result["tracker"]["current"][:,0],result["tracker"]["projected"][:,0,-1]]
    expected=np.array([[60,51.4,50,30,20],[31.7,26.9,26.2,1.7,-4.6],[33.7,31.7,31.5,3.3,-5.45],
                       [37.4,36,35.9,7,2.8],[37.4,36,35.9,2,-4]])
    np.testing.assert_allclose(actual,expected,atol=.1,rtol=0)
    assert_equal(result["tracker"]["flag"],[0,1,1,0,1])
    assert_equal(result["R7"]["flag"],[0,1,0,0,0]); assert_equal(result["R7L"]["flag"],[0,1,0,0,0])
    for name,row in zip(names,actual):
        print("    %-16s h=%6.3f R7=%6.3f R7L=%6.3f current=%6.3f projected=%6.3f"%(name,*row),flush=True)
    check("five §4.4 records","all 25 numeric cells within 0.1 foot; all flags match")
    return H,Q,E

def noiseless():
    h=np.array([[60-2*i for i in range(16)]],float)
    q=np.full((1,15),3*.15)
    f=fit(h,q,0.,rng("checks","noiseless"),known_s=.15)
    close(f["mean_E"],[.15],1e-11)
    assert np.std(f["E"])>0
    check("known S, noise-free renewal",f"posterior mean={f['mean_E'][0]:.12f}; draws retain spread")
    h=np.array([[69-2*i for i in range(16)]],float)
    q=np.full((1,15),3.)
    r=tracker(h,q,np.ones((1,1)),np.ones((1,1)))
    expected=39-2*np.arange(1,6)
    close(r["tracker"]["projected"][0,0]+30,expected)
    close(r["R7L"]["projected"][0],expected)
    scalar_flag,scalar_path=rival(list(h[0]),False)
    close(r["R7"]["projected"][0],scalar_path)
    assert_equal(r["tracker"]["flag"],r["R7L"]["flag"])
    assert r["tracker"]["flag"][0]==1 and r["R7"]["flag"][0]==0
    check("noise-free A1","tracker and R7L endpoints 29.000; R7 endpoint %.6f; legitimate differing flag"%scalar_path[-1])

def compute_cutoff(w,t=20):
    h,q,limits=cutoff(w,t)
    ids=np.arange(len(h))
    f=fit(h,q,w["settings"].sigma,
          fit_random(w["arm"],w["settings"],w["repeat"],t,ids,"check"),s_draws=site_draws(w,ids,t,"check"))
    r=tracker(h,q,f["S"],f["E"],limits)
    return {k:v["flag"] for k,v in r.items()}, f

def site_yield_checks():
    # Dense, separately coded posterior mean given each S, with a missing year.
    r=rng("checks","site"); n=16; S=np.exp(r.normal(np.log(.15),.25,(1,400)))
    q=r.uniform(.1,.4,(1,n)); h=60+np.r_[0,np.cumsum(.8-q[0]/.15+r.normal(0,.5,n))][None,:]; q[0,5]=np.nan
    f=fit(h,q,.2,r,draws=400,s_draws=S); assert_equal(f["S"],S)
    from well_model import TAU_GRID
    keep=np.flatnonzero(np.isfinite(q[0])); D=(np.eye(n+1)[1:]-np.eye(n+1)[:-1])[keep]; total=0.
    for s in S[0]:
        num=den=0.; parts=[]
        for tau in TAU_GRID:
            C=tau**2*np.eye(len(keep))+.04*D@D.T; Ci=np.linalg.inv(C); v=np.diff(h[0])[keep]+q[0,keep]/s
            p=Ci.sum(); a=Ci.sum(0)@v/p; e=v-a; parts.append((-.5*(e@Ci@e+np.linalg.slogdet(C)[1]+np.log(p)),a))
        top=max(x for x,_ in parts); w=[np.exp(x-top) for x,_ in parts]; total+=s*sum(i*j for i,(_,j) in zip(w,parts))/sum(w)
    close(f["mean_E"],[total/400],1e-10)
    check("site specific yield","S draws unchanged by the pumping record; mean renewal equals a dense separate calculation")

def cutoff_checks():
    a=generate("A9_gain",CENTRAL,0,B=16); b=generate("A9_fade",CENTRAL,0,B=16)
    A,_=compute_cutoff(a); B,_=compute_cutoff(b)
    for k in A: assert_equal(A[k],B[k])
    assert np.any(a["h"][:,21:]!=b["h"][:,21:])
    check("A9 identical-history pair","16 blocks; all 8 forecast versions agree")
    changed={k:v.copy() if isinstance(v,np.ndarray) else v for k,v in a.items()}
    for k in ("h","h_obs"): changed[k][:,21:]=1e8
    for k in ("Q","Q_obs","final_Q","E","mean","qstar","rain","weather_u","pumping_noise"):
        changed[k][:,20:]=-1e8
    for k in ("kind","amount","start"): changed[k][:,21:]=-999
    changed["corrected_at"][:,20:]=-999
    C,_=compute_cutoff(changed)
    for k in A: assert_equal(A[k],C[k])
    # Also test publication vintages: modifying a later correction to a
    # historical report must not change the earlier available record.
    w=generate("A13_vintage",CENTRAL,1,B=16); t=20
    original=cutoff(w,t)[1]; altered={k:v.copy() if isinstance(v,np.ndarray) else v for k,v in w.items()}
    not_yet=altered["corrected_at"]>t
    altered["final_Q"][not_yet]=1e12
    assert_equal(original,cutoff(altered,t)[1])
    d,_=compute_cutoff(w,t); f,_=compute_cutoff(altered,t)
    for k in d: assert_equal(d[k],f[k])
    check("cutoff and publication-vintage mutation","all flags invariant to replaced future records")
    # One small A9 validation record, one origin only, no repeated world
    # simulation or scientific score reported. Exercise actual output plumbing.
    small=generate("A9_gain",CENTRAL,77,B=8)
    rec=evaluate(small)
    assert rec["flags"]["tracker"].shape==(8,1)
    agg=new_agg(); accumulate(agg,rec)
    rows=summarize(agg,"CHECK_ONLY",CENTRAL,1)
    assert any(row.get("kind")=="paired" for row in rows)
    # Record-length arms run only in the central case of A1-A6.
    lengths=new_agg(); accumulate(lengths,evaluate(generate("A1",CENTRAL,78,B=8)))
    assert any(row.get("kind")=="length" for row in summarize(lengths,"CHECK_ONLY",CENTRAL,1))
    check("Part A reporting-path validation","one eight-block, one-cutoff A9 validation record; no pilot or full run")

def limits_checks():
    a=generate("A3",CENTRAL,0); b=generate("A6",CENTRAL,0)
    counts=[]
    for world in (a,b):
        breach,_=limit_history(world["Q_obs"],world["kind"][:,:-1],world["amount"][:,:-1],world["start"][:,:-1])
        counts.append(int(breach.sum()))
    assert counts[0]==0 and counts[1]>0
    check("A3/A6 limits",f"A3 breach-years={counts[0]}; A6 breach-years={counts[1]} (validation records only)")
    # Five-year overspent total; nearly spent with two years left.
    q=np.array([[2.,2,2,2,3],[1.,1,1,3,3]])
    kind=np.full_like(q,5,int); amount=np.full_like(q,10.); st=np.zeros_like(kind)
    b,spent=limit_history(q,kind,amount,st)
    assert b[0,-1] and spent[0]==11 and not b[1,-1] and spent[1]==9
    # H9 rising: start a five-year total at y=4, t=7, nine used,
    # first two projected years scaled together to remaining one unit.
    qs=np.array([[1.,1.,1.,1.,3.,3.,3.]])
    kinds=np.ones((1,8),int); kinds[:,4:]=5
    amounts=np.full((1,8),10.); starts=np.zeros((1,8),int); starts[:,4:]=4
    W=np.broadcast_to(qs[:,None,:],(1,1,7))
    E=np.ones_like(W)
    wp,ep,dp,ok,_=predictions(W,E)
    new,label=h9_projection(qs,wp,ep,dp,ok,(kinds,amounts,starts))
    assert label[0]=="rising"
    close((new+ep)[0,0,:2].sum(),1.)
    lapse,_=h9_projection(qs,wp,ep,dp,ok,(kinds,amounts,starts),lapse=True)
    close((lapse+ep)[0,0,2:],wp[0,0,2:])
    check("five-year total","overspent 11/10; nearly spent 9/10; next two projected years total 1")

def flex_checks():
    # Hand record: yearly limit 100; a five-year account of 500 opens at year 3 and
    # is used 160,160,60,60, leaving 60 for its last year. Earlier mean 124, recent 60.
    q=np.array([[100.,100,100,160,160,60,60]]); T=7; L=100.; base=np.array([L])
    kind=np.ones((1,8),int); kind[:,3:]=5
    amount=np.full((1,8),L); amount[:,3:]=500; start=np.zeros((1,8),int); start[:,3:]=3
    W=q[:,None,:]; E=np.zeros_like(W); wp,ep,dp,ok,_=predictions(W,E)
    run=lambda lim,**k:h9_projection(q,wp,ep,dp,ok,lim,**k)
    path,label=run((kind,amount,start),base=base)
    assert label[0]=="bound"; close((path+ep)[0,0],[60,92,100,100,100])
    kept,_=run((kind,amount,start),base=base,lapse=True)
    close((kept+ep)[0,0],[60,108,108,108,108])
    check("flex account held until it ends","last year 60, then 92 and 100: back over two years, never above the yearly limit")
    # The same use with the account invisible: a breach only if none could be open.
    yearly=(np.ones((1,8),int),np.full((1,8),L),np.zeros((1,8),int))
    doubt,readings=flex_readings(q,yearly,np.array([True]))
    assert doubt[0] and len(readings)==6 and all(r[3][0] for r in readings)
    # An account opened at year 3 is one of the readings and repeats the record above.
    lim,b,legal,_=readings[2]; close(run(lim,base=b,legal=legal)[0],path)
    doubt,_=flex_readings(np.minimum(q,L),yearly,np.array([True])); assert not doubt[0]
    doubt,_=flex_readings(q,yearly,np.array([False])); assert not doubt[0]
    doubt,r=flex_readings(np.array([[100.,100,100,300,300,300,60]]),yearly,np.array([True]))
    assert not r[2][3][0] and r[4][3][0]
    # Whole forecast: far above the floor every reading is quiet and the site stays;
    # near the floor the readings differ and it is left out.
    def forecast(last,unsure,use=q):
        used=np.r_[0,use[0].cumsum()]; h=(30+last+used[-1]-used)[None]
        return tracker(h,use,np.ones((1,1)),np.zeros((1,1)),yearly,base=np.array([np.nan]),unsure=np.array([unsure]))
    far=forecast(5000.,True)["H9"]; near=forecast(400.,True)["H9"]
    assert far["flag"][0]==0 and far["label"][0]=="flex unknown, same warning"
    settled=forecast(400.,False)["H9"]
    assert np.isfinite(settled["flag"][0]) and settled["label"][0]=="unbound"
    high=np.array([[100.,100,100,100,100,160,160]])
    assert forecast(5000.,False,high)["H9"]["label"][0]=="paper"
    assert forecast(5000.,True,high)["H9"]["label"][0]=="flex unknown, same warning"
    print("    near-floor site",near["flag"],near["label"],"main",forecast(400.,True)["tracker"]["flag"])
    readings_=[]
    for last in range(10,1000,10): readings_.append(forecast(float(last),True)["H9"]["flag"][0])
    readings_=np.array(readings_); assert np.isnan(readings_).any() and (readings_==1).any() and (readings_==0).any()
    print("    left out between",np.arange(10,1000,10)[np.isnan(readings_)][[0,-1]])
    check("flex account unknown","kept where every possible reading warns alike; left out of the divergence test otherwise; no breach recorded")

def fixed_records():
    # Risk and outcome hand answers.
    H=np.array([[40,29,31,32,33,34,35,36,37]],float); Q=np.ones((1,8))
    assert_equal(risk_set(H,Q)[0,:3],[True,False,True])
    assert outcomes(H,0)[0]==0
    check("isolated dip","not collapse; scoring resumes at next above-floor January")
    H=np.array([[40,29,28,31,32,33,34,35,36,37]],float); Q=np.ones((1,9))
    assert outcomes(H,0)[0]==1
    assert_equal(risk_set(H,Q)[0,:9],[1,0,0,0,0,0,0,1,1])
    check("confirmed collapse and recovery","collapse dated 1; first recovery January 3; re-entry 7")
    H=np.array([[29,31,32,33,34,35,36]],float)
    assert_equal(risk_set(H,np.ones((1,6)))[0],[0,0,0,0,0,1,1])
    check("initially below floor","not at risk initially; re-entry after five consecutive above-floor Januaries")
    # Q/E positive, initial overload crossing at 1 confirmed 2. Surplus years
    # repay at 4, later overload opens new crossing at 6 confirmed 7.
    q=np.array([[3,3,3,0,0,3,3,3,3]],float); e=np.full((1,1,9),2.)
    h=np.c_[np.array([50.]),50+np.cumsum(e[:,0]-q,axis=1)]
    R=h[:,None,:]-30
    b=ledger(R,q[:,None,:],e)
    assert b["ended"][0,0,3] and b["cross"][0,0]==7 and b["confirmation"][0,0]==8
    check("episode repaid and reopened","first episode repaid in flow year 3; new crossing 7, confirmed 8")
    q2=q.copy(); q2[0,3]=np.nan
    r=tracker(h,q2,np.ones((1,1)),e)["tracker"]
    assert r["book"]["unknown"][0,0] and np.isnan(r["flag"][0])
    check("missing year inside episode","unscored; no reconstructed debt")
    q=np.array([[2,0,2,0,0]],float); e=np.array([[[0,0,0,-1,0]]],float)
    h=np.c_[np.array([45.]),45+np.cumsum(e[:,0]-q,axis=1)]
    b=ledger(h[:,None,:]-30,q[:,None,:],e)
    assert_equal(b["case"][0,0],[2,5,2,4,5]); assert b["cross"][0,0]==0
    assert b["confirmation"][0,0]==2
    check("zero pumping/zero and negative renewal","skip cases (v),(iv); skip permits confirmation")
    # Below-floor pre-crossing is undefined, not automatically reached.
    h=np.array([[29.,30.,29.,30.,29.,30.]])
    r=tracker(h,np.zeros((1,5)),np.ones((1,1)),np.ones((1,1)))["tracker"]
    assert np.isnan(r["current"][0,0]) and r["flag"][0]==0
    check("below floor without crossing","undefined distance; no automatic flag")
    # Hand horizon: two below at t+5 and t+6 counts; t+6 alone does not.
    h=np.array([[40,40,40,40,40,29,29],[40,40,40,40,40,31,29],
                [40,40,40,40,40,29,np.nan]],float)
    assert_equal(outcomes(h,0),[1,0,np.nan])
    check("horizon confirmation","t+5 confirmed by t+6; missing confirmation unknown")
    # Explicit forecast margin with constant deficit and known episode.
    for value,expect in [(0,1),(5,1),(6,0)]:
        Q=np.ones((1,8))*2.; E=np.ones((1,1))
        H=np.array([30+value+np.arange(8,-1,-1)],float)
        r=tracker(H,Q,np.ones((1,1)),E)["tracker"]
        assert r["flag"][0]==expect
    check("PNR boundary years","current and t+5 flag; t+6 does not")
    # Even threshold and missingness bounds, not zero-filling.
    f=flag_summary(np.array([[1,0,0,0],[1,0,0,0]],bool),
                   np.array([[1,1,0,0],[1,0,0,0]],bool))
    assert_equal(f["flag"],[1,np.nan]); close(f["p_low"],[.25,.25]); close(f["p_high"],[.75,1.])
    check("draw computability threshold","exactly half scored; fewer than half unscored")
    h=np.arange(12,dtype=float)[None,:]+50; q=np.ones((1,11)); q[0,8]=np.nan
    hs,qs,first,selected=short_record(h,q,8)
    assert first[0]==2 and selected.sum()==8 and np.isnan(qs[0,8]) and np.isnan(qs[0,0])
    check("short record across original calendar gap","8 complete intervals selected; missing interval not compressed")

def power_checks():
    random=rng("checks","copula")
    rates=[(.6,.6,.95),(.2,.2,.95)]
    rates += [(.5,p,q) for p in (.5,.55,.6,.7,.8) for q in (.5,.7,.85)
              if abs(1-.5-p)<=q<=1-abs(.5-p)+1e-12]
    rates += [(.2,p,q) for p in (.15,.2) for q in (.7,.85)]
    rates += [(.5,.5+PLANNED_LEAD,.7),(.5,.5+PLANNED_LEAD/2,.7),(.2,.2-PLANNED_LEAD/2,.7)]
    from statistics import NormalDist
    norm=NormalDist()
    maxse=0.
    for p1,p2,q in rates:
        r=calibrate(p1,p2,q)
        close(agreement(p1,p2,r),q,1e-10)
        x=random.standard_normal((2,CALIBRATION_N)); z=r*x[0]+np.sqrt(max(0,1-r*r))*x[1]
        f=x[0]>norm.inv_cdf(1-p1); g=z>norm.inv_cdf(1-p2)
        for observed,p in ((f.mean(),p1),(g.mean(),p2),((f==g).mean(),q)):
            se=np.sqrt(p*(1-p)/CALIBRATION_N)
            nse=abs(observed-p)/se if se>0 else 0.
            maxse=max(maxse,nse)
            assert nse<=3, (p1,p2,q,observed,p,nse)
    check("Part B marginal rates and agreement",f"{len(rates)} feasible combinations, {CALIBRATION_N:,} independent calibration draws each; max {maxse:.3f} SE")
    c=Case(tpr=.5)
    y,event,groups,units=cohort(c,rng("checks","B_cohort"))
    ch=changing_status(c,y,rng("checks","B_change"))
    aa,bb=paired_flags(c,y,ch,latent(c,groups,rng("checks","B_latent")),identical=True)
    assert_equal(aa,bb)
    from well_model import clustered_counts,bootstrap_pair,scores
    ca=clustered_counts(aa,y,units); cb=clustered_counts(bb,y,units)
    assert scores(ca.sum(0))[2]-scores(cb.sum(0))[2]==0
    iv,_,_=bootstrap_pair(ca,cb,rng("checks","B_boot"),1000)
    assert_equal(iv,[0.,0.])
    check("Part B identical flags","point ΔJ=0; all paired resamples tie")
    # Exercise the production conditional rate mapping, not just calibration.
    r=rng("checks","production_flag_mapping")
    n=CALIBRATION_N; c=Case(B=4)
    outcomes_=np.repeat(np.array([[1.],[1.],[0.],[0.]]),n,axis=1)
    change_=np.repeat(np.array([[False],[True],[False],[True]]),n,axis=1)
    a,b=paired_flags(c,outcomes_,change_,r.standard_normal((2,4,n)))
    rate_targets=((.6,.6,.95),(.5,.6,.7),(.2,.2,.95),(.2,.2,.7))
    maxz=0.
    for i,(p1,p2,agree) in enumerate(rate_targets):
        for observed,p in ((b[i].mean(),p1),(a[i].mean(),p2),((a[i]==b[i]).mean(),agree)):
            z=abs(observed-p)/np.sqrt(p*(1-p)/n)
            maxz=max(maxz,z); assert z<=3
    check("Part B production flag mapping",f"all four outcome × changing strata within {maxz:.3f} SE")
    # Both leads are read separately, and each picks the smaller of two winning cases.
    def row(lead,D,win):
        return dict(B=1000,D=D,G=10,share=.2,rho=.3,unequal=False,pos_multiplier=1.,
                    tpr=.5+lead,fpr=.2,qpos=.7,qneg=.7,win=win,coverage=.95,
                    changing_blocks_median=D,collapsing_changing_blocks_median=D)
    d=decisions([row(PLANNED_LEAD,320,.79),row(PLANNED_LEAD,480,.81),row(PLANNED_LEAD,640,.9),
                 row(EARLIER_LEAD,40,.81),row(EARLIER_LEAD,80,.95)])
    assert [r["D"] for r in d["pareto"]]==[480] and d["collapse_minimum"]==480
    assert [r["D"] for r in d["pareto_at_earlier_lead"]]==[40]
    listed=[c for c in cases() if abs(c.true_delta-c.share*PLANNED_LEAD)<1e-9]
    assert len(listed)==243 and all(feasible(c) is None for c in listed)
    check("Part B planned lead",f"{len(listed)} feasible cases at {PLANNED_LEAD:.2f}; each lead read separately")

def steady_checks():
    # Production rates with a lead at steady sites, in the order steady/changing.
    r=rng("checks","steady_flag_mapping"); n=CALIBRATION_N; maxz=0.
    for lead in (STEADY_LEAD,FULL_STEADY_LEAD):
        c=Case(B=4,tpr=.5+PLANNED_LEAD,steady=lead)
        y=np.repeat(np.array([[1.],[1.],[0.],[0.]]),n,axis=1)
        ch=np.repeat(np.array([[False],[True],[False],[True]]),n,axis=1)
        a,b=paired_flags(c,y,ch,r.standard_normal((2,4,n)))
        for i,(p1,p2,q) in enumerate(((.6,.6+lead,.95),(.5,.54,.7),(.2,.2,.95),(.2,.2,.7))):
            for seen,p in ((b[i].mean(),p1),(a[i].mean(),p2),((a[i]==b[i]).mean(),q)):
                z=abs(seen-p)/np.sqrt(p*(1-p)/n); maxz=max(maxz,z); assert z<=3.5
    close(Case(tpr=.54,share=.25,steady=.02).true_delta,.25*.04+.75*.02)
    check("Part B lead at steady sites",f"rates and agreement within {maxz:.2f} SE; overall lead 0.025 by hand")
    def row(B,D,G,share,win):
        return dict(B=B,D=D,G=G,share=share,win=win,rho=.3,unequal=False,pos_multiplier=1.,qpos=.7,
                    qneg=.7,fpr=.2,steady=STEADY_LEAD,established=0.,r1=1.,coverage=.95)
    need=requirement([row(400,40,20,.1,.79),row(400,80,20,.1,.81),row(1000,160,20,.1,.9),row(1000,160,20,.2,.8)])
    assert [r["D"] for r in need[.1]]==[80] and [r["D"] for r in need[.2]]==[160]
    assert go_ahead(need,1000,160,20,.15) and not go_ahead(need,1000,159,20,.15)
    assert go_ahead(need,400,80,20,.1) and not go_ahead(need,400,80,19,.1) and not go_ahead(need,1e9,1e9,1e9,.6)
    assert not go_ahead(need,1e9,1e9,1e9,.05)
    assert all(feasible(c) is None for c in steady_cases())
    check("Part B go-ahead rule",f"{len(steady_cases())} feasible cases; both neighbouring shares and 20 events required")

def divergence_checks():
    # Sorting ability by counting every pair, against the binned form.
    r=rng("checks","sorting"); hi=r.integers(0,12,60); lo=r.integers(0,9,80)
    pairs=np.mean([(a>b)+.5*(a==b) for a in hi for b in lo])
    pos,neg=np.bincount(hi,minlength=12).astype(float),np.bincount(lo,minlength=12).astype(float)
    close(sorting(pos,neg),pairs)
    cuts=max(np.mean(hi>=k)-np.mean(lo>=k) for k in range(12)); close(best(pos,neg),cuts)
    # Two draws, a margin of 10 feet, yearly loss of 1 then 4 feet: 5 and -10 feet left.
    S=np.array([[.1,.2]]); R=10*S; flows=np.repeat(np.array([[[.1],[.8]]]),5,axis=2)
    close(-depth(R,S,flows),[-2.5])
    check("divergence sorting","equals the count over all pairs; best score equals the best cut-off; projected margin by hand")

def independent_compare(h,q,S,E):
    r=tracker(h,q,S,E); b=r["tracker"]["book"]
    B,K=S.shape; checks=0
    if E.ndim==2: E=np.broadcast_to(E[:,:,None],(B,K,q.shape[1]))
    for i in range(B):
        rs=[]
        for k in range(K):
            for mode,name in (("tracker","tracker"),("credit","credit"),("margin","margin")):
                ref=reading(h[i],q[i],E[i,k],S[i,k],mode=mode)
                p=r[name]
                if name=="tracker":
                    for key in ("case","status","cross_history","confirmation_history",
                                "active_history","unknown_history","ended"):
                        assert_equal(b[key][i,k],ref[key])
                    for key in ("cross","confirmation"): assert_equal(b[key][i,k],ref[key])
                    for key in ("coverage","running_mean","distance_history","debt_history","residual_history"):
                        scale=max(1.,np.nanmax(np.abs(h[i]*S[i,k])) if np.isfinite(S[i,k]) and np.any(np.isfinite(h[i])) else 1.)
                        close(b[key][i,k],ref[key],1e-9*scale)
                    rs.append(ref)
                for key in ("computable","draw_flag","projected_cross","projected_end","reached","projected_flag"):
                    assert_equal(p[key][i,k],ref[key])
                for key in ("current","projected"):
                    scale=max(1.,np.nanmax(np.abs(h[i]*S[i,k])) if np.isfinite(S[i,k]) and np.any(np.isfinite(h[i])) else 1.)
                    close(p[key][i,k],ref[key],1e-9*scale)
            checks+=1
        for k,v in aggregate(rs).items(): close(r["tracker"][k][i],v)
        for name,lin in (("R7",False),("R7L",True)):
            flag,path=rival(h[i],lin); close(r[name]["flag"][i],flag)
            # Cannot-run projection values are not readings; compare computable.
            if np.isfinite(flag): close(r[name]["projected"][i],path)
    return checks,b["checks"],b["undefined"]

def reference_checks(H,Q,E):
    n=0; identities=0; undefined=0
    a,b,c=independent_compare(H,Q,np.ones((len(H),1)),E); n+=a; identities+=b; undefined+=c
    # Fixed-record suite archived here as identical input for both implementations.
    q=np.array([[3,3,3,0,0,3,3,3,3],[2,0,2,0,0,1,1,1,1],
                [2,2,2,2,2,2,2,2,2]],float)
    e=np.array([[2]*9,[0,0,0,-1,0,1,1,1,1],[1]*9],float)[:,None,:]
    h=np.c_[np.full(3,45.),45+np.cumsum(e[:,0]-q,axis=1)]
    q[2,4]=np.nan
    a,b,c=independent_compare(h,q,np.ones((3,1)),e); n+=a; identities+=b; undefined+=c
    rr=rng("checks","reference_random")
    # 1000 independent records with multiple draws, positive/negative/zero
    # inflow, random gaps, varying renewal, and below-floor reserve.
    B=RANDOM_RECORDS; T=15; K=RANDOM_DRAWS
    q=rr.uniform(0,4,(B,T)); q[rr.random(q.shape)<.12]=0.
    E=rr.uniform(-.5,2,(B,K,T))
    E[rr.random(E.shape)<.10]=0
    S=rr.uniform(.05,.3,(B,K))
    h=np.c_[rr.uniform(20,80,B),np.zeros((B,T))]
    h[:,1:]=h[:,:1]+np.cumsum(rr.normal(-1,2,(B,T)),axis=1)
    q[rr.random(q.shape)<.05]=np.nan; h[rr.random(h.shape)<.025]=np.nan
    E[rr.random(E.shape)<.01]=np.nan
    # Some entirely missing draws exercise posterior computability.
    S[rr.random(S.shape)<.03]=np.nan
    a,b,c=independent_compare(h,q,S,E); n+=a; identities+=b; undefined+=c
    check("1000 randomized records: independent reference",f"{a:,} draw comparisons; flags, cases, statuses, crossings, episodes and readings agree")
    # Save and reload actual posterior draws; both implementations get exactly
    # the same input, not separately fitted posterior samples.
    w=generate("A1",CENTRAL,7,B=8); hh,qq,_=cutoff(w,20)
    p=fit(hh,qq,CENTRAL.sigma,rng("checks","saved_posterior"),draws=DRAWS)
    OUT.mkdir(parents=True,exist_ok=True); path=OUT/"well_checks_draws.npz"
    np.savez_compressed(path,h=hh,q=qq,S=p["S"],E=p["E"])
    with np.load(path) as z: a,b,c=independent_compare(z["h"],z["q"],z["S"],z["E"])
    n+=a; identities+=b; undefined+=c
    with path.open("rb") as f: digest=hashlib.file_digest(f,"sha256").hexdigest()
    check("saved posterior draws: independent reference",f"{a:,} draws; SHA256 {digest}")
    # Prove that a corrupted identity aborts rather than silently scoring.
    try: identity_check(np.array([1.]),np.array([1.001]),np.array([1.]))
    except ArithmeticError: pass
    else: raise AssertionError("identity corruption did not stop")
    check("identity guard",f"{identities:,} defined historical distances checked in reference suite; {undefined:,} undefined readings counted; deliberate corruption rejected")
    return digest

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive",action="append",default=[],help="optional saved Part A draw archive to validate independently")
    args=parser.parse_args()
    start=perf_counter()
    print("RICD-Well v0.3 validation | seed",SEED,"| no pilot/full run",flush=True)
    H,Q,E=five_examples()
    noiseless(); site_yield_checks(); cutoff_checks(); limits_checks(); flex_checks(); fixed_records(); power_checks(); steady_checks(); divergence_checks()
    digest=reference_checks(H,Q,E)
    for filename in args.archive:
        with np.load(filename) as z:
            n=0
            for key in z.files:
                if not key.endswith("_S"): continue
                prefix=key[:-2]
                a,_,_=independent_compare(z[prefix+"_h"],z[prefix+"_q"],z[key],z[prefix+"_E"])
                n+=a
                # For shortened draws compare full-ledger arm as well.
                if "_n" in prefix:
                    full=prefix.rsplit("_n",1)[0]
                    a,_,_=independent_compare(z[full+"_h"],z[full+"_q"],z[key],z[prefix+"_E"])
                    n+=a
        check("external archived draws",f"{filename}: {n} comparisons")
    # §6 pilot is an execution check deliberately not run on user instruction.
    print("NOT RUN pilot timing (explicit user instruction); stochastic-world occurrence rates require Part A",flush=True)
    LOG.append(dict(check="pilot timing",status="NOT RUN",detail="User instructed not to run pilot"))
    elapsed=perf_counter()-start
    write_results("well_checks",dict(seed=SEED,random_records=RANDOM_RECORDS,random_draws=RANDOM_DRAWS,
                       calibration_n=CALIBRATION_N,pilot_run=PILOT_RUN),LOG,seconds=elapsed,draw_sha256=digest)
    print(f"ALL EXECUTED CHECKS PASSED ({sum(x['status']=='PASS' for x in LOG)} checks; {elapsed:.2f}s)",flush=True)

if __name__=="__main__": main()
