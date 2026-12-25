"""Independent scalar Well C-CT reference, derived from v0.3 §§3–7.
No import of production model. Primarily an oracle for the validation suite.
"""
from math import isfinite, log, exp, nan
from statistics import median
import numpy as np

FLOOR=30.
TOL=1e-9
HORIZON=5
MISSING,BELOW,ABOVE,SKIP=-1,0,1,2

def line(values):
    points=[(i,v) for i,v in enumerate(values) if isfinite(v)]
    if len(points)<3: return nan,nan
    slope=median([(y-x)/(j-i) for n,(i,x) in enumerate(points)
                            for j,y in points[n+1:]])
    intercept=median([v-slope*i for i,v in points])
    return slope,intercept+slope*(len(values)-1)

def reading(h,w,e,s,floor=FLOOR,mode="tracker"):
    """One record and one draw. h levels in feet, w/e volumes."""
    h=list(map(float,h)); w=list(map(float,w)); e=list(map(float,e)); s=float(s)
    n=len(w)
    if len(h)!=n+1 or len(e)!=n: raise ValueError("cutoff shape")
    reserve=[(v-floor)*s for v in h]
    scale=max([abs(v) for v in reserve if isfinite(v)]+[1e-15])
    case=[]; status=[]; ratios=[]; means=[]; deficits=[]; residual=[]
    for i in range(n):
        W,E=w[i],e[i]
        # CHOICE: require both January endpoints for a complete reading.
        complete=all(isfinite(v) for v in (W,E,reserve[i],reserve[i+1])) and W>=0
        if not complete: c=0
        elif E>0: c=1
        elif W>0: c=2 if E==0 else 3
        else: c=5 if E==0 else 4
        case.append(c)
        ratios.append(W/E if c==1 else nan)
        win=[v for v in ratios[max(0,i-2):i+1] if isfinite(v)]
        m=sum(win)/len(win) if len(win)>=2 else nan
        means.append(m); deficits.append(W-E if complete else nan)
        residual.append(reserve[i+1]-reserve[i]+W-E if complete else nan)
        if c==1 and isfinite(m): status.append(ABOVE if m>1 else BELOW)
        elif c in (2,3): status.append(ABOVE)
        elif c in (4,5): status.append(SKIP)
        else: status.append(MISSING)
    pending=None; opening=None; confirmation=None; lost=False
    cross_hist=[]; confirm_hist=[]; active_hist=[]; unknown_hist=[]; ended=[]
    dist_hist=[]; debt_hist=[]; resid_hist=[]
    distance=nan
    for i,st in enumerate(status):
        if opening is not None:
            if not isfinite(deficits[i]): lost=True
        elif not lost:
            if st==ABOVE:
                if pending is None: pending=i
                else: opening,confirmation=pending,i; pending=None
            elif st!=SKIP: pending=None
        repay=False; distance=nan; debt=nan; totalres=nan
        if opening is not None:
            if not lost:
                debt=sum(deficits[opening:i+1]); totalres=sum(residual[opening:i+1])
                distance=reserve[opening]-debt
                if not isfinite(distance) or abs(distance-(reserve[i+1]-totalres))>TOL*scale:
                    raise ArithmeticError("reference identity")
                repay=debt<=0
        cross_hist.append(-1 if opening is None else opening)
        confirm_hist.append(-1 if confirmation is None else confirmation)
        ended.append(repay)
        if repay:
            opening=None; confirmation=None; distance=debt=totalres=nan
        active_hist.append(opening is not None); unknown_hist.append(lost)
        dist_hist.append(distance); debt_hist.append(debt); resid_hist.append(totalres)
    window=list(zip(w[-5:],e[-5:]))
    # Draft 12: work and renewal each held at their recent mean, years with both known.
    # CHOICE: missing reserve alone does not erase known work and renewal.
    known=[(W,E) for W,E in window if isfinite(W) and isfinite(E)]
    logok=len(known)>=3
    dp=[sum(W for W,_ in known)/len(known)-sum(E for _,E in known)/len(known)]*5 if logok else [nan]*5
    margin=reserve[-1]
    if mode=="margin": current=margin; lost_for_projection=False
    elif mode=="credit": current=margin if opening is not None and not lost else nan; lost_for_projection=lost
    else: current=distance; lost_for_projection=lost
    computable=not lost_for_projection and isfinite(margin) and all(isfinite(d) for d in dp)
    reached=isfinite(current) and current<=0
    future=[]; projected_cross=[]; projected_end=[]
    live=opening is not None
    capacity=reserve[opening] if live else nan
    debt=sum(deficits[opening:]) if live and not lost else nan
    cumres=sum(residual[opening:]) if live and not lost else nan
    for j,deficit in enumerate(dp,1):
        new=False; close=False; d=nan
        if computable:
            if mode=="margin":
                margin-=deficit; d=margin
            else:
                if not live and deficit>0:
                    live=True; capacity=margin; debt=0.; cumres=0.; new=True
                margin-=deficit
                if live:
                    debt+=deficit
                    raw=capacity-debt
                    pscale=max(scale,sum(abs(v) for v in dp))
                    if abs(raw-(margin-cumres))>TOL*pscale: raise ArithmeticError("reference projected identity")
                    if debt<=0: live=False; close=True
                    else: d=margin if mode=="credit" else raw
        future.append(d); projected_cross.append(j if new else -1); projected_end.append(close)
    projected_hit=any(isfinite(x) and x<=0 for x in future)
    return dict(case=case,status=status,coverage=ratios,running_mean=means,
                cross=-1 if opening is None else opening,
                confirmation=-1 if confirmation is None else confirmation,
                cross_history=cross_hist,confirmation_history=confirm_hist,
                active_history=active_hist,unknown_history=unknown_hist,ended=ended,
                distance_history=dist_hist,debt_history=debt_hist,residual_history=resid_hist,
                current=current,projected=future,projected_cross=projected_cross,
                projected_end=projected_end,log_projection=logok,
                computable=computable,draw_flag=float(reached or projected_hit) if computable else nan,
                reached=float(reached) if computable else nan,
                projected_flag=float(projected_hit) if computable else nan)

def aggregate(draws):
    available=[d["draw_flag"] for d in draws if isfinite(d["draw_flag"])]
    n=len(available); k=len(draws); hits=sum(available)
    return dict(flag=float(hits/n>=.5) if n and 2*n>=k else nan,
                probability=hits/n if n else nan,p_low=hits/k,p_high=(hits+k-n)/k,
                missing_fraction=1-n/k)

def rival(h,linear=False,floor=FLOOR):
    window=list(h[-5:])
    if not isfinite(window[-1]) or (not linear and any(v<=0 for v in window if isfinite(v))):
        return nan,[nan]*5
    vals=window if linear else [log(v) if isfinite(v) else nan for v in window]
    slope,level=line(vals)
    pred=[level+slope*j for j in range(1,6)]
    if not linear: pred=[exp(v) for v in pred]
    return ((float(window[-1]<=floor or any(v<=floor for v in pred)) if isfinite(slope) else nan),pred)
