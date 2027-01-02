"""The satellite check of reported pumping: does the water reported for each acre that is seen to be irrigated drift at some sites and not at
their neighbours? A report beside the verdict. It decides nothing, corrects no figure, and accuses nobody: less water reported on the same land may
be a report that has fallen behind or a farmer who has learned to use less, and a map cannot tell the two apart. Tried on made-up maps only.

  water per acre   logarithm of the block's reported pumping less that of the irrigated land mapped in it, for each year that has both
  drift            its yearly slope, with the rain of the division beside it, so that wet and dry years are not read as a drift
  neighbours       the median drift of the other sites of the district. A drift that all share (better machines, or a change in the maps) is given by
                   itself and raises no flag at any site
  flag             -1 where a site's drift lies below its neighbours' by at least LEAST a year and by more than LINE standard errors; 1 above likewise;
                   0 in step; nan where there are fewer than YEARS years, too little land, or fewer than OTHERS neighbours
Only maps and reports of years before the forecast are read."""
from __future__ import annotations
import numpy as np
import scoring as X
from calibration import ACRES

READINGS=("compatible with reports that drift, or with real cutbacks the map missed","the drift of reports explains nothing here; the failure counts against the hypothesis in this domain","cannot tell")
YEARS=10; LAND=.02; OTHERS=10; LEAST=.01; LINE=1.645; LAST_MAP=2017

def drift(use,land,x,years):
    """Slope a year and its standard error, sites by one. use: pumping; land: share of the block irrigated; x: rain index; all sites by years."""
    with np.errstate(divide="ignore",invalid="ignore"): y=np.where((use>0)&(land>=LAND),np.log(use)-np.log(land),np.nan)
    b=np.full(len(y),np.nan); e=b.copy()
    for i in range(len(y)):
        k=np.isfinite(y[i])&np.isfinite(x[i])
        if k.sum()<YEARS: continue
        t=years[k]-years[k].mean(); M=np.c_[np.ones(k.sum()),t,x[i,k]]; c,_,rank,_=np.linalg.lstsq(M,y[i,k],rcond=None)
        if rank<3: continue
        r=y[i,k]-M@c; r1=np.clip((r[1:]@r[:-1])/(r@r) if r@r>0 else 0,0,.8); b[i]=c[1]; e[i]=np.sqrt(r@r/(len(r)-3)*np.linalg.inv(M.T@M)[1,1]*(1+r1)/(1-r1))          # years that lean the same way count for less
    return b,e

def against_neighbours(b,e,district):
    """Flags, and for each district its shared drift with the number of sites behind it."""
    flag=np.full(len(b),np.nan); shared={}
    for d in np.unique(district[district>=0]):
        k=np.flatnonzero((district==d)&np.isfinite(b))
        if len(k): shared[int(d)]=(float(np.median(b[k])),len(k))
        for i in k:
            o=b[k[k!=i]]
            if len(o)<OTHERS: continue
            gap=b[i]-np.median(o); flag[i]=np.sign(gap) if abs(gap)>=LEAST and abs(gap)>LINE*e[i] else 0
    return flag,shared

def flags(p,years,land,rain,last_map=LAST_MAP):
    """Site-years of the forecasts: the flag each one had when it was made. land: sites by years of p.q (nan where no map). The pumping is the corrected one, read up to the year before the forecast."""
    members=X.block_members(p.xy,p.points,p.radius); use=X.block_use(members,p.points,dict(q=p.q,force=p.force),len(p.name))[0]/(np.pi*p.radius**2*ACRES); T=use.shape[1]; cal=np.arange(p.first,p.first+T); x=np.array([[rain[d].get(y,np.nan) for y in cal] for d in p.division]); out=np.full((len(p.name),len(years)),np.nan); shared={}
    for j,t in enumerate(years):
        k=(cal<t)&(cal<=last_map); out[:,j],shared=against_neighbours(*drift(use[:,k],land[:,k],x[:,k],cal[k]),p.district)
    return out,shared

def reading(step,flagged):
    """How a failure of the tracker may be read, fixed in advance (ruled January 1, 2027). step, flagged: lines of a table for sites in step with their neighbours and
    for sites that report less for the same land. An excuse needs more than a failure does: at sites in step the tracker must lead both trend rivals with
    the whole interval above zero, and at flagged sites it must fail to lead one of them. No lead at sites in step ends the matter. Anything between: cannot tell."""
    lead=lambda x,k:x.get("lead_over_"+k); rivals=("R7","R7L")
    if any(lead(step,k) is None for k in rivals): return READINGS[2]
    if any(lead(step,k)["lead"]<=0 for k in rivals): return READINGS[1]
    clear=all(lead(step,k)["interval"] is not None and lead(step,k)["interval"][0]>0 for k in rivals)
    return READINGS[0] if clear and all(lead(flagged,k) is not None for k in rivals) and any(lead(flagged,k)["lead"]<=0 for k in rivals) else READINGS[2]

def report(p,f,land,rain,row,last_map=LAST_MAP):
    """Scores on site-years in step with the land and out of step with it; row: one line of a table, as src/beside.py makes it."""
    g,shared=flags(p,f["years"],land,rain,last_map); names={-1:"less water reported for the same land than neighbours",0:"in step with neighbours",1:"more water reported for the same land than neighbours"}
    scores={**{v:row(p,f,g==k) for k,v in names.items()},"no answer":row(p,f,np.isnan(g)),"without the sites that report less than neighbours":row(p,f,g!=-1)}
    # For reading a failure each site is judged once, on all its maps. Judged forecast by forecast, a report that is about to fall behind counts as in step until it shows.
    last=flags(p,[last_map+1],land,rain,last_map)[0]; whole={v:row(p,f,np.repeat(last==k,g.shape[1],1)) for k,v in names.items()}
    return dict(note="beside the verdict; decides nothing; a drift is no proof of a false report",if_the_tracker_failed=reading(whole[names[0]],whole[names[-1]]),sites_judged_on_all_their_maps=whole,sites_flagged_at_the_last_forecast={v:int((g[:,-1]==k).sum()) for k,v in names.items()},sites_without_an_answer=int(np.isnan(g[:,-1]).sum()),drift_shared_by_each_district={k:dict(yearly=round(a,4),sites=n) for k,(a,n) in shared.items() if n>=20},
        scores=scores)
