"""The satellite check of reported pumping: does the water reported for each acre that is seen to be irrigated drift at some sites and not at
their neighbours? A report beside the verdict. It decides nothing, corrects no figure, and accuses nobody: less water reported on the same land may
be a report that has fallen behind or a farmer who has learned to use less, and a map cannot tell the two apart. Tried on made-up maps only.

  water per acre   logarithm of the block's reported pumping less that of the irrigated land mapped in it, for each year that has both
  drift            its yearly slope, with the rain of the division beside it, so that wet and dry years are not read as a drift. How far one year
                   leans like the last is not known: every strength in RHO is tried, at the true distance between calendar years, and each counts as
                   far as the record supports it, so that the error of the slope holds that doubt as well
  neighbours       the median drift of the other sites of the district. A drift that all share (better machines, or a change in the maps) is given by
                   itself and raises no flag at any site
  flag             -1 where a site's drift lies below its neighbours' by at least LEAST a year and by more than LINE standard errors of the difference, the doubt about the neighbours' median included; 1 above likewise;
                   0 in step; nan where there are fewer than YEARS years, too little land, or fewer than OTHERS neighbours
What the error rests on (model): errors of a year's logarithm that lean on the year before by one of the strengths in RHO, none of them negative, each as likely
beforehand; no other knowledge of slope, rain or size of the error; neighbours whose errors are free of one another, and a median that errs as in a large normal group.
LINE is therefore a line for sorting sites and no proven chance of error: honest sites are flagged far less often than 5% where years are free of each other, and more often
where they lean strongly. An error that a district shares mostly drops out, but where the neighbours share one and the site does not, an honest site is flagged at up to one
in four (src/protocol_trials/neighbours_that_err_together.py).
Only maps and reports of years before the forecast are read, the reports as corrected later. The reading of a failure judges each site once on all its maps, later
ones included: a grouping in hindsight, which cannot confirm why an early forecast failed."""
from __future__ import annotations
import numpy as np
import scoring as X
from calibration import ACRES

READINGS=("compatible with reports that drift, or with real cutbacks the map missed","the drift of reports explains nothing here; the failure counts against the hypothesis in this domain","cannot tell")
YEARS=10; LAND=.02; OTHERS=10; LEAST=.01; LINE=1.645; LAST_MAP=2017; RHO=np.linspace(0,.95,20)
FIRST_READING="compatible is no excuse: the first reading can also arise where the hypothesis is false and every report is honest"
ROUGH="a rough sorting of sites, with no proven chance of error: it takes neighbours to err each by itself; where years lean strongly alike, or the neighbours share an error that the site does not, more honest sites are flagged"
IN_HINDSIGHT="each site judged once on all its maps, later years included, and on reports as corrected later; no independent word on why an early forecast failed"

def drift(use,land,x,years):
    """Slope a year and its standard error, sites by one. use: pumping; land: share of the block irrigated; x: rain index; all sites by years."""
    with np.errstate(divide="ignore",invalid="ignore"): y=np.where((use>0)&(land>=LAND),np.log(use)-np.log(land),np.nan)
    b=np.full(len(y),np.nan); e=b.copy(); known={}
    for i in range(len(y)):
        k=np.isfinite(y[i])&np.isfinite(x[i])
        if k.sum()<YEARS: continue
        t=years[k]-years[k].mean(); M=np.c_[np.ones(k.sum()),t,x[i,k]]; n=len(t); key=tuple(years[k])
        if np.linalg.matrix_rank(M)<3: continue
        if key not in known: V=RHO[:,None,None]**abs(t[:,None]-t[None]); known[key]=np.linalg.inv(V),np.linalg.slogdet(V)[1]          # years apart by the calendar, whatever is missing between them
        P,ld=known[key]; A=M.T@P@M; C=np.linalg.inv(A); c=np.einsum("rab,rb->ra",C,M.T@P@y[i,k]); r=y[i,k]-c@M.T; s=np.maximum(np.einsum("ra,rab,rb->r",r,P,r),1e-24)
        w=-.5*(ld+np.linalg.slogdet(A)[1]+(n-3)*np.log(s)); w=np.exp(w-w.max()); w/=w.sum(); b[i]=w@c[:,1]; e[i]=np.sqrt(w@(s/(n-5)*C[:,1,1]+(c[:,1]-b[i])**2))
    return b,e

def against_neighbours(b,e,district):
    """Flags, and for each district its shared drift with the number of sites behind it."""
    flag=np.full(len(b),np.nan); shared={}
    for d in np.unique(district[district>=0]):
        k=np.flatnonzero((district==d)&np.isfinite(b))
        if len(k): shared[int(d)]=(float(np.median(b[k])),len(k))
        for i in k:
            o=b[k[k!=i]]; near=e[k[k!=i]]
            if len(o)<OTHERS: continue
            gap=b[i]-np.median(o); doubt=1.2533*np.sqrt((o.var()+np.median(near)**2)/len(o)); flag[i]=np.sign(gap) if abs(gap)>=LEAST and abs(gap)>LINE*np.hypot(e[i],doubt) else 0          # 1.2533: the error of a median against that of a mean
    return flag,shared

def flags(p,years,land,rain,last_map=LAST_MAP):
    """Site-years of the forecasts: the flag each one had when it was made. land: sites by years of p.q (nan where no map). The pumping is the corrected one, read up to the year before the forecast."""
    members=X.block_members(p.xy,p.points,p.radius); use=X.block_use(members,p.points,dict(q=p.q,force=p.force),len(p.name))[0]/(np.pi*p.radius**2*ACRES); T=use.shape[1]; cal=np.arange(p.first,p.first+T); x=np.array([[rain.get(d,{}).get(y,np.nan) for y in cal] for d in p.division]); out=np.full((len(p.name),len(years)),np.nan); shared={}
    for j,t in enumerate(years):
        k=(cal<t)&(cal<=last_map); out[:,j],shared=against_neighbours(*drift(use[:,k],land[:,k],x[:,k],cal[k]),p.district)
    return out,shared

def reading(step,flagged):
    """How a failure of the tracker may be read, fixed in advance (ruled January 1, 2027). step, flagged: lines of a table for sites in step with their neighbours and
    for sites that report less for the same land. An excuse needs more than a failure does: at sites in step the tracker must lead both trend rivals with
    the whole interval above zero, and at flagged sites it must fail to lead one of them. No lead over one of them at sites in step ends the matter. Anything between: cannot tell,
    and so does a lead that has no value, as in a group without a collapse. Judged on the figures as they are, and not as rounded for a table."""
    exact=lambda x,k:((x.get("lead_over_"+k) or {}).get("exact") or [None]*3); rivals=("R7","R7L"); s,f=([exact(x,k) for k in rivals] for x in (step,flagged)); none=lambda v:v is None or not np.isfinite(v)
    if any(not none(v[0]) and v[0]<=0 for v in s): return READINGS[1]
    if any(none(v[0]) or none(v[1]) or v[1]<=0 for v in s): return READINGS[2]
    return READINGS[0] if not any(none(v[0]) for v in f) and any(v[0]<=0 for v in f) else READINGS[2]

def report(p,f,land,rain,row,last_map=LAST_MAP,failed=False):
    """Scores on site-years in step with the land and out of step with it; row: one line of a table, as src/beside.py makes it.
    failed: has the registered test failed? Only then is there a failure to read. The registered report enters through satellite in src/beside.py, which asks the verdict itself."""
    g,shared=flags(p,f["years"],land,rain,last_map); names={-1:"less water reported for the same land than neighbours",0:"in step with neighbours",1:"more water reported for the same land than neighbours"}
    scores={**{v:row(p,f,g==k) for k,v in names.items()},"no answer":row(p,f,np.isnan(g)),"without the sites that report less than neighbours":row(p,f,g!=-1)}
    # For reading a failure each site is judged once, on all its maps. Judged forecast by forecast, a report that is about to fall behind counts as in step until it shows.
    last=flags(p,[last_map+1],land,rain,last_map)[0]; whole={v:row(p,f,np.repeat(last==k,g.shape[1],1)) for k,v in names.items()}
    return dict(note="beside the verdict; decides nothing; a drift is no proof of a false report",reading_of_the_failure=reading(whole[names[0]],whole[names[-1]]) if failed else "none: the tracker did not fail",about_the_first_reading=FIRST_READING,sites_judged_on_all_their_maps=whole,about_this_grouping=IN_HINDSIGHT,about_the_flags=ROUGH,sites_flagged_at_the_last_forecast={v:int((g[:,-1]==k).sum()) for k,v in names.items()},sites_without_an_answer=int(np.isnan(g[:,-1]).sum()),drift_shared_by_each_district={k:dict(yearly=round(a,4),sites=n) for k,(a,n) in shared.items() if n>=20},
        scores=scores)
