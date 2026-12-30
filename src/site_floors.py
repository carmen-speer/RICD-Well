"""One floor for each site, joined by the site's own number and never by its place in a list.

Protocol section 4.1. Every step that reads a floor (the tracker, both rivals, who may be scored,
the outcome, the count of separate events) takes it from here, so that all hold a site to the same one.
"""
from __future__ import annotations
import numpy as np
from measured_floor import GROUPS, need_group

def calendar(y):
    """A calendar year as a whole number; -1 where it is unknown. A column of a table, or half a year, is refused."""
    if y is None or not np.isfinite(y) or y<0: return -1
    if y!=round(y) or not 1900<=y<=2100: raise ValueError(f"{y} is no calendar year")
    return int(y)

def may_be_forecast(first,years):
    """Site by forecast year: True where need and floor were both known by the end of that year.
    Forecasts, rivals, the risk set, membership of a secondary test and the events all take this one mask."""
    first=np.asarray(first)[:,None]; return (first>=0)&(np.asarray(years)[None,:]>=first)

def floors_of_sites(sites,record,shared,individual=None,individual_groups=()):
    """Floor, group, first year from which the site may be forecast, and the reason where there is none.

    sites       site numbers in the order wanted, none twice
    record      {site: (acres each well serves, calendar year at whose end that was known)}
    shared      {name of group: floor in feet, or None if not supported}
    individual  {site: (floor in feet, year from which it was known)}, read only for individual_groups,
                the groups that won their own contest;
                a group whose shared floor is not supported holds no contest and gets no floor of either kind
    A site without an answer gets nan, and no forecast, rival or outcome reads nan as a floor.
    """
    sites=list(sites); names=list(GROUPS)
    if len(set(sites))<len(sites): raise ValueError("a site is listed twice")
    if any(s is None or s!=s or str(s).strip()=="" for s in sites): raise ValueError("a site without a number")
    if set(shared)!=set(names) or not set(individual_groups)<=set(names): raise ValueError("unknown group of need")
    for g,f in shared.items():
        if f is not None and not (np.isfinite(f) and f>0): raise ValueError(f"floor of the group {g} is no height")
    floor=np.full(len(sites),np.nan); group=np.full(len(sites),-1); first=np.full(len(sites),-1); why=[None]*len(sites)
    for i,s in enumerate(sites):
        acres,year=record.get(s,(np.nan,-1)); year=calendar(year); g=int(need_group(acres))
        if g<0 or year<0: why[i]="need not known"; continue
        group[i]=g; name=names[g]
        if shared[name] is None: why[i]="floor of the group not supported"; continue
        if name in individual_groups:
            f,y=(individual or {}).get(s,(np.nan,-1)); y=calendar(y)
            if not (np.isfinite(f) and f>0 and y>=0): why[i]="no floor of its own"; continue
            floor[i]=f; first[i]=max(year,y)
        else: floor[i]=shared[name]; first[i]=year
    return floor,group,first,why
