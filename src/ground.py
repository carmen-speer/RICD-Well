"""What the ground at each site holds and gives, worked out from drillers' logs, and again when the rock is moved.

Protocol 4.4 and 5. Specific yield: the mean of the nearest five logs drilled before the forecast whose layers are known, if the
nearest lies within the calibrated distance (or half a mile), and the regional mean otherwise. Each log is averaged over the
site's own soaked depth, that of its first eligible January, which it keeps for its whole history. An individual floor is worked
out once, from the logs at hand in the first year that gives one.

A log's layers are laid on the site's map by their height above the log's own rock. When the rock is moved, the layers stay where
they are and the rock cuts them: rock 2 feet higher takes away the lowest 2 feet of layers, and rock 2 feet lower lies under 2
feet of ground that no log describes. Reads no file; the converters hand it the logs. Tried on made-up ground only.
Still to write: one draw of each material's own value shared by all sites that hold it (protocol 4.4), a setting of the registration.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from calibration import LOGS_USED, OWN_LOG, distances
from individual_floors import site_floor
from make_logs import soaked_yield

NEAREST=40          # logs looked through at each site before the regional mean is taken

@dataclass
class Logs:
    """layers: for each log (top, bottom, known share, share times specific yield, feet by grade as shares of the layer), depths in feet."""
    xy: np.ndarray
    year: np.ndarray            # year drilled
    rock: np.ndarray            # depth of the rock
    layers: list
    s: np.ndarray               # yield of each log over its own soaked depth, for the regional mean

def yields(site,logs,near,deep,change):
    """Yield of each of these logs over the site's soaked depth: from the moved rock up to `deep` feet above the mapped one."""
    return np.array([soaked_yield([(t,b,k,v) for t,b,k,v,_ in logs.layers[i]],logs.rock[i]-deep,logs.rock[i]-change)[0] for i in near])

def ground(xy,logs,thickness,years,reach,error,spread,shared,need_year,curve=None,individual=None):
    """A function of the change of the rock at each site, for Place.ground.

    thickness   feet from the mapped rock to the water in the site's first eligible January; nan without one
    years       calendar year of each January column; reach: the distance of protocol 4.4, None if no distance helps
    error       of a mean of five logs; spread: of the regional mean
    shared      each site's shared floor; need_year: the year at whose end its need was known, -1 if never
    curve       the five coefficients of protocol 4.1, learned beforehand and never again; individual: sites that take a floor of their own"""
    n=len(xy); years=np.asarray(years); individual=np.zeros(n,bool) if individual is None else np.asarray(individual,bool); far=0. if reach is None else max(reach,OWN_LOG)
    d=distances(xy,logs.xy) if len(logs.xy) else np.zeros((n,0)); order=np.argsort(d,1,kind="stable")
    def at(change):
        change=np.broadcast_to(np.asarray(change,float),n); s=np.full((n,len(years)),np.nan); e=np.full(s.shape,float(spread)); floor=np.array(shared,float); since=np.array(need_year,int)
        for t,y in enumerate(years):
            old=(logs.year<y)&np.isfinite(logs.s)
            if old.any(): s[:,t]=logs.s[old].mean()
        for i in range(n):
            if np.isfinite(thickness[i]) and reach is not None:
                known={}
                for t,y in enumerate(years):
                    near=[k for k in order[i] if logs.year[k]<y][:NEAREST]; new=[k for k in near if k not in known]
                    known.update(zip(new,yields(i,logs,new,thickness[i],change[i]))); use=[k for k in near if np.isfinite(known[k])][:LOGS_USED]
                    if len(use)==LOGS_USED and d[i,use[0]]<=far: s[i,t]=np.mean([known[k] for k in use]); e[i,t]=error
            if individual[i]:
                floor[i]=np.nan; since[i]=-1; close=[k for k in order[i] if d[i,k]<=far]
                for y in sorted({int(logs.year[k]) for k in close}) if need_year[i]>=0 else ():
                    use=[k for k in close if logs.year[k]<=y][:LOGS_USED]
                    if d[i,use[0]]<=OWN_LOG: use=use[:1]                    # layers of its own
                    first=lambda c:np.array([site_floor([(a,b,g) for a,b,_,_,g in logs.layers[k]],logs.rock[k]-c,curve) for k in use])
                    if np.isfinite(first(0.)).any():
                        # The year and the logs are those of the map as it stands; only the heights change with the rock.
                        have=np.isfinite(first(0.)); f=first(change[i])[have]; floor[i]=f.mean() if np.isfinite(f).all() else np.nan; since[i]=max(int(need_year[i]),y) if np.isfinite(floor[i]) else -1; break
        return dict(s_mean=s,s_error=e,floor=floor,since=since)
    return at
