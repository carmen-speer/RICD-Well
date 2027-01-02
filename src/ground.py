"""What the ground at each site holds and gives, worked out from drillers' logs, and again when the rock is moved.

Protocol 4.4 and 5. Specific yield: the mean of the nearest five logs drilled before the forecast whose layers are known, if the
nearest lies within the calibrated distance (or half a mile), and the regional mean otherwise. Each log is averaged over the
site's own soaked depth, that of its first eligible January, which it keeps for its whole history. An individual floor is worked
out once, from the logs at hand in the first year that gives one.

A log's layers are laid on the site's map by their height above the log's own rock. When the rock is moved, the layers stay where
they are and the rock cuts them: rock 2 feet higher takes away the lowest 2 feet of layers, and rock 2 feet lower lies under 2
feet of ground that no log describes. Reads no file; the converters hand it the logs. Tried on made-up ground only.
With each yield goes what it was read from: the share of every line of the table in it (`holds`), so that the value of each material can
be drawn once for all sites that hold it (src/materials.py).
Products are added up in plain steps, one material after another. A matrix product rounds its last digit as the processor likes, and the seal of
src/scoring.py, which covers what this gives, then differs from machine to machine.
"""
from __future__ import annotations
from dataclasses import dataclass
import copy, hashlib
import numpy as np
from calibration import LOGS_USED, OWN_LOG, distances
from individual_floors import site_floor
from make_logs import LEAST_COVER, LEAST_SOAKED
from materials import ENTRIES, VALUE
from measured_floor import once

@dataclass
class Logs:
    """layers: for each log (top, bottom, known share, share of each entry of src/materials.py, feet by grade as shares of the layer), depths in feet."""
    xy: np.ndarray
    year: np.ndarray            # year drilled
    rock: np.ndarray            # depth of the rock
    layers: list
    shares: np.ndarray          # logs by entries: what each log holds over its own soaked depth, for the regional mean; nan where it cannot be said

def soaked_shares(layers,level,bottom):
    """What the ground holds from the water level to the bottom: the share of each entry, by the rules of make_logs.soaked_yield. Ground without a
    value is filled in the proportions of the known ground. None under 10 feet, under 80% known, or where the log contradicts itself."""
    deep=bottom-level; clean=once([(t,b,np.r_[k,v]) for t,b,k,v,_ in layers],level,bottom) if deep>=LEAST_SOAKED else None
    if clean is None: return None
    total=sum(((b-t)*x for t,b,x in clean),np.zeros(1+len(ENTRIES))); return total[1:]/total[0] if total[0]>=LEAST_COVER*deep else None

def held(logs,near,deep,change):
    """Shares of each of these logs over the site's soaked depth: from the moved rock up to `deep` feet above the mapped one."""
    return [soaked_shares(logs.layers[i],logs.rock[i]-deep,logs.rock[i]-change) for i in near]

def ground(xy,logs,thickness,years,reach,error,spread,shared,need_year,curve=None,individual=None):
    """A function of the change of the rock at each site, for Place.ground.

    thickness   feet from the mapped rock to the water in the site's first eligible January; nan without one
    years       calendar year of each January column; reach: the distance of protocol 4.4, None if no distance helps
    error       of a mean of five logs; spread: of the regional mean
    shared      each site's shared floor; need_year: the year at whose end its need was known, -1 if never
    curve       the coefficients of protocol 4.1, learned beforehand and never again: five for all, or a row of five for each site, since every group of
                need learns its own; individual: sites that take a floor of their own
    Everything is copied first, so that nothing done to these tables later can change what this function gives."""
    xy,logs,thickness,shared,need_year,curve,individual=copy.deepcopy((np.asarray(xy,float),logs,np.asarray(thickness,float),shared,need_year,curve,individual)); n=len(xy); years=np.array(years,int); individual=np.zeros(n,bool) if individual is None else np.asarray(individual,bool); far=0. if reach is None else max(reach,OWN_LOG)
    if individual.any():
        curve=np.asarray(curve,float)
        if curve.shape not in ((5,),(n,5)) or not np.isfinite(np.broadcast_to(curve,(n,5))[individual]).all(): raise ValueError("a site that takes a floor of its own needs the five coefficients of its group")
        curve=np.broadcast_to(curve,(n,5)).copy()
    d=distances(xy,logs.xy) if len(logs.xy) else np.zeros((n,0)); order=np.argsort(d,1,kind="stable")
    def at(change):
        change=np.broadcast_to(np.asarray(change,float),n); holds=np.zeros((n,len(years),len(ENTRIES))); e=np.full(holds.shape[:2],float(spread)); floor=np.array(shared,float); since=np.array(need_year,int)
        for t,y in enumerate(years):
            old=(logs.year<y)&np.isfinite(logs.shares).all(1)
            if old.any(): holds[:,t]=logs.shares[old].mean(0)
        for i in range(n):
            if np.isfinite(thickness[i]) and reach is not None:
                known={}
                for t,y in enumerate(years):
                    use=[]                                                  # outward from the site until five usable logs are found, however many others lie between
                    for k in order[i]:
                        if logs.year[k]>=y: continue
                        if not use and d[i,k]>far: break                    # the nearest usable one lies too far away
                        if k not in known: known[k]=held(logs,[k],thickness[i],change[i])[0]
                        if known[k] is not None: use.append(k)
                        if len(use)==LOGS_USED: break
                    if len(use)==LOGS_USED: holds[i,t]=np.mean([known[k] for k in use],0); e[i,t]=error
            if individual[i]:
                floor[i]=np.nan; since[i]=-1; close=[k for k in order[i] if d[i,k]<=far]
                read=lambda k,c:site_floor([(a,b,g) for a,b,_,_,g in logs.layers[k]],logs.rock[k]-c,curve[i]); usable=[k for k in close if np.isfinite(read(k,0.))] if need_year[i]>=0 else []      # a log that gives no floor is no log for this purpose, the site's own among them
                for y in sorted({int(logs.year[k]) for k in usable}):
                    use=[k for k in usable if logs.year[k]<=y][:LOGS_USED]
                    if use:
                        if d[i,use[0]]<=OWN_LOG: use=use[:1]                # layers of its own
                        # The year and the logs are those of the map as it stands; only the heights change with the rock.
                        f=np.array([read(k,change[i]) for k in use]); floor[i]=f.mean() if np.isfinite(f).all() else np.nan; since[i]=max(int(need_year[i]),y) if np.isfinite(floor[i]) else -1; break
        s=np.where(holds.sum(2)>0,sum(holds[:,:,k]*v for k,v in enumerate(VALUE)),np.nan); return dict(s_mean=s,s_error=e,holds=holds,floor=floor,since=since)
    m=hashlib.sha256()                                                      # what this function was made from, for the seal of src/scoring.py
    for x in (xy,logs.xy,logs.year,logs.rock,logs.shares,thickness,years,[np.nan if reach is None else reach,error,spread],shared,need_year,[] if curve is None else curve,individual): x=np.asarray(x,float); m.update(str(x.shape).encode()+x.tobytes())
    for a in logs.layers: m.update(repr([(float(t),float(b),float(k),np.asarray(v,float).tolist(),np.asarray(g,float).tolist()) for t,b,k,v,g in a]).encode())
    at.mark=m.hexdigest(); return at
