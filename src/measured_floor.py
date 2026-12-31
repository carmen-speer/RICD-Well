"""The measured floor H*, from drillers' reports, for each group of need. Pooled results only.

Design draft 27, ruling 2, and well_annex_groups_by_need.md. Sites are grouped by the acres a
well serves in its first years; each group has its own standard, at the same rate for each acre,
and its own floor, found on the same drillers' wells. A well is able if its reported yield
reaches the standard.
p(T) is the share of irrigation wells able at full saturated thickness T, fitted so that
it never falls as T rises. P is the share able in the quarter of wells with the greatest
thickness. H* is the smallest T with p(T) >= P/2.
  python src/measured_floor.py wwc5_wells_full.zip wwc5_lith_log.zip boundary.geojson network.csv
boundary.geojson: outline of the High Plains aquifer, longitude and latitude, with holes.
network.csv: columns id, longitude, latitude of the January network wells (no measurements).
Owners' names are never kept. No single well's figure or place is printed or written, and
a thickness band with fewer than 20 wells is reported as a count alone.
"""
from __future__ import annotations
import argparse, csv, hashlib, io, json, re, zipfile
from pathlib import Path
import numpy as np
from secondary_rules import share_interval

FULL_CIRCLE=590.          # gallons a minute: 0.25 inch a day on 125 acres
FULL_ACRES=125.
GROUPS={"up to 90 acres":60.,"90 to 180 acres":125.,"above 180 acres":250.}   # judged at these acres
LIMITS=(90.,180.)         # an area exactly on a limit belongs to the smaller group
FIRST_YEARS=5; KNOWN_YEARS=3
HEADLINE="full job, half of the plateau"
LINES={"one third":1/3,"half":1/2,"two thirds":2/3}
FIRST_PREDICTION_YEAR=1998
NETWORK_MILES=.5
RESAMPLES=2000; SEED=20261227
BAND=20; SMALLEST_CELL=20
LEAST_PLATEAU=.20; WIDEST_INTERVAL=20.
LEAST_TOWNS=30; NEAR_FEET=15.; LEAST_NEAR=20; LEAST_NEAR_TOWNS=10     # support: townships in all, and wells and townships near the floor
ROUNDS=10                 # each township is judged by a floor learned from the other nine tenths
JOIN_FEET=1.              # layers of a log meet if they lie within a foot of each other
MOST_WITHOUT_VALUE=.025   # above this share of resamples without a value, no 95% interval is named
LARGE_CASING=12.          # inches
ROCK=re.compile(r"\b(shale|bed ?rock|red ?beds?|chalk|lime ?stone|silt ?stone|soapstone|dakota|niobrara|pierre|permian|kiowa|graneros|carlile|greenhorn|cheyenne)\b",re.I)
LOOSE=re.compile(r"\b(sand|gravel|clay|silt|soil|loam|caliche|boulders?)\b",re.I)
DIRECTIONS=(('N','S','NORTH','SOUTH'),('E','W','EAST','WEST'))
csv.field_size_limit(10**9)

def number(x):
    try: v=float(x)
    except (TypeError,ValueError): return np.nan
    return v if np.isfinite(v) else np.nan

def year(text):
    found=re.findall(r"(?<!\d)(19\d\d|20\d\d)(?!\d)",text or "")
    if len(found)==1: return int(found[0])
    short=re.fullmatch(r"\s*\d{1,2}[-/][A-Za-z0-9]{1,3}[-/](\d\d)\s*",text or "")
    if short: y=int(short.group(1)); return (1900 if y>=60 else 2000)+y
    return None

def rows(path):
    with zipfile.ZipFile(path) as z:
        names=[n for n in z.namelist() if not n.endswith("/")]
        if len(names)!=1: raise SystemExit(f"{Path(path).name}: expected one table")
        with z.open(names[0]) as f:
            yield from csv.DictReader(io.TextIOWrapper(f,encoding="utf-8-sig",errors="replace",newline=""))

def rock_top(layers):
    """Top of the unbroken run of rock at the bottom of a log, or nan.

    nan also where the log cannot say: a gap of more than a foot just above the run (rock may start
    inside it), or a layer of something else that overlaps the run by more than a foot."""
    x={(t,b,bool(r)) for t,b,r in layers if b>t}
    if not x: return np.nan
    end=max(b for _,b,_ in x); top=end
    for t,b,_ in sorted((l for l in x if l[2]),key=lambda l:l[1],reverse=True):
        if b<top-JOIN_FEET: break
        top=min(top,t)
    if top==end or any(b>top+JOIN_FEET for _,b,r in x if not r): return np.nan
    above=max((b for t,b,r in x if t<top),default=0.)
    return top if above>=top-JOIN_FEET else np.nan

def once(layers,top,bottom):
    """Layers (from, to, values) cut to [top, bottom] so that no foot counts twice.

    The same layer listed twice counts once. Where layers with different values lie over each other the
    log contradicts itself: up to a foot in all is averaged, and beyond that the answer is None."""
    x={}
    for t,b,v in layers:
        t,b=max(t,top),min(b,bottom)
        if b>t: x[(t,b,tuple(np.atleast_1d(v)))]=np.atleast_1d(np.asarray(v,float))
    x=[(t,b,v) for (t,b,_),v in x.items()]; cut=sorted({e for t,b,_ in x for e in (t,b)}); out=[]; twice=0.
    for t,b in zip(cut[:-1],cut[1:]):
        v=[z for f,g,z in x if f<=t and g>=b]
        if v: out.append((t,b,np.mean(v,0))); twice+=(b-t)*(not all(np.array_equal(z,v[0]) for z in v))
    return out if twice<=JOIN_FEET else None

def inside(lon,lat,polygons):
    """Inside any polygon. Within one polygon the even-odd rule makes its holes count as outside;
    polygons that overlap each other never cancel."""
    out=np.zeros(len(lon),bool)
    for rings in polygons:
        hit=np.zeros(len(lon),bool)
        for ring in rings:
            x,y=ring[:,0],ring[:,1]; x2,y2=np.roll(x,-1),np.roll(y,-1)
            for i in np.flatnonzero(y!=y2):
                cross=(y[i]>lat)!=(y2[i]>lat)
                hit^=cross&(lon<(x2[i]-x[i])*(lat-y[i])/(y2[i]-y[i])+x[i])
        out|=hit
    return out

def read_boundary(path):
    data=json.loads(Path(path).read_text()); shapes=data["features"] if "features" in data else [dict(geometry=data)]
    polygons=[]
    for s in shapes:
        g=s["geometry"]
        for poly in ([g["coordinates"]] if g["type"]=="Polygon" else g["coordinates"]):
            polygons.append([np.array(r,float)[:,:2] for r in poly])
    if any((np.abs(r[:,0])>180).any() or (np.abs(r[:,1])>90).any() for p in polygons for r in p):
        raise SystemExit("boundary is not in longitude and latitude")
    return polygons

def near(lon,lat,nlon,nlat,miles):
    out=np.zeros(len(lon),bool)
    for a,b in zip(nlon,nlat):
        out|=np.hypot((lon-a)*np.cos(np.radians(b))*69.172,(lat-b)*69.0)<=miles
    return out

def town_name(r):
    """The township of a report, or None unless its four parts are all there and real: whole numbers, and directions that exist."""
    part=[(r[k] or "").strip().upper() for k in ("TOWNSHIP","TWN_DIR","RANGE","RANGE_DIR")]
    n,m=number(part[0]),number(part[2]); whole=lambda x:x>0 and x==round(x)
    return f"{n:g}|{part[1][0]}|{m:g}|{part[3][0]}" if whole(n) and whole(m) and part[1] in DIRECTIONS[0] and part[3] in DIRECTIONS[1] else None

def read_wells(wells,logs):
    """Irrigation wells with a level, a yield and a date before the first prediction year.

    STATUS names the kind of work a report describes. Reports of plugging are kept apart under `plugged`:
    the headline rests on wells constructed or reconstructed, and a run with the others is shown beside it.
    A well number with two reports that disagree, in the date of completion as in the rest, is left out, and so
    is a report without its township or its place."""
    keep={}; clash=set(); count=dict(irrigation=0,with_level_and_yield=0,completed_in_time=0,plugging_reports_with_figures=0,
        same_number_different_reports=0,without_a_township=0,without_a_place=0,rock_unclear_or_not_reached=0,full_thickness_known=0)
    for r in rows(wells):
        if not (r["WELL_USE"] or "").strip().upper().startswith("IRRIG"): continue
        plugged=(r["STATUS"] or "").strip().upper().startswith(("PLUG","3")); count["irrigation"]+=not plugged
        level,gpm=number(r["STATIC_DEPTH"]),number(r["EST_YIELD"])
        if not (level>0 and gpm>0): continue
        count["with_level_and_yield"]+=not plugged
        y=year(r["COMPLE_DATE"])
        if y is None or y>=FIRST_PREDICTION_YEAR: continue
        count["completed_in_time"]+=not plugged; count["plugging_reports_with_figures"]+=plugged
        i=(r["WELL_ID"] or "").strip(); new=(level,gpm,number(r["CASING_DIAM_1"]),number(r["NAD83_LONGITUDE"]),number(r["NAD83_LATITUDE"]),town_name(r),plugged,(r["COMPLE_DATE"] or "").strip())
        if not i or (i in keep and repr(keep[i])!=repr(new)): clash.add(i)
        keep[i]=new
    count["same_number_different_reports"]=len(clash)
    for i in clash: keep.pop(i,None)
    lost=[i for i,v in keep.items() if v[5] is None]; count["without_a_township"]=len(lost)
    for i in lost: del keep[i]
    lost=[i for i,v in keep.items() if not (np.isfinite(v[3:5]).all() and abs(v[3])<=180 and abs(v[4])<=90)]; count["without_a_place"]=len(lost)
    for i in lost: del keep[i]
    layers={}; loose={}
    for r in rows(logs):
        i=r["WELL_ID"].strip()
        if i in keep:
            t,b=number(r["TOP"]),number(r["BOTTOM"]); text=r["LOG"] or ""
            if np.isfinite(t) and np.isfinite(b):
                rock=bool(ROCK.search(text)); layers.setdefault(i,[]).append((t,b,rock))
                if rock and LOOSE.search(text): loose.setdefault(i,[]).append(b)
    out=[]
    for i,(level,gpm,casing,lon,lat,town,plugged,_) in keep.items():
        top=rock_top(layers.get(i,[])); thick=top-level
        if not np.isfinite(top): count["rock_unclear_or_not_reached"]+=not plugged
        if thick>0: out.append((thick,gpm,casing,lon,lat,town,plugged,any(b>top for b in loose.get(i,[]))))
    count["full_thickness_known"]=sum(not x[6] for x in out)
    cols=list(zip(*out)) if out else [()]*8
    return dict(T=np.array(cols[0],float),gpm=np.array(cols[1],float),casing=np.array(cols[2],float),
                lon=np.array(cols[3],float),lat=np.array(cols[4],float),town=np.array(cols[5],dtype=object),
                plugged=np.array(cols[6],bool),mixed=np.array(cols[7],bool)),count

def standard(acres):
    """Gallons a minute for the full job on so many acres."""
    return FULL_CIRCLE*acres/FULL_ACRES

def need_group(acres):
    """0, 1 or 2 in the order of GROUPS; -1 where the need is unknown or no real figure."""
    a=np.asarray(acres,float); good=np.isfinite(a)&(a>0)
    return np.where(good,np.searchsorted(LIMITS,np.where(good,a,0),side="left"),-1)

def first_need(acres,wells=1.):
    """Acres each well serves, fixed from a site's first years, and the year from which that is known.

    acres, wells: sites by years, the first column being 1990; nan where not known. The first five
    calendar years run from the first with any entry of area, zero included. Of these, the first three
    years with some land watered and a known whole number of wells are used, and the largest counts.
    The need is fixed at the end of the third such year, or of the fifth calendar year, whichever comes
    first. Returns (need, column of the year that fixes it); nan and -1 where it is not fixed yet or
    cannot be. No forecast made before the end of that year may use the need."""
    a=np.asarray(acres,float); w=np.broadcast_to(np.asarray(wells,float),a.shape)
    a=np.where(np.isfinite(a)&(a>=0),a,np.nan); w=np.where(np.isfinite(w)&(w>=1)&(w==np.round(w)),w,np.nan); x=a/w
    need=np.full(len(a),np.nan); fixed=np.full(len(a),-1)
    for i in range(len(a)):
        seen=np.flatnonzero(np.isfinite(a[i]))
        if not len(seen): continue
        last=seen[0]+FIRST_YEARS-1; use=[t for t in range(seen[0],min(last+1,a.shape[1])) if x[i,t]>0][:KNOWN_YEARS]
        end=use[-1] if len(use)==KNOWN_YEARS else last
        if use and end<a.shape[1]: need[i]=x[i,use].max(); fixed[i]=end
    return need,fixed

def rising(share,weight):
    """Weighted isotonic regression by pooling neighbours that fall."""
    v=[]; w=[]; n=[]
    for s,k in zip(share,weight):
        v.append(s); w.append(k); n.append(1)
        while len(v)>1 and v[-2]>=v[-1]:
            t=w[-2]+w[-1]; v[-2]=(v[-2]*w[-2]+v[-1]*w[-1])/t; w[-2]=t; n[-2]+=n[-1]; v.pop(); w.pop(); n.pop()
    return np.repeat(v,n)

def thickest_quarter(T,weight):
    """The thickness from which the quarter with the greatest thickness begins: an observed one, whole ties kept together."""
    levels,at=np.unique(T,return_inverse=True); n=np.bincount(at,weight); above=np.cumsum(n[::-1])[::-1]; return levels[np.flatnonzero(above>=n.sum()/4)[-1]]

def floor(T,able,weight,line=1/2):
    """H*, the plateau P, and whether p(T) starts below the line."""
    use=weight>0; T,able,weight=T[use],able[use],weight[use]
    order=np.argsort(T,kind="stable"); T,able,weight=T[order],able[order],weight[order]
    levels,at=np.unique(T,return_inverse=True)
    n=np.bincount(at,weight); s=np.bincount(at,weight*able)/n
    top=levels>=thickest_quarter(T,weight); P=(n*s)[top].sum()/n[top].sum()
    p=rising(s,n); reach=np.flatnonzero(p>=line*P-1e-12)
    return float(levels[reach[0]]),float(P),bool(p[0]<line*P-1e-12)

FALL_TAIL=.025
def the_fall(T,able,at,line=1/2,seed=(0,)):
    """Is the fall real? Every township is judged by a floor learned from the townships of the other rounds.

    A floor chosen on the same wells picks out whatever happened to be weak, and then confirms itself. Here
    the wells below the floor, and those of the quarter with the greatest thickness, are named by the other
    rounds. Shown if the highest plausible share able below lies under the line taken from the lowest
    plausible plateau, and the wells below come from enough townships: four townships with small pumps
    are four chances, however many wells they hold. Each end is drawn at 2.5%, wider than for the shares of H2 and H4
    (1.25%): a false floor needs both shares to err at once, and none came up in any world tried, uneven townships
    included, while the wider interval would lose true floors (src/protocol_trials/floor_selection.py).
    Returns (shown, wells below, townships below)."""
    names=int(at.max())+1; part=(np.random.default_rng([SEED,*seed,1]).permutation(names)%ROUNDS)[at]; one=np.ones(len(T))
    under=np.zeros(len(T),bool); thick=under.copy()
    for f in range(ROUNDS):
        out=part==f; rest=~out
        if not out.any() or not rest.any(): continue
        under[out]=T[out]<floor(T[rest],able[rest],one[rest],line)[0]; thick[out]=T[out]>=thickest_quarter(T[rest],one[rest])
    towns=len(np.unique(at[under])); shown=False
    if under.sum()>=LEAST_NEAR and towns>=LEAST_NEAR_TOWNS and thick.any():
        shown=bool(share_interval(able[under],at[under],FALL_TAIL)[2]<line*share_interval(able[thick],at[thick],FALL_TAIL)[1])
    return shown,int(under.sum()),towns

def fit(d,gpm,resamples=RESAMPLES,line=1/2):
    if len(d["T"])<LEAST_NEAR: return dict(standard_gpm=round(gpm,1),floor_feet=None,interval_feet=None,wells=len(d["T"]),supported=False,reasons_not_supported=["too few wells"])
    able=(d["gpm"]>=gpm).astype(float); one=np.ones(len(able))
    H,P,falls=floor(d["T"],able,one,line)
    towns,at=np.unique(d["town"].astype(str),return_inverse=True)
    r=np.random.default_rng([SEED,int(gpm),round(line*1000)]); draws=[]
    for k in r.multinomial(len(towns),np.full(len(towns),1/len(towns)),size=resamples): draws.append(floor(d["T"],able,k[at].astype(float),line)[0])
    lo,hi=np.percentile(draws,[2.5,97.5])
    shown,below,below_towns=the_fall(d["T"],able,at,line,(int(gpm),round(line*1000)))
    near=np.abs(d["T"]-H)<=NEAR_FEET; near_towns=len(np.unique(at[near]))
    stops=[w for w,bad in ((f"wells from fewer than {LEAST_TOWNS} townships",len(towns)<LEAST_TOWNS),
                           (f"fewer than {LEAST_NEAR} wells in {LEAST_NEAR_TOWNS} townships near the floor",near.sum()<LEAST_NEAR or near_towns<LEAST_NEAR_TOWNS),
                           ("share able over thick aquifer is below 0.20",P<LEAST_PLATEAU),("share able never falls below the line",not falls),("townships judged by a floor learned elsewhere do not show the fall",falls and not shown),
                           ("95% interval is wider than 20 feet",hi-lo>WIDEST_INTERVAL)) if bad]
    # Whole feet: the exact floor is one well's thickness, and no single figure is shown.
    return dict(standard_gpm=round(gpm,1),floor_feet=round(H),interval_feet=[round(lo),round(hi)],share_able_over_thick_aquifer=round(P,3),
                wells=len(able),able=int(able.sum()),townships=len(towns),wells_near_the_floor=int(near.sum()),townships_near_the_floor=near_towns,
                wells_below_by_other_rounds=below,townships_below_by_other_rounds=below_towns,supported=not stops,reasons_not_supported=stops)

def scoring_floors(d,resamples=RESAMPLES):
    """Exact floors for the scoring script, in memory only: the figure of each group, or None if not supported."""
    out={}
    for g,a in GROUPS.items():
        good=fit(d,standard(a),resamples)["supported"]; out[g]=floor(d["T"],(d["gpm"]>=standard(a)).astype(float),np.ones(len(d["T"])))[0] if good else None
    return out

def scaled_floor(small,middle):
    """The floor for 250 acres on the curve F = c * acres^b through the floors for 60 and 125."""
    a,m,l=GROUPS.values()
    if not 0<small<middle: return float("nan")
    return middle*(l/m)**(np.log(middle/small)/np.log(m/a))

def calculated_floor(d,resamples=RESAMPLES):
    """For the run beside the main result when the largest group's own floor is not supported
    (ruled December 29). Each resample of townships gives both floors, and so one calculated floor."""
    able=[(d["gpm"]>=standard(a)).astype(float) for a in list(GROUPS.values())[:2]]
    value=lambda w:scaled_floor(*(floor(d["T"],x,w)[0] for x in able)); towns,at=np.unique(d["town"].astype(str),return_inverse=True)
    unable=[g for g,a in list(GROUPS.items())[:2] if not fit(d,standard(a),resamples)["supported"]]
    if unable: return dict(floor_feet=None,reason="no supported floor for the group "+" and ".join(unable))
    H=value(np.ones(len(at))); r=np.random.default_rng([SEED,250]); draws=np.array([value(k[at].astype(float)) for k in r.multinomial(len(towns),np.full(len(towns),1/len(towns)),size=resamples)])
    if not np.isfinite(H): return dict(floor_feet=None,reason="the floor for 60 acres is not below that for 125")
    lost=float(np.isnan(draws).mean()); lo,hi=np.nanpercentile(draws,[2.5,97.5]) if lost<1 else (np.nan,np.nan); named=lost<=MOST_WITHOUT_VALUE
    return dict(what_the_interval_covers="the chance in the sample alone, on the curve assumed; not how far the true floor may lie from that curve",floor_feet=round(H),interval_feet=[round(lo),round(hi)] if named else None,resamples_without_a_value=round(lost,3))

def bands(d,gpm):
    out=[]
    for a in range(0,int(d["T"].max())+1,BAND):
        m=(d["T"]>=a)&(d["T"]<a+BAND); n=int(m.sum())
        if not n: continue
        c=m&(d["casing"]>0); small=n<SMALLEST_CELL
        out.append(dict(thickness_feet=f"{a} to {a+BAND}",wells=n,share_able=None if small else round(float((d["gpm"][m]>=gpm).mean()),3),
            wells_with_casing=int(c.sum()),share_large_casing=None if c.sum()<SMALLEST_CELL else round(float((d["casing"][c]>=LARGE_CASING).mean()),3)))
    return out

def analyse(wells,logs,boundary,network,resamples=RESAMPLES):
    d,count=read_wells(wells,logs)
    here=inside(d["lon"],d["lat"],read_boundary(boundary))
    count["inside_the_aquifer"]=int((here&~d["plugged"]).sum())
    net=[(number(r["longitude"]),number(r["latitude"])) for r in csv.DictReader(open(network,newline="",encoding="utf-8-sig"))]
    if not net or not np.isfinite(net).all(): raise SystemExit("network list is empty or has a missing coordinate")
    here&=~near(d["lon"],d["lat"],*zip(*net),NETWORK_MILES)
    every={k:v[here] for k,v in d.items()}; main=~every["plugged"]; d={k:v[main] for k,v in every.items()}
    count["and_away_from_network_wells"]=int(main.sum())
    if main.sum()<200: raise SystemExit(f"too few wells: {count}")
    results={group:{f"{name} job, {line} of the plateau":fit(d,share*standard(a),resamples,LINES[line])
             for name,share in (("full",1.),("half",.5)) for line in LINES} for group,a in GROUPS.items()}
    floors={g:dict(acres=GROUPS[g],**r[HEADLINE]) for g,r in results.items()}
    beside={}
    for name,x in (("with plugging reports",every),("without rock named together with loose material",{k:v[~d["mixed"]] for k,v in d.items()})):
        beside[name]=dict(wells=len(x["T"]),floors={g:fit(x,standard(a),resamples) for g,a in GROUPS.items()} if len(x["T"])>=200 else None)
    # What the field STATUS means is not settled. If the reading decides which groups have a floor, the choice returns.
    other=beside["with plugging reports"]["floors"]; changed=[g for g in GROUPS if other and other[g]["supported"]!=floors[g]["supported"]]
    return dict(reading_of_status_decides_for=changed,beside_the_result=beside,headline=HEADLINE,floors=floors,groups_without_a_supported_floor=[g for g,f in floors.items() if not f["supported"]],calculated_for_the_largest_group=calculated_floor(d,resamples),first_prediction_year=FIRST_PREDICTION_YEAR,network_miles=NETWORK_MILES,
        counts=count,results=results,bands={g:bands(d,standard(a)) for g,a in GROUPS.items()},
        files={Path(f).name:hashlib.sha256(Path(f).read_bytes()).hexdigest() for f in (wells,logs,boundary,network)})

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for a in ("wells","logs","boundary","network"): p.add_argument(a)
    p.add_argument("--out",default=str(Path(__file__).resolve().parents[1]/"data/drillers_reports"))
    a=p.parse_args(); text=json.dumps(analyse(a.wells,a.logs,a.boundary,a.network),indent=1)
    Path(a.out).mkdir(parents=True,exist_ok=True); (Path(a.out)/"measured_floor.json").write_text(text+"\n"); print(text)

if __name__=="__main__": main()
