"""The measured floor H*, from drillers' reports, for each group of need. Pooled results only.

Design draft 25, ruling 2, and well_annex_groups_by_need.md. Sites are grouped by the acres a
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
LARGE_CASING=12.          # inches
ROCK=re.compile(r"\b(shale|bed ?rock|red ?beds?|chalk|lime ?stone|silt ?stone|soapstone|dakota|niobrara|pierre|permian|kiowa|graneros|carlile|greenhorn|cheyenne)\b",re.I)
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
    """Top of the unbroken run of rock at the bottom of a log, or nan."""
    top=np.nan
    for t,b,rock in sorted(layers,key=lambda x:(x[1],x[0]),reverse=True):
        if not rock: break
        top=t
    return top

def inside(lon,lat,rings):
    """Even-odd rule over every ring, so holes count as outside."""
    hit=np.zeros(len(lon),bool)
    for ring in rings:
        x,y=ring[:,0],ring[:,1]; x2,y2=np.roll(x,-1),np.roll(y,-1)
        for i in np.flatnonzero(y!=y2):
            cross=(y[i]>lat)!=(y2[i]>lat)
            hit^=cross&(lon<(x2[i]-x[i])*(lat-y[i])/(y2[i]-y[i])+x[i])
    return hit

def read_boundary(path):
    data=json.loads(Path(path).read_text()); shapes=data["features"] if "features" in data else [dict(geometry=data)]
    rings=[]
    for s in shapes:
        g=s["geometry"]
        for poly in ([g["coordinates"]] if g["type"]=="Polygon" else g["coordinates"]):
            rings+=[np.array(r,float)[:,:2] for r in poly]
    if any((np.abs(r[:,0])>180).any() or (np.abs(r[:,1])>90).any() for r in rings):
        raise SystemExit("boundary is not in longitude and latitude")
    return rings

def near(lon,lat,nlon,nlat,miles):
    out=np.zeros(len(lon),bool)
    for a,b in zip(nlon,nlat):
        out|=np.hypot((lon-a)*np.cos(np.radians(b))*69.172,(lat-b)*69.0)<=miles
    return out

def read_wells(wells,logs):
    """Irrigation wells with a level, a yield and a date before the first prediction year."""
    keep={}; count=dict(irrigation=0,with_level_and_yield=0,completed_in_time=0,full_thickness_known=0)
    for r in rows(wells):
        if not (r["WELL_USE"] or "").strip().upper().startswith("IRRIG") or (r["STATUS"] or "").strip().upper().startswith("PLUG"): continue
        count["irrigation"]+=1
        level,gpm=number(r["STATIC_DEPTH"]),number(r["EST_YIELD"])
        if not (level>0 and gpm>0): continue
        count["with_level_and_yield"]+=1
        y=year(r["COMPLE_DATE"])
        if y is None or y>=FIRST_PREDICTION_YEAR: continue
        count["completed_in_time"]+=1
        keep[r["WELL_ID"].strip()]=(level,gpm,number(r["CASING_DIAM_1"]),number(r["NAD83_LONGITUDE"]),number(r["NAD83_LATITUDE"]),
            "|".join((r[k] or "").strip() for k in ("TOWNSHIP","TWN_DIR","RANGE","RANGE_DIR")))
    layers={}
    for r in rows(logs):
        i=r["WELL_ID"].strip()
        if i in keep:
            t,b=number(r["TOP"]),number(r["BOTTOM"])
            if np.isfinite(t) and np.isfinite(b): layers.setdefault(i,[]).append((t,b,bool(ROCK.search(r["LOG"] or ""))))
    out=[]
    for i,(level,gpm,casing,lon,lat,town) in keep.items():
        thick=rock_top(layers.get(i,[]))-level
        if thick>0: out.append((thick,gpm,casing,lon,lat,town))
    count["full_thickness_known"]=len(out)
    cols=list(zip(*out)) if out else [()]*6
    return dict(T=np.array(cols[0],float),gpm=np.array(cols[1],float),casing=np.array(cols[2],float),
                lon=np.array(cols[3],float),lat=np.array(cols[4],float),town=np.array(cols[5],dtype=object)),count

def standard(acres):
    """Gallons a minute for the full job on so many acres."""
    return FULL_CIRCLE*acres/FULL_ACRES

def need_group(acres):
    """0, 1 or 2 in the order of GROUPS; -1 where the need is unknown."""
    a=np.asarray(acres,float); return np.where(a>0,np.searchsorted(LIMITS,np.nan_to_num(a),side="left"),-1)

def first_need(acres,wells=1.):
    """Acres each well serves, fixed from a site's first years and never read again.

    acres, wells: sites by years, the first column being 1990; nan where not known.
    The first five years run from the first with any entry. Of these, the first three with some
    land watered are used, and the largest counts. A year that watered nothing shows no need.
    """
    a=np.asarray(acres,float); a=a/np.broadcast_to(np.asarray(wells,float),a.shape); out=np.full(len(a),np.nan)
    for i,x in enumerate(a):
        seen=np.flatnonzero(np.isfinite(x))
        if len(seen):
            y=x[seen[0]:seen[0]+FIRST_YEARS]; y=y[np.isfinite(y)&(y>0)][:KNOWN_YEARS]
            if len(y): out[i]=y.max()
    return out

def rising(share,weight):
    """Weighted isotonic regression by pooling neighbours that fall."""
    v=[]; w=[]; n=[]
    for s,k in zip(share,weight):
        v.append(s); w.append(k); n.append(1)
        while len(v)>1 and v[-2]>=v[-1]:
            t=w[-2]+w[-1]; v[-2]=(v[-2]*w[-2]+v[-1]*w[-1])/t; w[-2]=t; n[-2]+=n[-1]; v.pop(); w.pop(); n.pop()
    return np.repeat(v,n)

def floor(T,able,weight,line=1/2):
    """H*, the plateau P, and whether p(T) starts below the line."""
    use=weight>0; T,able,weight=T[use],able[use],weight[use]
    order=np.argsort(T,kind="stable"); T,able,weight=T[order],able[order],weight[order]
    levels,at=np.unique(T,return_inverse=True)
    n=np.bincount(at,weight); s=np.bincount(at,weight*able)/n
    # The quarter with the greatest thickness: whole ties are kept together.
    above=np.cumsum(n[::-1])[::-1]; cut=levels[np.flatnonzero(above>=n.sum()/4)[-1]]
    top=levels>=cut; P=(n*s)[top].sum()/n[top].sum()
    p=rising(s,n); reach=np.flatnonzero(p>=line*P-1e-12)
    return float(levels[reach[0]]),float(P),bool(p[0]<line*P-1e-12)

def fit(d,gpm,resamples=RESAMPLES,line=1/2):
    able=(d["gpm"]>=gpm).astype(float); one=np.ones(len(able))
    H,P,falls=floor(d["T"],able,one,line)
    towns,at=np.unique(d["town"].astype(str),return_inverse=True)
    r=np.random.default_rng([SEED,int(gpm),round(line*1000)]); draws=[]
    for k in r.multinomial(len(towns),np.full(len(towns),1/len(towns)),size=resamples): draws.append(floor(d["T"],able,k[at].astype(float),line)[0])
    lo,hi=np.percentile(draws,[2.5,97.5])
    stops=[w for w,bad in (("share able over thick aquifer is below 0.20",P<LEAST_PLATEAU),("share able never falls below the line",not falls),
                           ("95% interval is wider than 20 feet",hi-lo>WIDEST_INTERVAL)) if bad]
    # Whole feet: the exact floor is one well's thickness, and no single figure is shown.
    return dict(standard_gpm=round(gpm,1),floor_feet=round(H),interval_feet=[round(lo),round(hi)],share_able_over_thick_aquifer=round(P,3),
                wells=len(able),able=int(able.sum()),townships=len(towns),supported=not stops,reasons_not_supported=stops)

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
    H=value(np.ones(len(at))); r=np.random.default_rng([SEED,250]); draws=np.array([value(k[at].astype(float)) for k in r.multinomial(len(towns),np.full(len(towns),1/len(towns)),size=resamples)])
    if not np.isfinite(H): return dict(floor_feet=None,reason="the floor for 60 acres is not below that for 125")
    lo,hi=np.nanpercentile(draws,[2.5,97.5]); return dict(floor_feet=round(H),interval_feet=[round(lo),round(hi)],resamples_without_a_value=round(float(np.isnan(draws).mean()),3))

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
    count["inside_the_aquifer"]=int(here.sum())
    net=[(number(r["longitude"]),number(r["latitude"])) for r in csv.DictReader(open(network,newline="",encoding="utf-8-sig"))]
    if not net or not np.isfinite(net).all(): raise SystemExit("network list is empty or has a missing coordinate")
    here&=~near(d["lon"],d["lat"],*zip(*net),NETWORK_MILES)
    count["and_away_from_network_wells"]=int(here.sum())
    d={k:v[here] for k,v in d.items()}
    if here.sum()<200: raise SystemExit(f"too few wells: {count}")
    results={group:{f"{name} job, {line} of the plateau":fit(d,share*standard(a),resamples,LINES[line])
             for name,share in (("full",1.),("half",.5)) for line in LINES} for group,a in GROUPS.items()}
    floors={g:dict(acres=GROUPS[g],**r[HEADLINE]) for g,r in results.items()}
    return dict(headline=HEADLINE,floors=floors,groups_without_a_supported_floor=[g for g,f in floors.items() if not f["supported"]],calculated_for_the_largest_group=calculated_floor(d,resamples),first_prediction_year=FIRST_PREDICTION_YEAR,network_miles=NETWORK_MILES,
        counts=count,results=results,bands={g:bands(d,standard(a)) for g,a in GROUPS.items()},
        files={Path(f).name:hashlib.sha256(Path(f).read_bytes()).hexdigest() for f in (wells,logs,boundary,network)})

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for a in ("wells","logs","boundary","network"): p.add_argument(a)
    p.add_argument("--out",default=str(Path(__file__).resolve().parents[1]/"data/drillers_reports"))
    a=p.parse_args(); text=json.dumps(analyse(a.wells,a.logs,a.boundary,a.network),indent=1)
    Path(a.out).mkdir(parents=True,exist_ok=True); (Path(a.out)/"measured_floor.json").write_text(text+"\n"); print(text)

if __name__=="__main__": main()
