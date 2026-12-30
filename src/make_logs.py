"""Drillers' files turned into logs.csv, the table that src/calibration.py reads.

  python src/make_logs.py wwc5_wells_full.zip wwc5_lith_log.zip interpreted_logs.zip boundary.geojson OUT_FOLDER

One line for each log inside the aquifer: place, township, year drilled, specific yield, height of the rock.
  specific yield  The Geological Survey's sorting of each layer into materials, each material given its published
                  value (data/specific_yield_by_material.csv), averaged over the soaked depth: from the water level
                  the driller met down to the rock, or to the bottom of the log where it names no rock. Ground without
                  a value is filled in the proportions of the known ground. Under 80% known, or under 10 soaked feet: none.
  rock height     Height of the ground less the depth to the unbroken run of rock at the bottom of the driller's log.
                  A log that does not end in rock has none.
  map_elevation   Left empty until the bedrock map's own layout is known.
Every year is kept; calibration.py itself drops logs drilled from 1998 on. Owners' names are never read into the
table. The table holds single wells, so it is refused a place inside the repository; only counts are printed.
"""
from __future__ import annotations
import argparse, csv, json
from pathlib import Path
import numpy as np
from measured_floor import ROCK, inside, number, once, read_boundary, rock_top, rows, town_name, year

HOME=Path(__file__).resolve().parents[1]; LEAST_COVER=.80; LEAST_SOAKED=10.; FEET=3.280839895
COLUMNS=("log","longitude","latitude","town","year","specific_yield","rock_elevation","map_elevation")

def materials():
    with open(HOME/"data/specific_yield_by_material.csv",newline="") as f: return {r["code"].strip():number(r["specific_yield_percent"])/100 for r in csv.DictReader(f)}

def layer(codes,parts,value):
    """Known share of one layer, and the sum of share times specific yield over it."""
    c=[x.strip() for x in (codes or "").split(",")]; p=[number(x) for x in (parts or "").split(",")]
    if len(c)!=len(p) or not np.isfinite(p).all() or min(p)<0 or sum(p)<=0: return 0.,0.
    v=np.array([value.get(x,np.nan) for x in c]); w=np.array(p)/max(sum(p),100.); k=np.isfinite(v)
    return float(w[k].sum()),float((w[k]*v[k]).sum())

def soaked_yield(layers,level,bottom):
    """Specific yield averaged from the water level to the bottom, and the share of that depth with a value."""
    deep=bottom-level
    if not deep>=LEAST_SOAKED: return np.nan,0.
    clean=once([(t,b,(k,s)) for t,b,k,s in layers],level,bottom)
    if clean is None: return np.nan,0.                      # the log contradicts itself
    known=total=0.
    for t,b,(k,s) in clean: known+=(b-t)*k; total+=(b-t)*s
    return (total/known if known>=LEAST_COVER*deep else np.nan),known/deep

def convert(wells,logs,interpreted,boundary,out):
    out=Path(out).resolve()
    if out==HOME or HOME in out.parents: raise SystemExit("the table holds single wells and may not be written inside the repository")
    keep={}; clash=set(); n=dict(reports=0,with_place_and_year=0,same_number_different_reports=0,without_a_township=0)
    for r in rows(wells):
        n["reports"]+=1; lon,lat,y=number(r["NAD83_LONGITUDE"]),number(r["NAD83_LATITUDE"]),year(r["COMPLE_DATE"])
        if np.isfinite([lon,lat]).all() and y:
            i=r["WELL_ID"].strip(); new=[lon,lat,town_name(r),y,number(r["STATIC_DEPTH"])]
            if i in keep and repr(keep[i])!=repr(new): clash.add(i)
            keep[i]=new
    # Two reports that disagree under one number are left out, and so are logs without a township.
    n["same_number_different_reports"]=len(clash)
    for i in clash: del keep[i]
    lost=[i for i,v in keep.items() if v[2] is None]; n["without_a_township"]=len(lost)
    for i in lost: del keep[i]
    n["with_place_and_year"]=len(keep); ids=list(keep); hit=inside(np.array([keep[i][0] for i in ids]),np.array([keep[i][1] for i in ids]),read_boundary(boundary)) if ids else []
    keep={i:keep[i] for i,h in zip(ids,hit) if h}; n["inside_the_aquifer"]=len(keep)
    drill={}
    for r in rows(logs):
        i=r["WELL_ID"].strip(); t,b=number(r["TOP"]),number(r["BOTTOM"])
        if i in keep and b>t: drill.setdefault(i,[]).append((t,b,bool(ROCK.search(r["LOG"] or ""))))
    value=materials(); sort={}; ground={}
    for r in rows(interpreted):
        i=r["WELL_ID"].strip()
        if i not in keep: continue
        t,b=number(r["TOP_DEPTH"]),number(r["BOTTOM_DEPTH"])
        if b>t: sort.setdefault(i,[]).append((t,b,*layer(r["LITHOLOGY_CODES"],r["LITHOLOGY_PERCENTAGES"],value)))
        z=number(r["NED_ELEV"])
        if z>0: ground[i]=z
    # The files do not say the unit. The middle height of the ground over the aquifer is far above 1,300 feet and far below 1,300 metres.
    middle=float(np.median(list(ground.values()))) if ground else np.nan; metres=middle<1300; scale=FEET if metres else 1.
    lines=[]; cover=[]; n.update(with_sorted_layers=len(sort),with_water_level=0,with_specific_yield=0,reaching_rock=0,with_rock_height=0)
    for i,(lon,lat,town,y,level) in keep.items():
        rock=rock_top(drill.get(i,[])); s=np.nan; wet=level>0; n["with_water_level"]+=bool(wet); n["reaching_rock"]+=bool(np.isfinite(rock))
        if i in sort and wet:
            s,c=soaked_yield(sort[i],level,rock if np.isfinite(rock) else max(b for _,b,_,_ in sort[i])); cover.append(c)
        h=ground[i]*scale-rock if i in ground and np.isfinite(rock) else np.nan; n["with_specific_yield"]+=bool(np.isfinite(s)); n["with_rock_height"]+=bool(np.isfinite(h))
        if np.isfinite(s) or np.isfinite(h): lines.append((i,lon,lat,town,y,round(s,5) if np.isfinite(s) else "",round(h,2) if np.isfinite(h) else "",""))
    n["written"]=len(lines); n["written_and_drilled_before_1998"]=sum(x[4]<1998 for x in lines); n["elevation_read_as"]="metres" if metres else "feet"
    out.mkdir(parents=True,exist_ok=True)
    with open(out/"logs.csv","w",newline="") as f: w=csv.writer(f); w.writerow(COLUMNS); w.writerows(lines)
    return n

def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ("wells","logs","interpreted","boundary","out"): p.add_argument(a)
    a=p.parse_args(); print(json.dumps(convert(a.wells,a.logs,a.interpreted,a.boundary,a.out),indent=1))
if __name__=="__main__": main()
