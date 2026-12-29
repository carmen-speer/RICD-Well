"""Checks of make_logs.py on made-up drillers' files with the real column names. Run: python src/make_logs_checks.py"""
import csv,io,json,tempfile,zipfile
from pathlib import Path
import numpy as np
import calibration,make_logs as m
LAYOUT={t["table"]:t["columns"] for f in json.loads((m.HOME/"data/drillers_reports/file_layout.json").read_text()) for t in f["tables"]}
NAMES=dict(wells=("wwc5_wells_full.zip","wwc5_wells_full.txt"),logs=("wwc5_lith_log.zip","wwc5_lith_log.txt"),interpreted=("interpreted_logs.zip","interpreted_logs.csv"))
def save(folder,which,lines):
    z,t=NAMES[which]; text=io.StringIO(); w=csv.DictWriter(text,LAYOUT[t],restval="",lineterminator="\r\n"); w.writeheader(); w.writerows(lines)
    with zipfile.ZipFile(Path(folder)/z,"w",zipfile.ZIP_DEFLATED) as f: f.writestr(t,text.getvalue())
def well(i,lon=-101.,lat=38.,level=50,date="12-MAY-1985",town=(20,30)): return dict(WELL_ID=i,OWNER="JANE Q. FARMER",NAD83_LONGITUDE=lon,NAD83_LATITUDE=lat,STATIC_DEPTH=level,COMPLE_DATE=date,TOWNSHIP=town[0],TWN_DIR="S",RANGE=town[1],RANGE_DIR="W",WELL_USE="Irrigation",STATUS="CONSTRUCTED")
def drilled(i,*L): return [dict(WELL_ID=i,TOP=t,BOTTOM=b,LOG=x) for t,b,x in L]
def sorted_(i,ned,*L): return [dict(WELL_ID=i,TOP_DEPTH=t,BOTTOM_DEPTH=b,LITHOLOGY_CODES=c,LITHOLOGY_PERCENTAGES=p,NED_ELEV=ned) for t,b,c,p in L]
def run(folder,W,D,S,box=(-102,37,-99,39)):
    save(folder,"wells",W); save(folder,"logs",D); save(folder,"interpreted",S); a,b,c,d=box; (Path(folder)/"b.geojson").write_text(json.dumps(dict(type="Polygon",coordinates=[[[a,b],[c,b],[c,d],[a,d],[a,b]]])))
    out=Path(folder)/"out"; n=m.convert(*(Path(folder)/NAMES[k][0] for k in ("wells","logs","interpreted")),Path(folder)/"b.geojson",out); return n,{r["log"]:r for r in csv.DictReader(open(out/"logs.csv"))},(out/"logs.csv").read_text()
done=0
def ok(c,t):
    global done
    if not c: raise AssertionError(t)
    done+=1; print("ok",t)
if __name__=="__main__":
    with tempfile.TemporaryDirectory() as F:
        W=[well("A"),well("B"),well("C",level=""),well("D"),well("E",lon=-98.5),well("F",date="unknown"),well("G",date="03-JUN-2004"),well("H",level=195)]
        base=((0,50,"clay"),(50,100,"fine sand"),(100,200,"sand and gravel"),(200,220,"gray shale"))
        D=drilled("A",*base)+drilled("B",*base[:3])+drilled("C",*base)+drilled("D",(0,60,"sand"),(60,70,"shale"),(70,200,"sand"))+drilled("E",*base)+drilled("F",*base)+drilled("G",*base)+drilled("H",*base)
        good=((0,50,"c","100"),(50,100,"fsnd","100"),(100,200,"sdg","100"),(200,220,"sh","100"))
        S=sorted_("A",3000,*good)+sorted_("B",3000,*good[:3])+sorted_("C",3000,*good)+sorted_("D",3000,(0,60,"fsnd","100"),(60,70,"sh","100"),(70,130,"fsnd,c","75,25"),(130,200,"u","100"))+sorted_("E",3000,*good)+sorted_("F",3000,*good)+sorted_("G",3000,(0,120,"fsnd","100"),(120,135,"u","100"),(135,200,"sdg","100"),(200,220,"sh","100"))+sorted_("H",3000,*good)
        n,r,text=run(F,W,D,S); s=lambda i:float(r[i]["specific_yield"])
        ok(abs(s("A")-(50*.21+100*.25)/150)<1e-5 and float(r["A"]["rock_elevation"])==2800,"by hand: 50 feet of fine sand and 100 of sand and gravel under water give 23.7%, with rock at 2,800 feet")
        ok(r["B"]["rock_elevation"]=="" and abs(s("B")-s("A"))<1e-9,"a log that does not end in rock gives a yield and no rock height")
        ok(r["C"]["specific_yield"]=="" and r["C"]["rock_elevation"]=="2800.0","without a water level: a rock height and no yield")
        ok("D" not in r,"shale in the middle of a log is no bedrock, and ground 53% unknown gives no yield")
        ok("E" not in r and "F" not in r,"outside the aquifer, or without a year: left out")
        ok(abs(s("G")-(70*.21+65*.25)/135)<1e-5 and r["G"]["year"]=="2004","15 feet unknown in 150 are filled in the proportions of the known; every year is kept")
        ok(r["H"]["specific_yield"]=="","5 soaked feet are too few")
        ok(abs(m.layer("fsnd,c","75,25",m.materials())[1]-(.75*.21+.25*.02))<1e-12 and m.layer("fsnd,c","100",m.materials())==(0.,0.) and m.layer("fsnd","60",m.materials())[0]==.6,"mixed layers by share; codes and shares that do not match count as unknown")
        ok("FARMER" not in text and "FARMER" not in json.dumps(n) and n["inside_the_aquifer"]==6 and n["with_place_and_year"]==7,"owners' names appear nowhere, and the counts are right")
        _,q,_=run(F,W,D,[dict(x,NED_ELEV=round(3000/m.FEET,4)) for x in S]); ok(abs(float(q["A"]["rock_elevation"])-2800)<.02,"heights given in metres are recognized")
        try: m.convert(*(Path(F)/NAMES[k][0] for k in ("wells","logs","interpreted")),Path(F)/"b.geojson",m.HOME/"data"); refused=False
        except SystemExit: refused=True
        ok(refused and not (m.HOME/"data/logs.csv").exists(),"refuses to write single wells inside the repository")
    # from drillers' files to the setting: ground that is alike over a distance is found to be so
    with tempfile.TemporaryDirectory() as F:
        g=np.random.default_rng(4); N=900; xy=g.uniform(0,1,(N,2)); lon,lat=-101.9+1.8*xy[:,0],37.1+1.5*xy[:,1]; sq=((xy*[98,103])[:,None]-(xy*[98,103])[None])**2
        z=np.linalg.cholesky(np.exp(-np.sqrt(sq.sum(-1))/20)+1e-6*np.eye(N))@g.standard_normal(N); W=[];D=[];S=[]
        for i in range(N):
            k=f"W{i}"; W.append(well(k,lon[i],lat[i],town=(int(lat[i]*11),int(lon[i]*-9)))); gravel=int(np.clip(50+30*z[i]+8*g.standard_normal(),0,100)); D+=drilled(k,(0,200,"sand and clay"),(200,210,"shale")); S+=sorted_(k,3000,(0,200,"sdg,c",f"{gravel},{100-gravel}"),(200,210,"sh","100"))
        n,_,_=run(F,W,D,S); got=calibration.run("logs",Path(F)/"out")["logs"]; ok(n["written"]==N and got["neighbours_help"] and got["distance_miles"]>=8,f"end to end: neighbours' logs help, up to {got['distance_miles']} miles")
        b=calibration.run("bedrock",Path(F)/"out")["bedrock"]; ok(b["possible"] is False,"without the bedrock map its error is reported as not computable")
    print(done,"checks passed")
