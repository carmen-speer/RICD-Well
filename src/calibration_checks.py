"""Checks of calibration.py on made-up tables whose true answers are known. Run: python src/calibration_checks.py [--long]"""
import collections,csv,json,sys,tempfile
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
import calibration as c
from final_rules import fill
LON,LAT=-101.5,37.5
def lonlat(xy):
    """Rough inverse near one place, good to a few hundred feet; the scripts then use their own projection."""
    lat=LAT+xy[:,1]/69.0; return np.c_[LON+xy[:,0]/(69.172*np.cos(np.radians(lat))),lat]
def write(folder,name,head,rows):
    with open(Path(folder)/name,"w",newline="") as f: w=csv.writer(f); w.writerow(head); w.writerows(rows)
def field(g,xy,reach,n): return np.linalg.cholesky(np.exp(-cdist(xy,xy)/reach)+1e-8*np.eye(len(xy)))@g.standard_normal((len(xy),n))
def make(folder,seed=1,sites=400,rights=5000,radius=2.,reach=8.,swing=.25,missing=.005,size=(90,100),ground=10.,late=6,corrected=.1):
    """A made-up aquifer: rights with one to three points, levels that answer to pumping within `radius`, logs, dated copies."""
    g=np.random.default_rng(seed); Y=np.arange(1990,1998+late); T=len(Y); xy=g.uniform(0,1,(sites,2))*size; p0=g.uniform(-4,4,(rights,2))+g.uniform(0,1,(rights,2))*size
    m=g.choice([1,2,3],rights,p=[.8,.15,.05]); at=np.repeat(np.arange(rights),m); P=p0[at]+np.where(np.arange(len(at))[:,None]==np.r_[0,np.cumsum(m)[:-1]][at][:,None],0,g.normal(0,.6,(len(at),2)))
    anchors=g.uniform(0,1,(120,2))*size; w=field(g,anchors,20,T); wet=lambda z:w[cdist(z,anchors).argmin(1)]
    use=g.lognormal(0,.7,rights)[:,None]*130*np.exp(-.12*wet(p0)+swing*g.standard_normal((rights,T))); zero=g.random((rights,T))<.02; use[zero]=0; start=np.where(g.random(rights)<.1,g.integers(1991,1996,rights),1980); force=Y[None,:]>=start[:,None]; gone=(g.random(use.shape)<missing)&force
    logs=np.concatenate([g.uniform(0,1,(1200,2))*size,xy[:200]+g.normal(0,.2,(200,2))]); both=np.r_[logs,xy]; s=np.clip(.15+.04*(np.sqrt(.8)*field(g,both,ground,1)[:,0]+np.sqrt(.2)*g.standard_normal(len(both))),.03,.3); S=s[len(logs):]
    share=np.where(force,use,0)[at]/m[at][:,None]; q=((cdist(xy,P)<=radius)@share)/(np.pi*radius**2*640)
    dh=-q/S[:,None]+.6+.4*wet(xy)+.35*field(g,xy,reach,T)+.25*g.standard_normal((sites,T)); h=2800+np.c_[np.zeros(sites),np.cumsum(dh,1)]+.15*g.standard_normal((sites,T+1)); h[g.random(h.shape)<.02]=np.nan
    L=lonlat(xy); write(folder,"sites.csv",("site","longitude","latitude","division"),[(f"SITE{i:04d}",*L[i],"West" if xy[i,0]<size[0]/2 else "East") for i in range(sites)])
    write(folder,"levels.csv",("site","year","level_feet"),[(f"SITE{i:04d}",1990+t,round(h[i,t],2)) for i in range(sites) for t in range(T+1) if np.isfinite(h[i,t])])
    st=lambda i,t:("none","") if not force[i,t] else ("missing","") if gone[i,t] else ("zero",0) if use[i,t]==0 else ("amount",round(use[i,t],3))
    write(folder,"reports.csv",("right","year","state","acre_feet"),[(f"R{i:05d}",Y[t],*st(i,t)) for i in range(rights) for t in range(T)])
    L=lonlat(P); write(folder,"points.csv",("right","point","longitude","latitude","first_year","last_year"),[(f"R{at[k]:05d}",k,*L[k],"","") for k in range(len(at))])
    L=lonlat(logs); rock=2700+10*field(g,logs,15,1)[:,0]; err=2+6*g.standard_normal(len(logs)); hit=g.random(len(logs))<.6
    write(folder,"logs.csv",("log","longitude","latitude","town","year","specific_yield","rock_elevation","map_elevation"),[(f"LOG{k:05d}",*L[k],f"{int(logs[k,0]//6)}-{int(logs[k,1]//6)}",int(g.integers(1975,2010)),round(s[k],4),round(rock[k]+err[k],2) if hit[k] else "",round(rock[k],2)) for k in range(len(logs))])
    rows=[]
    for i in range(1500):
        for t in range(T):
            a,v=st(i,t); y=Y[t]
            for cy in (2000,2003,2006):
                if cy<=y: continue
                if a=="amount" and cy-y>=2 and int(i*7919+t*104729)%1000<corrected*1000: rows.append((cy,f"R{i:05d}",y,a,round(v*1.1,3)))
                else: rows.append((cy,f"R{i:05d}",y,a,v))
    write(folder,"copies.csv",("copy_year","right","year","state","acre_feet"),rows); write(folder,"dry_years.csv",("year","dry"),[(1991,1),(1996,1),(2000,1)])
done=0
def ok(condition,text):
    global done
    if not condition: raise AssertionError(text)
    done+=1; print("ok",text,flush=True)
if __name__=="__main__":
    # 1 the projection, against values worked out with PROJ (EPSG:26914), in metres
    known=[(-101.5,37.5,279006.49,4153277.44),(-99,38.5,500000.,4261293.43),(-96.2,39.9,739372.51,4420411.75)]
    ok(all(np.hypot(*(c.miles(np.array([a]),np.array([b]))[0]*1609.344-[x,y]))<.02 for a,b,x,y in known),"map projection")
    # 2 filling in is the protocol's rule: the same block totals as the code of the last simulation
    g=np.random.default_rng(3); q=g.lognormal(0,.8,(60,12,20)); q[g.random(q.shape)<.03]=np.nan; raw,full,usual=fill(q); n=60
    rights=dict(q=q.reshape(-1,20),force=np.ones((720,20),bool)); pts=dict(right=np.arange(720),share=np.ones((720,20))); a,b,u=c.block_use((np.repeat(np.arange(60),12),np.arange(720)),pts,rights,n)
    ok(np.allclose(a,raw,equal_nan=True) and np.allclose(b,full,equal_nan=True) and np.isfinite(b).sum()>np.isfinite(a).sum(),"missing reports filled in as in the final simulation")
    # by hand: rights of 60, 25 and 15 a year; the smallest is missing, the others hold 85% of usual use
    q=np.array([[60.,60,60,70],[25,25,25,20],[15,15,15,np.nan]]); one=dict(q=q,force=np.ones((3,4),bool)); pt=dict(right=np.arange(3),share=np.ones((3,4))); m=(np.zeros(3,int),np.arange(3))
    ok(c.block_use(m,pt,one,1)[1][0,3]==105,"by hand: 70 + 20 + the missing right's own mean of 15"); q2=q.copy(); q2[:,3]=[np.nan,20,15]; ok(np.isnan(c.block_use(m,pt,dict(one,q=q2),1)[1][0,3]),"by hand: not filled in when the rest hold 40%")
    half=dict(right=np.array([0,0,1,2]),share=np.array([[.5]*4,[.5]*4,[1.]*4,[1.]*4])); a,b,_=c.block_use((np.zeros(3,int),np.array([0,2,3])),half,one,1)
    ok(a[0,0]==30+25+15 and np.isnan(b[0,3]),"by hand: one of a right's two points in the block brings half its report, and at 79% nothing is filled in")
    force=np.ones((3,4),bool); force[2,3]=False; ok(c.block_use(m,pt,dict(q=q,force=force),1)[0][0,3]==90,"a right no longer in force is no gap")
    with tempfile.TemporaryDirectory() as A,tempfile.TemporaryDirectory() as B:
        make(A); r=c.run("all",A); print(json.dumps({k:v for k,v in r.items() if k!="files"},indent=0)[:200],"...")
        ok(r["radius"]["chosen"] and r["radius"]["radius_miles"]==2,"every step runs from the tables; the true block of 2 miles is found")
        ok(r["filled"]["filling_in_allowed"] and r["filled"]["error95_of_usual_pumping"]<.15,"small swings: filling in allowed")
        x=r["corrections"]["all"]; y=r["corrections"]["by_age_of_report_in_first_copy"]; ok(abs(y["1"]["share_changed"]-.1)<.02 and abs(y["1"]["ratio_late_to_early"]["50"]-1.1)<.001 and y["4 or more"]["share_changed"]==0,"corrections of 10% in one report in ten, made in the second year, are found at age 1 and not later")
        ok(abs(r["bedrock"]["mean_feet"]-2)<.6 and abs(r["bedrock"]["standard_deviation_feet"]-6)<.6,"error of the map: 2 feet high on average, spread 6")
        # 3 blindness: later levels, whatever they are, cannot reach the output
        for f in Path(A).glob("*.csv"): (Path(B)/f.name).write_bytes(f.read_bytes())
        z=list(csv.reader(open(Path(B)/"levels.csv"))); z=[z[0]]+[[a,b,"-99999" if int(b)>1998 else v] for a,b,v in z[1:]]; csv.writer(open(Path(B)/"levels.csv","w",newline="")).writerows(z)
        s=c.run("all",B); r.pop("files"); s.pop("files"); ok(json.dumps(r)==json.dumps(s) and r["januaries_after_1998_dropped_unread"]>1000,"levels after January 1998 cannot change any figure")
        text=json.dumps(r); ok(not any(w in text for w in ("SITE","LOG0","R0","longitude")),"no site, right, log or place in the output")
        # 4 bad tables stop the run
        for name,a,b in (("reports.csv","amount","amnt"),("levels.csv","level_feet","depth")):
            t=(Path(A)/name).read_text(); (Path(B)/name).write_text(t.replace(a,b,1))
            try: c.run("all",B); stopped=False
            except SystemExit: stopped=True
            ok(stopped,f"a wrong {name} stops the run"); (Path(B)/name).write_text(t)
    with tempfile.TemporaryDirectory() as A:
        make(A,seed=2,sites=200,rights=2500,swing=1.6,size=(60,70)); r=c.run("filled",A); ok(not r["filled"]["filling_in_allowed"] and "note" in r and r["radius"]["years_filled_in_used"] is False,"wild swings: filling in refused, and the radius chosen again without it")
    if "--long" in sys.argv:
        for true in (1.,2.,3.):
            k=collections.Counter()
            for s in range(8):
                with tempfile.TemporaryDirectory() as A: make(A,seed=100+s,radius=true); k[c.run("radius",A)["radius"]["radius_miles"]]+=1
            print("radius",true,dict(sorted(k.items())),flush=True)
        g=np.random.default_rng(9)
        for reach in (0,5,15):
            k=collections.Counter()
            for s in range(8):
                xy=g.uniform(0,1,(700,2))*[150,200]; x=.3*g.standard_normal(8)+.5*(np.sqrt(.5)*(field(g,xy,reach,8) if reach else g.standard_normal((700,8)))+np.sqrt(.5)*g.standard_normal((700,8)))+.2*np.diff(g.standard_normal((700,9)),axis=1); H=np.c_[np.zeros(700),np.cumsum(x,1)]; H[g.random(H.shape)<.02]=np.nan
                r=c.together(dict(xy=xy),H,2.); k[r["range_miles"]]+=1
            print("field reach",reach,"correlation falls below 0.10 at",round(max(0,-reach*np.log(.1/(.125/.33))),1),"miles | found",dict(sorted(k.items())),flush=True)
        for ground in (.01,8,20):
            k=collections.Counter()
            for s in range(8):
                xy=g.uniform(0,1,(900,2))*[100,100]; v=.15+.04*(np.sqrt(.7)*field(g,xy,ground,1)[:,0]+np.sqrt(.3)*g.standard_normal(900)); t=(xy//6).astype(int); r=c.reach(dict(xy=xy,s=v,town=t[:,0]*100+t[:,1])); k[str(r["distance_miles"])]+=1
            print("ground alike over",ground,"miles | distance found",dict(k),flush=True)
    print(done,"checks passed")
