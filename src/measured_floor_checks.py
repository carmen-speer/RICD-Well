"""Checks of the measured floor on made-up wells. No real record is read."""
import csv, io, json, tempfile, zipfile
from pathlib import Path
import numpy as np
import measured_floor as F

def made_up(n,small,seed,true=60.,width=8.):
    """The aquifer lets a well reach the standard with a chance that is half at `true` feet;
    separately, a share `small` of wells have pumps too small to reach it anywhere."""
    r=np.random.default_rng(seed); T=r.gamma(3.,45.,n)+1
    limit=r.random(n)<1/(1+np.exp(-(T-true)/width)); pump=r.random(n)>=(small(T) if callable(small) else small)
    return dict(T=T,gpm=np.where(limit&pump,800.,200.),casing=np.where(pump,16.,8.),town=r.integers(0,150,n).astype(str).astype(object))

def main():
    # The design's worked example: 80, 70, 40 and 5 in 100 at 150, 60, 40 and 20 feet.
    T=np.repeat([150.,60,40,20],100); able=np.concatenate([np.arange(100)<k for k in (80,70,40,5)]).astype(float)
    H,P,falls=F.floor(T,able,np.ones(400)); assert (H,P,falls)==(40.,.8,True); print("PASS worked example: floor 40 feet")
    np.testing.assert_allclose(F.rising([.2,.6,.4,.9],[1,1,3,1]),[.2,.45,.45,.9]); print("PASS rising curve by hand")
    # Shares of small pumps that are the same everywhere leave the floor where it is.
    for small in (0.,.2,.5):
        got=[F.floor(d["T"],(d["gpm"]>=590).astype(float),np.ones(len(d["T"])))[0] for d in (made_up(3000,small,s) for s in range(40))]
        print(f"     small pumps {small:.0%}: mean floor {np.mean(got):.1f} feet, spread {np.std(got):.1f}, true 60"); assert abs(np.mean(got)-60)<4
    print("PASS floor recovered whatever the share of small pumps")
    # Small pumps twice as common over thin aquifer: the bias the casing check looks for.
    got=np.mean([F.floor(d["T"],(d["gpm"]>=590).astype(float),np.ones(3000))[0] for d in (made_up(3000,lambda T:np.where(T<100,.4,.2),s) for s in range(40))])
    print(f"     small pumps 40% under 100 feet, 20% above: mean floor {got:.1f} feet (true 60)")
    cover=[]
    for s in range(60):
        f=F.fit(made_up(2500,.2,1000+s),590.,200); cover.append(f["interval_feet"][0]<=60<=f["interval_feet"][1])
    print(f"     95% interval held the true floor in {np.mean(cover):.0%} of 60 made-up aquifers"); assert np.mean(cover)>=.85
    flat=made_up(2000,.2,5,true=-500); assert not F.fit(flat,590.,50)["supported"]
    weak=made_up(2000,.9,6); assert "share able over thick aquifer is below 0.20" in F.fit(weak,590.,50)["reasons_not_supported"]
    print("PASS the two stops for a missing fall and a weak plateau")
    assert F.rock_top([(0,50,False),(50,60,True),(60,90,False),(90,95,True),(95,100,True)])==90 and np.isnan(F.rock_top([(0,50,True),(50,60,False)])) and np.isnan(F.rock_top([]))
    ring=[np.array([[0,0],[4,0],[4,4],[0,4.]]),np.array([[1,1],[2,1],[2,2],[1,2.]])]
    assert F.inside(np.array([.5,1.5,5]),np.array([.5,1.5,1]),[ring]).tolist()==[True,False,False]
    assert F.near(np.array([-100.,-100,-100]),np.array([38.,38+.4/69,38+.6/69]),[-100.],[38.],.5).tolist()==[True,True,False]
    assert [F.year(x) for x in ("04-MAR-1987","1997/12/31","05/01/78","","bad")]==[1987,1997,1978,None,None]
    print("PASS rock top, boundary with a hole, distance and dates")
    # Whole chain from files, with marked figures and a name that must not reach the output.
    with tempfile.TemporaryDirectory() as t:
        t=Path(t); r=np.random.default_rng(9); d=made_up(900,.2,9); W=io.StringIO(); L=io.StringIO()
        w=csv.writer(W); w.writerow("WELL_ID OWNER WELL_USE STATUS COMPLE_DATE STATIC_DEPTH EST_YIELD CASING_DIAM_1 NAD83_LONGITUDE NAD83_LATITUDE TOWNSHIP TWN_DIR RANGE RANGE_DIR".split())
        l=csv.writer(L); l.writerow(["WELL_ID","TOP","BOTTOM","LOG"])
        for i in range(900):
            lon,lat=r.uniform(-101,-100),r.uniform(37,38)
            w.writerow([i,"ZZNAME","IRRIGATION","PLUGGED" if i<10 else "CONSTRUCTED","01-JAN-1999" if 10<=i<30 else "01-JAN-1980",77.123,d["gpm"][i]+.7771,d["casing"][i],lon if i>=60 else -90,lat,1+i%60,"S",30,"W"])
            l.writerow([i,0,77.123+d["T"][i],"sand"]); l.writerow([i,77.123+d["T"][i],999,"blue shale" if not 30<=i<60 else "sand"])
        for name,s in (("w",W),("l",L)):
            with zipfile.ZipFile(t/f"{name}.zip","w") as z: z.writestr(name+".txt",s.getvalue())
        (t/"b.json").write_text(json.dumps(dict(type="Polygon",coordinates=[[[-102,36],[-99,36],[-99,39],[-102,39]]])))
        (t/"n.csv").write_text("id,longitude,latitude\n1,-100.5,37.5\n")
        out=F.analyse(t/"w.zip",t/"l.zip",t/"b.json",t/"n.csv",100); c=out["counts"]; text=json.dumps({k:v for k,v in out.items() if k!="files"})
        assert (c["irrigation"],c["completed_in_time"],c["full_thickness_known"])==(890,870,840) and c["inside_the_aquifer"]==840 and c["and_away_from_network_wells"]<=840
        assert not any(x in text for x in ("ZZNAME","77.123",".7771")); assert abs(out["floors"]["90 to 180 acres"]["floor_feet"]-60)<25
        assert set(out["results"])==set(out["bands"])==set(F.GROUPS) and [round(f["standard_gpm"],1) for f in out["floors"].values()]==[283.2,590.,1180.]
        assert out["groups_without_a_supported_floor"]==[g for g,f in out["floors"].items() if not f["supported"]]
    print("PASS whole chain: counts by hand, no name or marked figure in the output"); print("ALL CHECKS PASSED")

if __name__=="__main__": main()
