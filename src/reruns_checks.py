"""Checks of src/reruns.py on small made-up places, and the errors they must catch. About two minutes. Run: python src/reruns_checks.py"""
import json, shutil, tempfile, warnings
from pathlib import Path
import numpy as np, reruns as R, scoring as X
ROOT=Path(tempfile.mkdtemp()); SMALL=dict(sites=150,draws=12); SIZE={"pumping":2,"pumping lean":1,"bedrock":2}; WHOLE=dict(R.__dict__); WORLD=("true",)

def refused(go,*of):
    try: go()
    except of or (ValueError,) as e: return str(e)
    raise AssertionError("not refused")
def fresh(name):
    d=ROOT/name; shutil.rmtree(d,ignore_errors=True); return d
def few():
    """The run in small: one place, few sites, few draws and few reruns of three kinds."""
    R.asked=lambda size:dict(SIZE); R.WORLDS={w:(n,dict(how,start=(50,120))) for w,(n,how) in WHOLE["WORLDS"].items()}          # thin ground, so that even 150 sites give collapses
def computed(out,jobs):
    for j in jobs: R.compute(ROOT/"place",out,*j)

def every_rerun_once():
    """The pieces together hold each of the 4,604 reruns once, and no piece has far more than another."""
    R.asked=WHOLE["asked"]; both=tuple(R.WORLDS)
    for size,of,total in (("full",96,4604),("trial",6,26)):
        t=R.tasks(size,both); parts=[t[i::of] for i in range(of)]; all_=[(w,k,n) for p in parts for w,k,which in p for n in which]; n=[sum(len(x[2]) for x in p) for p in parts]
        assert len(all_)==len(set(all_))==total and {(w,k,n) for w in both for k,m in R.asked(size).items() for n in range(m)}==set(all_) and max(n)-min(n)<=8,(size,len(all_),n)
def same_place_from_the_file():
    """The file gives the place, its seal and its rerun again, in this process and in another order of reading; the ground is read from logs and answers to the rock."""
    p=R.place(R.make("true",150)); q=R.opened(ROOT/"place","true"); s=R.seal(ROOT/"place","true"); assert X.fingerprint(p,12)==X.fingerprint(q,12)==s["inputs"]
    a,b=q.ground(np.zeros(len(q.name))),q.ground(np.full(len(q.name),15.)); assert np.array_equal(a["s_mean"],q.s_mean) and not np.allclose(a["s_mean"],b["s_mean"]) and (a["s_error"]==.02).all(); assert q.copies and len(q.rock_errors)==500 and q.ground.mark
def other_seal_stops_the_piece():
    """A machine that gives the place another seal computes nothing."""
    d=fresh("other"); shutil.copytree(ROOT/"place",d); s=R.seal(d,"true"); (d/"true.json").write_text(json.dumps(dict(s,inputs="0"*64))); out=fresh("none"); R.HELD.clear()
    assert "another seal" in refused(lambda:R.compute(d,out,"true","pumping",(0,))) and not list(out.glob("*")); R.HELD.clear()
def goes_on_where_it_stopped():
    """A rerun that is there already is left as it is, and only the others are computed; half a file counts for nothing."""
    out=fresh("again"); assert R.compute(ROOT/"place",out,"true","bedrock",(0,))==1; f=R.file_of(out,"true","bedrock",0); before=f.stat().st_mtime_ns,f.read_bytes(); (out/"true__bedrock__0001.json.7.half").write_text("{"); assert R.compute(ROOT/"place",out,"true","bedrock",(0,1))==1 and (f.stat().st_mtime_ns,f.read_bytes())==before and len(R.rows_in(out)[0]["true"])==2
def failure_keeps_the_rest():
    """A bundle that fails leaves the finished ones on disk, and the machine ends with an error."""
    out=fresh("fails"); refused(lambda:R.work(ROOT/"place",out,[("true","no such kind",(0,)),("true","bedrock",(0,))],2),SystemExit); assert len(list(out.glob("*.json")))==1
def joined_by_hand():
    """Rows from two machines give the medians that are worked out here by hand; the whole goes through stage 4."""
    a,b=fresh("rows"),fresh("twins"); computed(a,R.tasks("full",WORLD,1)); [computed(b/str(i),[(w,k,(0,)) for w,k in R.TWINS if w=="true"]) for i in range(3)]; x=R.join(ROOT/"place",a,sorted(b.glob("*")),ROOT/"out","full",WORLD,50); res=x["places"]["true"]["result"]; rows=R.rows_in(a)[0]["true"]
    for k in SIZE:
        want=np.median([r["leads"] for r in rows if r["kind"]==k],0)
        got=x["places"]["true"]["reruns"][k]; assert ("lower_medians" in got or k!="bedrock") and got.get("lower_medians",np.round(want,4).tolist())==np.round(want,4).tolist(),(k,got,want)
    assert res["stage"]==4 and "trial" in res and x["twins"]["agree"] is True and (ROOT/"out/reruns_full.json").exists(); one=(ROOT/"out/reruns_full_rows.jsonl.gz").read_bytes(); R.join(ROOT/"place",a,sorted(b.glob("*")),ROOT/"out","full",WORLD,50); assert one==(ROOT/"out/reruns_full_rows.jsonl.gz").read_bytes()
def missing_row_stops_the_join():
    """One rerun too few, one not asked for, one under a false name, one of another seal: no result."""
    a=ROOT/"rows"; go=lambda d:R.join(ROOT/"place",d,[],fresh("no"),"full",WORLD,50)
    d=fresh("fewer"); shutil.copytree(a,d); R.file_of(d,"true","bedrock",1).unlink(); assert "missing" in refused(lambda:go(d),SystemExit)
    d=fresh("name"); shutil.copytree(a,d); shutil.copy(R.file_of(d,"true","bedrock",0),R.file_of(d,"true","bedrock",1)); assert "another rerun" in refused(lambda:go(d))
    d=fresh("world"); shutil.copytree(a,d); x=json.loads(R.file_of(d,"true","bedrock",1).read_text()); R.file_of(d,"false","bedrock",1).write_text(json.dumps(dict(x,world="false"))); refused(lambda:go(d),SystemExit)
    d=fresh("seal"); shutil.copytree(a,d); f=R.file_of(d,"true","bedrock",1); x=json.loads(f.read_text()); x["row"]["inputs"]="0"*64; f.write_text(json.dumps(x)); refused(lambda:go(d))
def twins_that_differ_are_named():
    """One figure changed in its last digit, one file gone, or a machine alone: never called agreement."""
    b=ROOT/"twins"; d=fresh("twins2"); shutil.copytree(b,d); f=R.file_of(d/"1","true","bedrock",0); x=json.loads(f.read_text()); x["row"]["leads"][1]=(x["row"]["leads"][1] if np.isfinite(x["row"]["leads"][1]) else 0)+1e-15; f.write_text(json.dumps(x)); t=R.do_twins_agree(d.glob("*")); assert t["agree"] is False and t["differ"]==[dict(rerun=["true","bedrock",0],machine=1,figure="leads")]
    x["row"]["leads"]=[float("nan")]*2; [R.file_of(d/str(i),"true","bedrock",0).write_text(json.dumps(x)) for i in range(3)]; assert R.do_twins_agree(d.glob("*"))["agree"] is True          # no lead on either machine is the same answer
    f.unlink(); assert R.do_twins_agree(d.glob("*"))["agree"] is False; t=R.do_twins_agree([b/"0",b/"1"]); assert t["agree"] is False and not t["differ"]          # the third gave no rows
    assert R.do_twins_agree([b/"0"])["agree"] is None and R.do_twins_agree([])["agree"] is None

CHECKS=(every_rerun_once,same_place_from_the_file,other_seal_stops_the_piece,goes_on_where_it_stopped,failure_keeps_the_rest,joined_by_hand,missing_row_stops_the_join,twins_that_differ_are_named)
TEXT=Path(R.__file__).read_text()
def text(old,new):
    if TEXT.count(old)!=1: raise SystemExit(f"the passage to change is there {TEXT.count(old)} times: {old}")
    return TEXT.replace(old,new)
ERRORS=(("the last bundle of every kind left out",text("for a in range(0,n,b)]","for a in range(0,n-b,b)]"),every_rerun_once),
    ("bundles that overlap",text("range(a,min(a+b,n))","range(a,min(a+b+1,n))"),every_rerun_once),
    ("a rock that reaches no layer",text("1.,.02,.05,p[\"floor\"],p[\"since\"])","1.,.02,.05,p[\"floor\"],p[\"since\"])").replace("ground=ground))","ground=lambda e:ground(0*e)))"),same_place_from_the_file),
    ("the seal not looked at",text("if X.fingerprint(p,s[\"draws\"])!=s[\"inputs\"]:","if False:"),other_seal_stops_the_piece),
    ("finished reruns computed again",text("which=[n for n in which if not file_of(out,w,kind,n).exists()]","which=list(which)"),goes_on_where_it_stopped),
    ("a failure passed over in silence",text("    if failed: raise","    if False: raise"),failure_keeps_the_rest),
    ("missing rows passed over",text("    if missing or set(rows)!=set(worlds): raise","    if False: raise"),missing_row_stops_the_join),
    ("names of files not held against their content",text("if file_of(folder,x[\"world\"],r[\"kind\"],r[\"number\"])!=f:","if False:"),missing_row_stops_the_join),
    ("rows left unread where the counts do not suffice",text(",reruns={k:X.about_reruns(rows[w],k,m,s[\"inputs\"]) for k,m in n.items()}",""),missing_row_stops_the_join),
    ("machines that differ called alike",text("agree=whole and not differ","agree=True"),twins_that_differ_are_named),
    ("a machine that gave no rows passed over",text("whole=len(sets)==machines and ","whole="),twins_that_differ_are_named),
    ("a twin without all its reruns passed over",text("agree=whole and not differ","agree=not differ"),twins_that_differ_are_named))
def main():
    warnings.simplefilter("ignore"); few(); R.make_all(ROOT/"place",WORLD,**SMALL)
    for c in CHECKS: few(); c(); print("PASS",c.__name__,"-",c.__doc__.split("\n")[0],flush=True)
    for name,change,check in ERRORS:
        exec(compile(change,R.__file__,"exec"),R.__dict__); few()
        try: check()
        except (AssertionError,ValueError,KeyError,SystemExit) as e: print("CAUGHT",name,"" if isinstance(e,AssertionError) else f"({type(e).__name__})",flush=True)
        else: raise SystemExit(f"NOT CAUGHT: {name}")
        finally: R.__dict__.clear(); R.__dict__.update(WHOLE)
    shutil.rmtree(ROOT); print(f"ALL {len(CHECKS)} CHECKS PASSED, ALL {len(ERRORS)} ERRORS CAUGHT")
if __name__=="__main__": main()
