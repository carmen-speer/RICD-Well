"""How many irrigation wells can show the aquifer's full thickness? Counts only.

  python src/drillers_floor_counts.py wwc5_wells_full.zip wwc5_lith_log.zip
A well counts when its report gives a water level and a yield above zero, and its rock
log ends in a layer named as rock whose top lies below the water level. Statewide: the
aquifer boundary is not applied here. No depth, yield, name or place is printed.
"""
import csv,io,re,sys,zipfile
from drillers_file_check import decade
from collections import Counter
csv.field_size_limit(10**9)
WELLS,LOGS=sys.argv[1:3]
def rows(z,n):
    f=zipfile.ZipFile(z); return csv.DictReader(io.TextIOWrapper(f.open(n),encoding='utf-8',errors='replace',newline=''))
def num(x):
    try: return float(x)
    except (TypeError,ValueError): return None
W={}; use=Counter(); status=Counter()
for r in rows(WELLS,'wwc5_wells_full.txt'):
    u=(r['WELL_USE'] or '').strip().upper(); s=(r['STATUS'] or '').strip().upper(); status[s[:14]]+=1
    if not u.startswith('IRRIG') or s.startswith('PLUG'): continue
    W[r['WELL_ID'].strip()]=dict(d=decade(r['COMPLE_DATE'] or ''),sw=num(r['STATIC_DEPTH']),y=num(r['EST_YIELD']),dep=num(r['WELL_DEPTH']),c=num(r['CASING_DIAM_1']),scr=num(r['SCREEN_FROM_1']))
rock=re.compile(r"\b(shale|bed ?rock|red ?beds?|chalk|lime ?stone|silt ?stone|soapstone|dakota|niobrara|pierre|permian|kiowa|graneros|carlile|greenhorn|cheyenne)\b",re.I)
last={}
for r in rows(LOGS,'wwc5_lith_log.txt'):
    i=r['WELL_ID'].strip()
    if i not in W: continue
    b,t=num(r['BOTTOM']),num(r['TOP'])
    if b is None or t is None: continue
    if i not in last or b>last[i][0]: last[i]=(b,t,bool(rock.search(r['LOG'] or '')))
print('status',{k:v for k,v in status.items() if v>50}); print('irrigation, not plugged',len(W))
def show(n,f):
    c=Counter(w['d'] for i,w in W.items() if f(i,w)); print(n,sum(c.values()),{k:c[k] for k in('1970s','1980s','1990s','2000s','2010s','2020s')})
pos=lambda x:x is not None and x>0
A=lambda i,w:pos(w['sw']) and pos(w['y'])
B=lambda i,w:A(i,w) and i in last
C=lambda i,w:B(i,w) and last[i][2]
E=lambda i,w:C(i,w) and last[i][1]>w['sw']
show('level and yield above zero',A); show(' + a log',B); show(' + log ends in rock',C); show(' + rock top below water level (thickness known)',E)
show(' + casing diameter above zero',lambda i,w:E(i,w) and pos(w['c'])); show(' + screen depth above zero',lambda i,w:E(i,w) and pos(w['scr']))
