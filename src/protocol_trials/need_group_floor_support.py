"""Does each group of need get a floor that passes the design's gates (ruling 2)? Made-up wells only.
All drillers' wells are held against each group's standard, as the annex on grouping by need sets out.
  python src/protocol_trials/need_group_floor_support.py
"""
import sys
from collections import Counter
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import measured_floor as F
ACRES=list(F.GROUPS.values()); SETS=25
def wells(g,n,mix,small):
    """Yield is the smaller of what the ground gives and what the farmer had put in; `small` of the pumps are far too small."""
    T=g.uniform(15,180,n); c=590/50**2*np.exp(.35*g.standard_normal(n)); acres=g.choice(ACRES,n,p=mix)
    want=F.standard(acres)*np.exp(.15*g.standard_normal(n)+.15)*np.where(g.random(n)<small,.4,1)
    return dict(T=T,gpm=np.minimum(c*T**2,want)*np.exp(.1*g.standard_normal(n)),town=g.integers(0,300,n).astype(str).astype(object))
print("true floors 34.6, 50 and 70.7 feet;",SETS,"sets in each row")
print("large users | small pumps | wells | judged at | floor | able over thick aquifer | width of interval | supported | sets stopped by each gate")
for mix in ((.2,.65,.15),(.2,.5,.3)):
    for small in (0.,.2):
        for n in (2000,5000):
            for a in ACRES:
                r=[F.fit(wells(np.random.default_rng([s,n]),n,mix,small),F.standard(a),200) for s in range(SETS)]; m=lambda f:np.mean([f(x) for x in r])
                print(f"{mix[2]:.0%} | {small:.0%} | {n} | {a:.0f} acres | {m(lambda x:x['floor_feet']):.0f} | {m(lambda x:x['share_able_over_thick_aquifer']):.2f} | {m(lambda x:x['interval_feet'][1]-x['interval_feet'][0]):.0f} | {m(lambda x:x['supported']):.0%} |",dict(Counter(w for x in r for w in x['reasons_not_supported'])))
