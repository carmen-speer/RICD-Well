"""H2: when has a block given a clear signal, and how often does its limit respond? Invented blocks, real rainfall."""
import numpy as np, reciprocal_groups_model as r, drought_tests_model as m
def run(g,N=1000):
    w=r.world(g,N,k=0.); H=w['H']; H=H-H[:,:1]; M0=g.uniform(5,150,N); lev=M0[:,None]+H; true=np.median(np.diff(H,axis=1),1)
    med3=np.stack([np.median(lev[:,t-2:t+1],1) for t in range(2,37)],1); ref=np.median(lev[:,:3],1)[:,None]
    out={}
    for name,need in (('quarter lost',.25*ref),('quarter lost and 5 feet',np.maximum(.25*ref,5)),('10 feet lost',0*ref+10)):
        hit=(ref-med3>=need); out[name]=(hit.any(1),np.where(hit.any(1),hit.argmax(1)+2,99))
    late=r.slope(H[:,20:]); return out,w['Q'],late,M0,lev,med3
S={k:[] for k in ('quarter lost','quarter lost and 5 feet','10 feet lost')}
for rep in range(40):
    o,Q,late,M0,lev,med3=run(np.random.default_rng(rep)); steady=late>=-.1
    for k,(h,t) in o.items():
        back=[(med3[i,t[i]-2:].max()>=np.median(lev[i,:3])-1) for i in np.where(h)[0]]
        S[k].append((h.mean(),(h&(t<=26)).mean(),np.mean(back),h[steady].mean()))
print('signal | share of blocks, by 2016 (ten years left), later back to the start, share of blocks steady later')
for k in S: print(f'{k:26s}',np.round(np.mean(S[k],0),3))
# response rule: any lowering against a cut that binds (limit at or below 110% of recent use)
g=np.random.default_rng(1); N=200000; use=1.; ceil=g.uniform(1.1,3,N)                      # limits usually exceed use
for name,cut in (('cosmetic: limit cut 10 to 20%, use untouched',g.uniform(.8,.9,N)),('real: limit set 10 to 30% below use',g.uniform(.7,.9,N)/ceil)):
    new=ceil*cut; print(f'{name:46s} any lowering {np.mean(new<ceil):.2f}  binding {np.mean(new<=1.1*use):.2f}')
