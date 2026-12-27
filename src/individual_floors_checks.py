"""Checks of the individual floors on made-up wells. No real record is read."""
import numpy as np
import individual_floors as I

def ground(n,seed,mixed=True):
    """Wells over made-up ground: thickness, grades, and yields that follow the stated law."""
    r=np.random.default_rng(seed); T=r.gamma(3.,35.,n)+5; town=r.integers(0,max(20,n//8),n)
    base=r.dirichlet([1.2,1.2,1.2,1.2,1.2],town.max()+1) if mixed else np.tile([.2]*5,(town.max()+1,1))
    share=np.array([r.dirichlet(12*b+.05) for b in base[town]]) if mixed else base[town]
    k=np.array([.0,.03,.15,.6,1.])/900; Z=share*T[:,None]; C=T*(Z@k)
    able=(r.random(n)<1/(1+C**-4.))&(r.random(n)>=.2)
    return Z,np.where(able,800.,200.),town.astype(str).astype(object),k

def main():
    layers=[(0,40,np.array([0,0,0,1,0.])),(40,60,np.array([1,0,0,0,0.])),(60,80,np.array([0,0,0,0,1.]))]
    np.testing.assert_allclose(I.soaked(layers,30,80),[20,0,0,10,20]); assert I.soaked(layers[2:],30,80) is None
    # Gravel alone, k = 1/200: C(h) = h*h/200 reaches 1 at 14.14, so 14.5 in half feet.
    k=np.array([0,0,0,0,1/200]); assert I.site_floor(layers,80,k)==14.5
    assert np.isnan(I.site_floor(layers[:2],60,k)); print("PASS soaked layers and a site's floor by hand")
    row=dict(LITHOLOGY_CODES="u,g",LITHOLOGY_PERCENTAGES="40,60",**{f"PERCENTAGE_CATEGORY_{c}":v for c,v in zip(range(1,6),(0,0,40,0,60))})
    np.testing.assert_allclose(I.percentages(row),[0,0,0,0,.6]); print("PASS unknown material counts as missing")
    Z,g,_,true=ground(4000,1); k,b,P=I.learn(Z,(g>=590)*1.)
    print("     learned, as a share of gravel:",np.round(k/k[4],2),"true",np.round(true/true[4],2),f"plateau {P:.2f} (true 0.80)")
    assert abs(P-.8)<.05 and abs(k[4]/true[4]-1)<.35 and (np.diff(k)>=0).all(); print("PASS grades recovered from yields alone")
    for n in (300,600,1000):
        won=[]; gain=[]; errors=[]
        for s in range(20):
            Z,g,t,_=ground(n,100+s); c=I.contest(Z,g,t,resamples=300); won.append(c["individual_floors_lead"]); gain.append(c["fewer_errors"]); errors.append((c["errors_shared"],c["errors_individual"]))
        print(f"     {n} wells, varied ground: individual floors lead in {np.mean(won):.0%} of 20; errors {np.mean(errors,0).round(2)}")
    assert np.mean(gain)>.05
    same=[I.contest(*ground(600,300+s,False)[:3],resamples=300) for s in range(20)]
    print(f"     600 wells, ground the same everywhere: lead in {np.mean([c['individual_floors_lead'] for c in same]):.0%} of 20")
    assert np.mean([c["individual_floors_lead"] for c in same])<=.05; print("PASS no false lead where every site has the same ground"); print("ALL CHECKS PASSED")

if __name__=="__main__": main()
