"""Independent geometry, response, moment and calibration checks."""
import forecast as a
from forecast import np
import csv
from pathlib import Path
rng=np.random.default_rng(864488)
# Test the analytic polarization/phase normalization against all pulsar pairs.
acc=np.zeros_like(a.hd)
for _ in range(100):
    h=a.antenna(rng,2000)
    acc+=(h.T@h.conj()).real/200000
err=abs(acc-a.hd).max()
print("HD max absolute error, 200000 sources",round(err,7))
assert err<.025
W,f,dw,R,band,outer,inv,var=a.design(48)
rel=lambda x,y: np.max(abs(x-y))/np.max(abs(y))
print("quadrature 24 vs 48 relative max errors",*[round(rel(x,y),14) for x,y in ((band,a.band),(outer,a.outer),(inv,a.inv))])
assert max(rel(x,y) for x,y in ((band,a.band),(outer,a.outer),(inv,a.inv)))<1.e-8
print("transfer cond, inversion error",round(np.linalg.cond(var),4),round(abs(a.inv@a.var-np.diag(a.mu)).max(),12))
assert np.allclose(inv@var,np.diag(a.mu))
print("counts",*[round((a.dw*r*(a.f/8)**(-11/3)).sum(),4) for r in [.35,2.]])
# Direct variance for one recovered contrast from the full Gaussian covariance.
rv=lambda c: np.diag(c).reshape(a.D,2).mean(1)
noise=.25**2*(band+outer)+(100e-9/a.amp)**2*(W@W.T)
wt=a.ev/(a.ev+(rv(noise)/rv(band+outer))[:,None])**2
wt/=(wt@a.ev)[:,None]
d=-np.diff(inv,axis=0,n=2)[5]/a.mu[6]
exact=0.
for i,e in enumerate(a.ev):
    Q=np.diag(np.repeat(d*wt[:,i]/2,2))
    z=Q@(noise+e*(band+outer))
    exact+=2*np.trace(z@z)
h0=a.experiment(10000,.35,100,1735,True)[0,0,:,5]
print("k=10 contrast Gaussian mean, variance empirical vs exact",
      *[round(x,7) for x in (np.mean(h0),np.var(h0),exact)])
assert abs(np.mean(h0))<.05*np.sqrt(exact) and abs(np.var(h0)/exact-1)<.08

for i in range(5):
    with Path('results/run%d.csv'%i).open() as f:
        data=list(csv.DictReader(f))
    assert len(data)==56 and all(int(r['n'])==12000 for r in data)
    rates=[float(r['fpr']) for r in data]
    assert min(rates)>.032 and max(rates)<.068
    print("scenario",i,"validation FPR range",round(min(rates),5),round(max(rates),5))
    for est,test in [('calibrated','combined'),('cross','combined'),('calibrated','single'),('calibrated','scan'),('calibrated','energy')]:
        power=[float(r['power']) for r in data if r['estimator']==est and r['test']==test]
        print(est,test,' '.join('%.4f'%x for x in power))
print("checks passed")
