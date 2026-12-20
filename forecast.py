"""PC-8644. Run from this directory. Independent simulations are rows."""
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import argparse
from pathlib import Path
import csv
import numpy as np
from scipy.stats import beta

T, M, P, A = 24, 576, 32, 2.1e-15
K = np.arange(4, 19)
D = len(K)
F = np.arange(1, 45)
active = np.isin(F, K)
yr = 365.25 * 86400
amp = A * yr * T**(5/3) / (12*np.pi**2)**0.5
mu = (K/8)**(2/3)
eta_grid = [0., .10, .25, .50, .75, .90, 1.]
alpha = .05

def sphere(z, a):
    r = np.sqrt(1-z*z)
    return np.stack([r*np.cos(a), r*np.sin(a), z], axis=-1)

def configure(count):
    """Set the geometry once per process before running an experiment."""
    global P, pulsars, hd, ev, rot, cross
    if count < 2:
        raise ValueError("Need at least two pulsars")
    P = count
    idx = np.arange(P)
    pulsars = sphere(1-(2*idx+1)/P, idx*np.pi*(3-np.sqrt(5)))
    sep = np.clip((1-pulsars@pulsars.T)/2, 0, 1)
    np.fill_diagonal(sep, 1)
    hd = .5 + 1.5*sep*np.log(sep) - .25*sep
    np.fill_diagonal(hd, 1.)
    ev, rot = np.linalg.eigh(hd)
    cross = (ev-1)/(ev@(ev-1))
    assert np.isclose(cross.sum(), 0.) and np.isclose(cross@ev, 1.)



configure(P)


def design(nq=24):
    t = (np.arange(M)+.5)/M - .5
    def waves(f):
        a = 2*np.pi*np.outer(f, t)
        return np.stack([np.cos(a), np.sin(a)], axis=1).reshape(-1,M)
    fit = np.vstack([np.ones(M),t,t*t,waves([1,2,3,T,2*T])])
    U = np.linalg.qr(fit.T)[0]
    W = 2/M * (waves(K) - waves(K)@U@U.T)
    assert abs(W@fit.T).max() < 2e-13
    x, w = np.polynomial.legendre.leggauss(nq)
    f = (F[:,None] + x/2).ravel()
    dw = np.tile(w/2,len(F))
    R = (waves(f)@W.T).reshape(-1,2,2*D)
    V = R.reshape(len(F),2*nq,2*D)
    weights = np.repeat(dw*f**(-13/3),2).reshape(len(F),-1,1)
    covs = V.transpose(0,2,1)@(weights*V)
    band = covs[active].sum(0)
    outer = covs[~active].sum(0)
    var = np.diagonal(covs[active],axis1=1,axis2=2).reshape(D,D,2).mean(2).T
    inv = np.diag(mu)@np.linalg.inv(var)
    ok = np.repeat(active,nq)
    return W, f[ok], dw[ok], R[ok], band, outer, inv, var

W, f, dw, R, band, outer, inv, var = design()

def root(c):
    if not np.any(c):
        return np.zeros_like(c)
    v,u = np.linalg.eigh(c)
    assert v.min() > -1e-13*v.max()
    return u*np.sqrt(v.clip(0))

def antenna(rng,n):
    a = rng.uniform(0,2*np.pi,n)
    z = rng.uniform(-1,1,n)
    sky = sphere(z,a)
    m = np.stack([-np.sin(a),np.cos(a),np.zeros(n)],axis=1)
    l = np.cross(sky,m)
    den = 1-sky@pulsars.T
    u, v = m@pulsars.T, l@pulsars.T
    fp,fx = (u*u-v*v)/(2*den), u*v/den
    psi = rng.uniform(0,2*np.pi,(n,1))
    cs,sn = np.cos(psi),np.sin(psi)
    c = rng.uniform(-1,1,(n,1))
    h = (1+c*c)/2*(cs*fp+sn*fx)+1j*c*(-sn*fp+cs*fx)
    h *= np.exp(1j*rng.uniform(0,2*np.pi,(n,1)))
    h *= 1-np.exp(1j*rng.uniform(0,2*np.pi,h.shape))
    return h*np.sqrt(15/4)

def binaries(rng,n,rate):
    lam = dw*rate*(f/8)**(-11/3)
    count = rng.poisson(lam.sum(), n)
    j = rng.choice(len(f),size=count.sum(),p=lam/lam.sum())
    # A finite bright population with lognormal scatter in squared amplitude.
    mark = np.exp(rng.normal(size=len(j))-.5)
    scale = np.sqrt(2*mark*dw[j]*f[j]**(-13/3)/lam[j])
    h = (antenna(rng,len(j)) @ rot) * scale[:,None]
    # Sum waves before forming powers. Accumulate by realization in chunks.
    out = np.zeros((n,2*D,P))
    row = np.repeat(np.arange(n),count)
    for k in range(0,len(j),1024):
        sl = slice(k,k+1024)
        a = R[j[sl]].transpose(0,2,1)@np.stack([h[sl].real,h[sl].imag],axis=1)
        # Start indices of nonempty groups, also valid for split groups.
        sub = row[sl]
        ix = np.r_[0, 1+np.flatnonzero(np.diff(sub))]
        out[sub[ix]] += np.add.reduceat(a,ix,axis=0)
    return out

def noise_cov(toa, red_amp=.25):
    return red_amp**2*(band+outer) + (toa*1e-9/amp)**2*(W@W.T)


def experiment(ns, rate, toa, seed, null=False, add=False, uncertain=False, red_amp=.25):
    rng = np.random.default_rng(seed)
    noise = noise_cov(toa, red_amp)
    Ln, Lout, Lin = map(root,[noise,outer,band])
    # Unit-response, equal-weight autos + cross in the HD eigenbasis.
    # Use fixed weights at the reference sensitivity even when adding power.
    rv = lambda c: np.diag(c).reshape(D,2).mean(1)
    ratio = rv(noise)/rv(band+outer)
    opt = ev/(ev+ratio[:,None])**2
    opt /= (opt@ev)[:,None]
    weights = np.stack([opt,np.broadcast_to(cross,opt.shape)])
    pieces = []
    for n in [min(128,ns-i) for i in range(0,ns,128)]:
        def draw(L,common=True):
            x = L@rng.normal(size=(n,2*D,P))
            return x*np.sqrt(ev) if common else x
        B = draw(Lin) if null else binaries(rng,n,rate)
        G = draw(Lin)
        O = draw(Lout)
        N = draw(Ln,False)
        if uncertain:
            # Unit mean noise variance, log sd 0.4 per pulsar.
            scale = np.exp(.2*rng.normal(size=(n,1,P))-.04)
            N = ((N@rot.T)*scale)@rot
        def q(x,y):
            return np.einsum('nksp,akp->ank',(x*y).reshape(n,D,2,P),weights)/2
        data = [B,G,O,N] if add else [B,G,O+N]
        terms = [(i,j,q(a,b)*(1 if i==j else 2))
                 for i,a in enumerate(data) for j,b in enumerate(data) if j<=i]
        def contrast(e):
            b = 1-e
            v = [np.sqrt(b), np.sqrt(e),1.] + ([np.sqrt(b)] if add else [])
            powers = sum(v[i]*v[j]*x for i,j,x in terms)
            powers -= rv(outer) + (b if add else 1.)*rv(noise)*weights.sum(2)[:,None,:]
            y = powers@inv.T - mu
            return -np.diff(y,n=2,axis=2)/mu[1:-1]
        pieces.append(np.stack([contrast(e) for e in eta_grid]))
    return np.concatenate(pieces,axis=2)

def scores(t0,t1,x):
    # A single preselected positive spike, a scan and an energy test.
    sd = t0.std(0)
    single = x[:,np.where(K[1:-1]==10)[0][0]]
    scan = (x/sd).max(1)
    chol = np.linalg.cholesky(np.cov(t0.T))
    white = x@np.linalg.inv(chol.T)
    energy = np.sum(white**2,axis=1)
    # A bounded-complexity score sensitive to a quiet tail AND loud spikes.
    # Fit 1-d histograms of each standardized contrast and aggregate features.
    def features(y):
        z = y/sd
        return np.column_stack((z,np.abs(z).mean(1),np.abs(z[:,6:]).mean(1),
                                np.max(z,1),np.min(z,1)))
    n0,n1,xx = map(features,[t0,t1,x])
    stat = np.zeros(len(x))
    for a,b,c in zip(n0.T,n1.T,xx.T):
        bins = np.unique(np.quantile(np.r_[a,b],np.arange(1,32)/32))
        hist = lambda v: np.bincount(np.searchsorted(bins,v),minlength=len(bins)+1)+1
        stat += np.log(hist(b)/hist(a))[np.searchsorted(bins,c)]
    return dict(single=single,scan=scan,energy=energy,combined=stat)

def cp(k,n,d=.05):
    return (beta.ppf(d/2,k,n-k+1) if k else 0.,
            beta.ppf(1-d/2,k+1,n-k) if k<n else 1.)

def analyze(n,rate,toa,add,seed,uncertain=False,noiseless=False):
    if noiseless:
        toa=0
    red_amp=0. if noiseless else .25
    h0 = experiment(3*n,rate,toa,seed,True,add,uncertain,red_amp)
    h1 = experiment(2*n,rate,toa,seed+1,False,add,uncertain,red_amp)
    rows = []
    for a,mode in enumerate(['calibrated','cross']):
        for j,e in enumerate(eta_grid):
            t0,cal,val = np.split(h0[j,a],3)
            # Train on the pure-binary endpoint, held fixed through dilution.
            t1 = h1[0,a,:n]
            test = h1[j,a,n:]
            xx = np.vstack([cal,val,test])
            for name,stat in scores(t0,t1,xx).items():
                # independent random tie-breaking in the discrete score
                tie = np.random.default_rng(seed+101+j+1000*a).random(len(stat))
                order = np.lexsort((tie,stat))
                rank = np.empty_like(order)
                rank[order] = np.arange(len(order))
                k = int(np.floor(alpha*(n+1)))
                threshold = np.partition(rank[:n],n-k)[n-k]
                fp,hit = (rank[n:].reshape(2,n)>threshold).sum(1)
                lo,hi = cp(hit,n)
                fl,fh = cp(fp,n)
                rows.append([rate,toa,'uncertain' if uncertain else ('add' if add else 'fixed'),mode,e,name,n,
                             fp/n,fl,fh,hit/n,lo,hi])
                if a==0 and name in ('energy','combined'):
                    print(rate,toa,rows[-1][2],e,mode,name,
                          'FPR %.4f power %.4f [%.4f, %.4f]'%(fp/n,hit/n,lo,hi),flush=True)
    return rows

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--n',type=int,default=12000)
    parser.add_argument('--run',type=int,choices=range(5))
    parser.add_argument('--pulsars',type=int,default=32)
    parser.add_argument('--noiseless',action='store_true',help='Turn off both red and white timing noise')
    args = parser.parse_args()
    configure(args.pulsars)
    if args.noiseless and args.run not in (0,1,3):
        parser.error('--noiseless requires --run 0, 1 or 3')
    suffix = ('_P%d'%P if P!=32 else '') + ('_noiseless' if args.noiseless else '')
    scenarios = [(.35,100,False),(2.,100,False),(.35,400,False),(.35,100,True),(.35,100,False)]
    Path('results').mkdir(exist_ok=True)
    for i,(rate,toa,add) in enumerate(scenarios):
        if args.run is not None and i!=args.run:
            continue
        results = analyze(args.n,rate,toa,add,864400+5000*i,uncertain=i==4,noiseless=args.noiseless)
        with open('results/run%d%s.csv'%(i,suffix),'w',newline='') as file:
            writer = csv.writer(file,lineterminator='\n')
            writer.writerow('rate toa_ns regime estimator smooth_fraction test n fpr fpr_lo fpr_hi power lo hi'.split())
            writer.writerows(results)
