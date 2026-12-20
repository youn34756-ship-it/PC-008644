"""Paired finite-array forecasts and a common-amplitude nuisance test.
Run one geometry per process. The output does not overwrite legacy tables.
"""
import argparse
import csv
from math import comb
from pathlib import Path
import forecast as f
from forecast import np

D = f.D
V = f.band + f.outer
T = f.noise_cov(100)
A = -np.diff(f.inv, n=2, axis=0)/f.mu[1:-1,None]
FIELDS = 'pulsars regime test eta strain_ratio n false hits cutoff fpr fpr_lo fpr_hi power lo hi'.split()


def diag(c):
    return np.diag(c).reshape(D, 2).mean(1)


def block(x, y):
    return (x*y).reshape(D,2,D,2).sum((1,3))


def geometry(p):
    f.configure(p)
    w = f.ev/(f.ev+diag(T)[:,None]/diag(V)[:,None])**2
    w /= (w@f.ev)[:,None]
    v = diag(V)
    n = diag(T)*w.sum(1)
    h = w*f.ev
    # Covariance of the raw 15 powers in ascending powers of signal power.
    cov = np.array([.5*block(T,T)*(w@w.T), block(V,T)*(h@w.T),
                    .5*block(V,V)*(h@h.T)])
    c = A@cov.sum(0)@A.T
    il = np.linalg.inv(np.linalg.cholesky(c))
    t = il@A@v
    # Remove the entire template including leakage, then whiten 12 directions.
    U = np.linalg.qr(t[:,None],mode='complete')[0][:,1:]
    L = U.T@il@A
    assert np.linalg.norm(L@v) < 1.e-9
    assert np.allclose(L@cov.sum(0)@L.T, np.eye(12))
    tau = np.trace(L@cov@L.T, axis1=1, axis2=2)
    assert tau[0]>0 and tau[2]>0 and tau[1]**2 < 4*tau[0]*tau[2]
    return w, v, n, cov, L, tau


def symroot(c):
    w,u = np.linalg.eigh(c)
    assert w.min() >= -1e-13*w.max()
    return (u*np.sqrt(w.clip(0)))@u.T


def draws(n, seed, w, null):
    """Return the 15 powers of components and twice all cross products."""
    rng = np.random.default_rng(seed)
    li,lo,lt = map(symroot,[f.band, f.outer, T])
    rows = []
    for start in range(0,n,128):
        m = min(128,n-start)
        def gauss(root, common=True):
            # Draw in pulsar coordinates so eigensolver signs do not select skies.
            x = root@rng.standard_normal((m,2*D,f.P))@f.rot
            return x*np.sqrt(f.ev) if common else x
        b = gauss(li) if null else f.binaries(rng,m,.35)
        signals = [b,gauss(li),gauss(lo),gauss(lt,False)]
        def q(x,y):
            return .5*np.einsum('nkrp,kp->nk',(x*y).reshape(m,D,2,f.P),w)
        rows.append(np.stack([(1 if i==j else 2)*q(x,y)
                     for i,x in enumerate(signals) for j,y in enumerate(signals[:i+1])]))
    return np.concatenate(rows,axis=1)


def combine(terms, weights):
    return sum(terms[k]*c for k,c in enumerate(
        x*y for i,x in enumerate(weights) for y in weights[:i+1]) if c)


def polynomials(raw, model):
    """raw[0:3] are coefficients for noise power, mixed term, GW power."""
    w,v,n,_,L,tau = model
    x = raw.copy()
    x[0] -= n
    z = x@L.T
    s = (x/v).mean(2)
    num = np.zeros((s.shape[1],5))
    den = np.zeros_like(num)
    for i in range(3):
        for j in range(3):
            num[:,i+j] += (z[i]*z[j]).sum(1)
            den[:,i+j] += tau[2]*s[i]*s[j]
        den[:,i] += tau[1]*s[i]
    den[:,0] += tau[0]
    return num, den


def score(p, b, model):
    # p is in normalized units. b is the conversion back to physical units.
    _,v,n,_,L,tau = model
    x = p-b*n
    s = (x/v).mean(1)
    return ((x@L.T)**2).sum(1)/(tau[0]*b*b+tau[1]*s*b+tau[2]*s*s)


def bernstein(a,b):
    """Power coefficients in strain a_true to degree-4 Bernstein coefficients
    on [a,b] of (1-u)^4 P(u/(1-u)). Each column is one coefficient.
    """
    out = np.zeros((5,5))
    for k in range(5):
        for i in range(5):
            for j in range(max(0,i+k-4), min(i,k)+1):
                out[k,i] += (comb(k,j)*comb(4-k,i-j)*b**j*a**(k-j)
                             *(1-b)**(i-j)*(1-a)**(4-k-i+j)/comb(4,i))
    return out


def cutoff(values):
    k = int(np.floor(f.alpha*(len(values)+1)))
    if not k:
        raise ValueError('At least 19 calibration skies required')
    return np.partition(values,-k)[-k]


def protected_cutoff(cal, model, cells=128):
    # Couple all Gaussian nulls by X(a)=N+a G. Use B+O as G.
    num,den = polynomials(np.array([cal[9],cal[6]+cal[8],
                                   cal[0]+cal[3]+cal[5]]),model)
    cuts = []
    for j in range(cells):
        mat = bernstein(j/cells,(j+1)/cells)
        d = den@mat
        if d.min() <= 0:
            return float("inf")  # Fail closed if the certificate is unavailable.
        cuts.append(cutoff(((num@mat)/d).max(1)))
    return max(cuts)


def energy(x,chol):
    return (np.linalg.solve(chol,x.T)**2).sum(0)


def forecast(p, n=12000):
    model = geometry(p)
    w,v,noise,cov,L,tau = model
    seed = 8644000+p*10
    train,cal,val = np.split(draws(3*n,seed,w,True),3,axis=1)
    test = draws(n,seed+1,w,False)
    cut = protected_cutoff(cal,model)
    print('P',p,'tau',tau,'uniform threshold',cut,flush=True)
    rows = []
    def record(regime,rule,e,ratio,z0,z1,threshold):
        fp = int((z0>threshold).sum())
        hit = int((z1>threshold).sum())
        rows.append([p,regime,rule,e,ratio,n,fp,hit,threshold,
                     fp/n,*f.cp(fp,n),hit/n,*f.cp(hit,n)])
        if e==.5:
            print(regime,rule,ratio,fp,hit,flush=True)
    for regime in ('fixed','add'):
        for e in f.eta_grid:
            b = 1-e if regime=='add' else 1.
            weights = [np.sqrt(1-e),np.sqrt(e),1.,np.sqrt(b)]
            a,c,u,y = [combine(r,weights) for r in (train,cal,val,test)]
            def contrast(x):
                return (x-v-b*noise)@A.T
            chol = np.linalg.cholesky(np.cov(contrast(a).T))
            crit = cutoff(energy(contrast(c),chol))
            record(regime,'matched',e,1.,energy(contrast(u),chol),energy(contrast(y),chol),crit)
            record(regime,'unknown',e,1.,score(u,b,model),score(y,b,model),cut)
            if e==.5 and regime=='add':
                for ratio in (.9,1.1):
                    scaled = [r*ratio for r in weights[:3]]+weights[3:]
                    g,h = [combine(r,scaled) for r in (val,test)]
                    record('stress','unknown',e,ratio,score(g,b,model),score(h,b,model),cut)
                    record('stress','frozen',e,ratio,energy(contrast(g),chol),energy(contrast(h),chol),crit)
    return rows


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--pulsars',type=int,required=True)
    parser.add_argument('--n',type=int,default=12000)
    parser.add_argument('--output',type=Path,default=Path('results'))
    args = parser.parse_args()
    rows = forecast(args.pulsars,args.n)
    args.output.mkdir(parents=True,exist_ok=True)
    with (args.output/f'array{args.pulsars}.csv').open('w',newline='') as file:
        writer = csv.writer(file,lineterminator='\n')
        writer.writerow(FIELDS)
        writer.writerows(rows)
