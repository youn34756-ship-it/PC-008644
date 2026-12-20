"""PC-8644. Run python verify.py with NumPy and SciPy.
Only the timing design and mean spectrum are used. No Monte Carlo draws.
The reported probabilities concern the joint large-population limit.
"""
import numpy as np
from scipy.linalg import eigvalsh
from scipy.integrate import quad
from scipy.stats import chi2

# Timing design independently evaluated for the parameters in
# https://github.com/youn34756-ship-it/PC-008644/blob/main/forecast.py
K = np.arange(4,19)
D = len(K)
mu = (K/8)**(2/3)
def setup():
    times = (np.arange(576)+.5)/576-.5
    def design(nodes):
        z = np.exp(2j*np.pi*np.outer(nodes,times))
        return np.stack((z.real,z.imag),axis=1)
    nuis = np.vstack((np.ones_like(times),times,times**2,design([1,2,3,24,48]).reshape(-1,576)))
    basis = np.linalg.qr(nuis.T)[0]
    target = design(K).reshape(-1,576)
    W = (target-(target@basis)@basis.T)/288
    nodes,w = np.polynomial.legendre.leggauss(24)
    inside,outside = [],[]
    fs,ws,Rs = [],[],[]
    for k in range(1,45):
        grid = k+nodes/2
        projection = design(grid)@W.T
        cov = np.einsum('j,jai,jak->ik',.5*w*grid**(-13/3),projection,projection)
        if k in K:
            inside.append(cov)
            fs.extend(grid)
            ws.extend(w/2)
            Rs.extend(projection)
        else:
            outside.append(cov)
    J = np.stack([np.diag(mat).reshape(-1,2).mean(1) for mat in inside],axis=1)
    return sum(inside),sum(outside),J,np.diag(mu)@np.linalg.inv(J),np.array(fs),np.array(ws),np.array(Rs)


def tail(c,weights):
    # Gil-Pelaez inversion for a sum of scaled independent chi-square(1).
    lam = np.array(weights)/c
    def integrand(t):
        if t == 0: return lam.sum()-1
        arg = 2*t*lam
        return np.exp(-.25*np.log1p(arg**2).sum())*np.sin(.5*np.arctan(arg).sum()-t)/t
    # Tail integral error <= prod(2 lam)^(-1/2) T^(-d/2)/(pi d/2)
    d = len(lam)/2
    T = np.exp((-.5*np.log(2*lam).sum()-np.log(np.pi*d*1.e-10))/d)
    ans,err = quad(integrand,0,T,limit=3000,epsabs=2.e-9,epsrel=2.e-9)
    assert err < 1.e-7
    return .5 + ans/np.pi

def main():
    band, outer, var, inv, f, dw, R = setup()
    A = (-np.diff(np.eye(D),n=2,axis=0)/mu[1:-1,None])@inv
    Q = A.repeat(2,axis=1)/2
    d = -np.diff(mu,n=2)/mu[1:-1]
    V = band+outer
    C = 2*Q@(V**2)@Q.T
    assert np.allclose(Q@np.diag(band),d,rtol=1.e-10,atol=1.e-13)
    assert np.all(d>0)
    print("J condition number",np.linalg.cond(var))
    print("minimum column diagonal dominance ratio",min(np.diag(var)/(var.sum(0)-np.diag(var))))
    center, = np.flatnonzero(K[1:-1] == 10)
    assert np.isclose(d[center], 2 - (9/10)**(2/3) - (11/10)**(2/3), atol=1e-13, rtol=0.)
    print("d[10]", d[center], "sqrt(C[10,10])", np.sqrt(C[center,center]))
    print("d Mahalanobis norm",np.linalg.norm(np.linalg.solve(np.linalg.cholesky(C),d)))
    crit = chi2.isf(.05,D-2)
    assert abs(tail(crit,np.ones(D-2))-.05)<1.e-7
    # Orientation factor u(c)=5*(1+6*c^2+c^4)/16, E u=1, E u^2=355/252.
    # Independent lognormal power L has E L=1 and E L^2=e.
    for rate in [.35,2.]:
        lam = dw*rate*(f/8)**(-11/3)
        F = Q@(R**2).sum(axis=1).T
        g = F*(dw*f**(-13/3)/lam)[None,:]
        assert np.allclose(g@lam,d,rtol=1.e-9,atol=1.e-12)
        S = np.e*(355/252)*(g*lam[None,:])@g.T
        eig = eigvalsh(S,C)
        assert min(eig)>0
        print("rate",rate,"mean count",lam.sum(),"S/C extreme eigenvalues",eig[[0,-1]])
        last = 0.0
        for r in [0,.001,.003,.01,.03,.1,.3,1]:
            value = tail(crit, 1 + r*eig)
            assert last < value <= 1
            print("r = %6g    power = %.8f" % (r, value))
            last = value
if __name__ == "__main__":
    main()
