"""Independent input powers, explicitly overlapping local events."""
import numpy as np

HALF = (1 + 0.2) / 2  # Ellis et al. (2023), Eqs. (5), (7), (8)


def margin(x):
    return HALF * (x[:-2] + x[2:]) - x[1:-1]


def expint(s):
    """Integral of exp(s*t), t=0..1, including the constant case."""
    return np.divide(np.expm1(s), s, out=np.ones_like(s), where=(s != 0))


class Density:
    """Log-density linear between vertices, with zero mass beyond the plot."""

    def __init__(self, u, logp):
        self.u = u
        self.dx = np.diff(u)
        self.s = np.log(10.) * np.diff(logp)
        self.pdx = self.dx * 10**logp[:-1]
        assert np.all(self.dx > 0) and np.all(self.pdx > 0)
        masses = self.pdx * expint(self.s)
        c = np.r_[0., np.cumsum(masses)]
        self.area = c[-1]
        self.q = c / self.area
        self.mean = (self.pdx * 10**u[:-1] * expint(
            self.s + np.log(10.)*self.dx)).sum() / self.area

    def quantile(self, prob):
        i = np.searchsorted(self.q, prob, side="right") - 1
        i = np.clip(i, 0, self.s.size-1)
        s = self.s[i]
        v = (prob-self.q[i])*self.area/self.pdx[i]
        # In very small numerical tails, the cumulative sum can round to 1.
        t = np.divide(np.log1p(np.maximum(s*v, -1+1e-15)), s,
                      out=v.copy(), where=(s != 0))
        u = self.u[i] + self.dx[i] * np.clip(t, 0, 1)
        return 10**np.where(prob >= 1, self.u[-1], np.where(prob <= 0, self.u[0], u))

    def cdf(self, power):
        u = np.log10(np.maximum(power, np.finfo(float).tiny))
        i = np.clip(np.searchsorted(self.u, u, side="right")-1, 0, self.s.size-1)
        t = np.clip((u - self.u[i])/self.dx[i], 0, 1)
        return np.clip(self.q[i] + t*self.pdx[i]*expint(t*self.s[i])/self.area, 0, 1)


def grid(densities, n):
    # Each column interval has probability 1/n.
    q = np.arange(2*n+1)/(2*n)
    x = np.array([d.quantile(q) for d in densities])
    assert np.all(np.diff(x) >= 0)
    return x[:, :-1:2], x[:, 1::2], x[:, 2::2]


def individual(densities, n=1024):
    """Integrate the center bin analytically, midpoint quadrature for neighbors."""
    x = grid(densities, n)[1]
    p = []
    for j in range(1, len(x)-1):
        total = 0.
        for left in np.array_split(x[j-1], max(1, n//64)):
            t = HALF*(left[:, None]+x[j+1, None, :])
            total += (1-densities[j].cdf(t)).sum()
        p.append(total/n**2)
    return np.array(p)


def transfer(center, edge, shift):
    """Return the single-event probabilities and probability of their union.

    'center' and 'edge' may use opposite endpoints of each quantile interval
    for conservative inner and outer approximations. The cell indices of a
    shared bin remain the same at every step.
    """
    m, n = center.shape
    assert edge.shape == (m, n) and shift.shape == (m-2,)
    no_spike = np.full((n, n), 1/n**2)
    p = np.empty(m-2)
    suffix = np.zeros((n+1, n))
    cols = np.arange(n)[:, None]
    for i in range(1, m-1):
        threshold = (center[i, :, None]-shift[i-1])/HALF - edge[i+1, None, :]
        # For fixed (center, right), only the first k left cells trigger.
        k = np.searchsorted(edge[i-1], threshold, side="left")
        p[i-1] = k.mean()/n
        np.cumsum(no_spike[::-1], axis=0, out=suffix[-2::-1])
        no_spike = suffix[k, cols]/n
    return p, float(np.clip(1-no_spike.sum(), 0, 1))


def solve(cells, shift):
    lo, mid, hi = cells
    estimates = [transfer(c, e, shift) for c, e in ((hi, lo), (mid, mid), (lo, hi))]
    vals = np.array([np.r_[p, sum(p), union] for p, union in estimates])
    vals = vals[::-1]   # inner, midpoint, outer
    assert np.all(np.diff(vals, axis=0) >= -1e-12)
    return vals
