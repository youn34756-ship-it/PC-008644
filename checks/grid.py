"""Check the timing transfer using a Dirichlet sum and interval arithmetic.

Only the comparison at the end uses NumPy. No sky or noise draws enter.
The interval assertions rely on the arithmetic implementation of mpmath.
"""
from itertools import combinations

import numpy as np
from mpmath import iv, mp

F = iv.mpf
N = 576
BINS = list(range(4, 19))
NUISANCE = [1, 2, 3, 24, 48]
ORDER = 24


def legendre(x):
    p, q = F(1), x
    for k in range(2, ORDER + 1):
        p, q = q, ((2*k - 1)*x*q - (k - 1)*p)/k
    return q, ORDER*(p - x*q)/(1 - x*x)


def nodes():
    # Midpoints only suggest brackets. Disjoint sign changes exhaust the degree.
    previous = F(-1)
    for x in mp.gauss_quadrature(ORDER, "legendre")[0]:
        left = F(mp.nstr(x - mp.mpf("1e-34"), 70))
        right = F(mp.nstr(x + mp.mpf("1e-34"), 70))
        assert previous < left and left < right and right < 1
        assert legendre(left)[0]*legendre(right)[0] < 0
        z = F([left.a, right.b])
        previous = right
        yield z/2, 1/((1 - z*z)*legendre(z)[1]**2)


def mean_cos(s):
    if isinstance(s, int):
        assert abs(s) < N
        return F(int(s == 0))
    return iv.sin(iv.pi*s)/iv.sin(iv.pi*s/N)/N


def moments(s):
    """Means of t*sin(2 pi s t) and t^2*cos(2 pi s t) on the midpoint grid."""
    if isinstance(s, int):
        ca, sa = F((-1)**s), F(0)
    else:
        ca, sa = iv.cos(iv.pi*s), iv.sin(iv.pi*s)
    cb, sb = iv.cos(iv.pi*F(s)/N), iv.sin(iv.pi*F(s)/N)
    first = (ca/sb - sa*cb/(N*sb**2))/N
    second = (-sa/sb - 2*ca*cb/(N*sb**2) + sa*(1 + cb**2)/(N**2*sb**3))/N
    return -first/2, -second/4


def overlaps(f, s):
    a, b = mean_cos(f - s), mean_cos(f + s)
    return (a + b)/2, (a - b)/2


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def project():
    # Integer harmonics are mutually orthogonal. After removing the constant
    # and nuisance harmonics the even and odd polynomial residuals decouple.
    m2 = F(N**2 - 1)/(12*N**2)
    m4 = F((N**2 - 1)*(3*N**2 - 7))/(240*N**4)
    odd, even = zip(*(moments(s) for s in NUISANCE))
    ne = m4 - m2**2 - 2*dot(even, even)
    no = m2 - 2*dot(odd, odd)
    assert ne > 0 and no > 0
    target = [moments(k) for k in BINS]
    J = iv.zeros(len(BINS))
    rows = []
    quad = list(nodes())
    assert len(quad) == ORDER
    for j, k in enumerate(BINS):
        for offset, weight in quad:
            f = k + offset
            t1, t2 = moments(f)
            cc, ss = zip(*(overlaps(f, s) for s in NUISANCE))
            ce = (t2 - m2*mean_cos(f) - 2*dot(cc, even))/ne
            co = (t1 - 2*dot(ss, odd))/no
            scale = weight*f**(-F(13)/3)
            row = []
            for i, v in enumerate(BINS):
                c, s = overlaps(f, v)
                t, tt = target[i]
                value = 2*((c - ce*tt)**2 + (s - co*t)**2)
                row.append(value)
                J[i, j] += scale*value
            rows.append(row)
    return J, rows


def invert(J):
    size = len(BINS)
    for j in range(size):
        assert J[j, j] > F("1.91")*sum(J[i, j] for i in range(size) if i != j)
    inverse = iv.eye(size)
    for j in range(size):
        pivot = J[j, j]
        assert pivot > 0
        for i in range(size):
            J[j, i] = J[j, i]/pivot
            inverse[j, i] = inverse[j, i]/pivot
        for k in range(size):
            if k == j:
                continue
            q = J[k, j]
            for i in range(size):
                J[k, i] -= q*J[j, i]
                inverse[k, i] -= q*inverse[j, i]
    return inverse


def difference(x):
    return [2*x[i] - x[i-1] - x[i+1] for i in range(1, len(x)-1)]


def main(model):
    mp.dps, iv.dps = 90, 46
    J, rows = project()
    inverse = invert(J)
    mu = [(F(k)/8)**(F(2)/3) for k in BINS]
    d = difference(mu)
    assert all(x > 0 for x in d)
    for i in range(1, len(mu)-1):
        assert (1 + F("0.2"))*(mu[i-1] + mu[i+1]) > 2*mu[i]
    responses = [
        difference([mu[i]*dot([inverse[i, j] for j in range(15)], row)
                    for i in range(15)]) for row in rows
    ]
    assert len(responses) == 360
    pairs = [(i, j) for i, j in combinations(range(13), 2)
             if all(abs(g[i]*d[j] - g[j]*d[i]) > F("1e-15") for g in responses)]
    assert (0, 1) in pairs and len(pairs) == 78
    print("Intervals: 360 nodes, 78 pairs including (5,6), 13 positive margins.")

    # Separate floating-point comparison with the actual forecast design.
    power = (model.R**2).sum(axis=1).reshape(360, 15, 2).mean(2)
    g = -np.diff(power @ model.inv.T, n=2, axis=1)
    for computed, intervals in ((power, rows), (g, responses)):
        centers = np.array([[float(x.mid) for x in row] for row in intervals])
        assert np.max(abs(computed-centers)) < 1e-10*np.max(abs(computed))
    print("Projection and difference comparison passed.")
