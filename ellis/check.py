"""Small exhaustive test, independent integration and a posterior dependence check."""
import argparse
import csv
import itertools
from pathlib import Path
import tempfile

import numpy as np

from probability import Density, grid, margin, transfer
from sources import method, original, hd
from run import ROOT, REFERENCE


def check_discrete(ds):
    # Six real marginals, four overlapping events. Enumerate all 5^6 cell choices.
    g = grid(ds[:6], 5)
    idx = np.array(list(itertools.product(range(5), repeat=6)))
    shift = np.zeros(4)
    for center, edge in [(g[0], g[2]), (g[1], g[1]), (g[2], g[0])]:
        c = center[np.arange(6), idx]
        e = edge[np.arange(6), idx]
        event = 2*c[:, 1:-1] > 1.2*(e[:, :-2]+e[:, 2:])
        p, union = transfer(center, edge, shift)
        np.testing.assert_allclose(p, event.mean(axis=0), atol=1e-12)
        assert abs(union-event.any(axis=1).mean()) < 1e-12
    print("All 15,625 overlapping cell assignments checked at both endpoints and the midpoint.")


def posterior_bounds(ds):
    # Intersection bound for a witness rectangle. Does not assume bin independence.
    left, center, right = ds[6:9]
    q = np.arange(1025)/1024
    l, r = left.quantile(q), right.quantile(q)
    a, b = left.cdf(l), right.cdf(r)
    z = center.cdf(.6*(l[:, None]+r[None, :]))
    lo = (a[:, None]+b[None, :]-1-z).max()
    hi = (a[:, None]+b[None, :]+1-z).min()
    print(f"HD v2 bin 8, conservative bounds for any coupling: [{max(0,lo):.6f},{min(1,hi):.6f}]")
    return lo, hi


def check_samples(curves, mean, shapes, out):
    # Independent CDF implementation, dense trapezoids on the published axes.
    tables = []
    for x, y in curves:
        u = np.linspace(x[0], x[-1], 65537)
        v = 10**np.interp(u, x, y)
        a = np.r_[0., np.cumsum(v[:-1]+v[1:])]
        tables.append((a/a[-1], u))
    width = np.log1p(1/np.arange(1, 15))
    shifts = []
    with (out/"dilution.csv").open(encoding="utf8") as f:
        for row in csv.DictReader(f):
            if row["reference"] != REFERENCE or float(row["eta"]) != .5:
                continue
            s = shapes[row["shape"]]
            added = s * ((width @ mean)/(width @ s))
            shifts.append((row, added))
    assert len(shifts) == 6
    # These sampling settings control only the check, not any physical parameters.
    rng = np.random.default_rng(8644)
    hit = np.zeros(12)
    combined = np.zeros((6, 2))
    n = 1_000_000
    for _ in range(n//10000):
        x = np.array([10**np.interp(rng.random(10000), c, u) for c, u in tables])
        hit += (margin(x) < 0).sum(axis=1)
        for i, (_, added) in enumerate(shifts):
            y = x+added[:, None]
            flags = 2*y[1:-1] > 1.2*(y[:-2]+y[2:])
            combined[i] += [flags.sum(), flags.any(axis=0).sum()]
    with (out/"comparison.csv").open(encoding="utf8") as f:
        rows = list(csv.DictReader(f))
    ref = np.array([float(row["eq6_fig6"]) for row in rows])
    ref_mix = np.array([[float(row["count_mid"]), float(row["any_mid"])]
                        for row, _ in shifts])
    e1 = np.max(abs(hit/n-ref))
    e2, e3 = np.max(abs(combined/n-ref_mix), axis=0)
    print(f"1,000,000 draws, max deviations: single {e1:.6f}, count {e2:.6f}, any {e3:.6f}")
    assert e1 < .003 and e2 < .012 and e3 < .002
    return float(rows[6]["eq6_HD_v2"])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", type=Path, default=Path(tempfile.gettempdir())/"pc8644-inputs")
    ap.add_argument("--out", type=Path, default=ROOT/"results")
    args = ap.parse_args()
    freq, curves, mean = method(args.cache)
    _, _, shapes = original(args.cache, freq)
    ds = [Density(*c) for c in curves]
    obs = [Density(*c) for c in hd(args.cache, freq)]
    q = np.linspace(.0001, .9999, 1001)
    for d in ds+obs:
        np.testing.assert_allclose(d.cdf(d.quantile(q)), q, atol=1e-10)
    check_discrete(ds)
    low, high = posterior_bounds(obs)
    posterior = check_samples(curves, mean, shapes, args.out)
    assert low <= posterior <= high
    print("Checks passed for the reconstructed curves.")
