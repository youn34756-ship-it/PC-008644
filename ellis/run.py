"""Run the PC-8644 source check. All paths are relative to this script by default."""
import argparse
import csv
from pathlib import Path
import tempfile

import numpy as np

from sources import hd, method, original
from probability import Density, grid, individual, margin, solve

ROOT = Path(__file__).resolve().parent
FRACTIONS = (0., .1, .25, .5, .75, .9, .95, 1.)
DIAGNOSTIC = "fig6_displayed"
REFERENCE = "fig1_mean"
N = 512


def save(out, name, header, rows):
    with (out / (name+".csv")).open("w", newline="", encoding="utf-8") as fp:
        w = csv.writer(fp, lineterminator="\n")
        w.writerow(header.split())
        for row in rows:
            w.writerow([f"{x:.10g}" if isinstance(x, (float, np.floating)) else x for x in row])


def compute(cache, out):
    out.mkdir(parents=True, exist_ok=True)
    freq, curves, mean = method(cache)
    published, ng_old, shapes = original(cache, freq)
    model = [Density(*curve) for curve in curves]
    posterior = [Density(*curve) for curve in hd(cache, freq)]
    shown = np.array([d.mean for d in model])
    areas = np.array([d.area for d in model])
    assert np.max(abs(areas-1)) < .005
    # Same frequency-width convention as Eq. (11), f_j=j/T.
    width = np.log1p(1/np.arange(1, 15))
    save(out, "bins", "bin f_nHz fig6_area fig6_mean_visible fig1_mean dlogf",
         zip(range(1, 15), freq, areas, shown, mean, width))
    print(f"Fig. 6 areas before normalization: {areas.min():.6f} to {areas.max():.6f}")
    print(f"Band means, visible / Fig. 1: {width@shown/(width@mean):.6f}")

    cells = grid(model, N)
    baseline = solve(cells, np.zeros(12))
    predictions = []
    for densities in (model, posterior):
        prob = individual(densities, 1024)
        diff = np.max(abs(prob-individual(densities, 512)))
        print(f"Max change in single-bin probability from 512 to 1024: {diff:.8g}")
        assert diff < .0002
        predictions.append(prob)
    calc, ng_new = predictions
    assert np.all((baseline[0, :12] <= calc) & (calc <= baseline[2, :12]))
    save(out, "comparison", "bin f_nHz fig2_SMBH eq6_fig6 difference fig2_NG15 eq6_HD_v2",
         zip(range(2, 14), freq[1:-1], published, calc, calc-published, ng_old, ng_new))
    print(f"Fig. 2 SMBH sum: {published.sum():.6f}, product(1-P): {np.prod(1-published):.6f}")
    print(f"Eq. (6) Fig. 6 sum: {calc.sum():.6f}, product(1-P): {np.prod(1-calc):.6f}")
    print(f"Difference: {min(calc-published):.6f} to {max(calc-published):.6f}")
    print(f"Bin 8 HD v2 posterior: {ng_new[6]:.6f}")
    print(f"Overlapping events, no spike, model only: {1-baseline[1,-1]:.8g}")

    # Fixed binary population plus a smooth addition. No adjustment to match Fig. 2.
    rows, singles = [], []
    for name, shape in shapes.items():
        smooth = shape / (width @ shape)
        assert np.all(margin(smooth) > 0)
        for reference, ref in ((REFERENCE, mean), (DIAGNOSTIC, shown)):
            b = width @ ref
            last = np.full((3, 14), np.inf)
            for eta in FRACTIONS:
                if eta == 0:
                    ans = baseline
                elif eta == 1:
                    ans = np.zeros_like(baseline)
                else:
                    shift = eta/(1-eta)*b*margin(smooth)
                    ans = solve(cells, shift)
                assert np.all(ans <= last+1e-12)
                last = ans
                if eta == .5:
                    print(f"{name} {reference} at 50%: E[K]={ans[1,-2]:.5f}, "
                          f"P(any)={ans[1,-1]:.6f} in [{ans[0,-1]:.6f},{ans[2,-1]:.6f}]")
                rows.append([reference, name, eta, *ans[:, -2], *ans[:, -1]])
                singles.extend([reference, name, eta, j, freq[j-1], *ans[:, j-2]]
                               for j in range(2, 14))
    save(out, "dilution", "reference shape eta count_lo count_mid count_hi any_lo any_mid any_hi", rows)
    save(out, "single", "reference shape eta bin f_nHz p_lo p_mid p_hi", singles)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", type=Path, default=Path(tempfile.gettempdir())/"pc8644-inputs")
    parser.add_argument("--out", type=Path, default=ROOT/"results")
    args = parser.parse_args()
    compute(args.cache, args.out)
