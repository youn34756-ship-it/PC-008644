"""Deterministic PC-8644 checks, including the published forecast table."""
import csv
from decimal import Decimal, ROUND_HALF_UP
from itertools import product
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O so all checks are active.")

import forecast
from scipy.stats import beta
from checks import critical, grid, arrays_check

ROOT = Path(__file__).resolve().parent


def read_scenario(index, rate, toa, regime):
    path = ROOT / "results" / f"run{index}.csv"
    with path.open(encoding="utf-8", newline="") as src:
        rows = list(csv.DictReader(src))
    expected = set(product(("calibrated", "cross"),
                           ("single", "scan", "energy", "combined"),
                           forecast.eta_grid))
    values = {}
    for row in rows:
        key = (row["estimator"], row["test"], float(row["smooth_fraction"]))
        assert key in expected, (path, key)
        expected.remove(key)
        assert (float(row["rate"]), int(row["toa_ns"]), row["regime"]) == (rate, toa, regime)
        n = int(row["n"])
        assert n == 12000
        for col, prefix in (("fpr", "fpr_"), ("power", "")):
            value = float(row[col])
            hits = round(n*value)
            assert 0 < hits < n and abs(hits - n*value) < 1e-8
            lo = beta.ppf(.025, hits, n - hits + 1)
            hi = beta.ppf(.975, hits + 1, n - hits)
            assert abs(lo - float(row[prefix+"lo"])) < 1e-11
            assert abs(hi - float(row[prefix+"hi"])) < 1e-11
        values[key] = row
    assert len(rows) == 56 and not expected
    return values


def tables():
    designs = [(.35, 100, "fixed"), (2, 100, "fixed"), (.35, 400, "fixed"),
               (.35, 100, "add"), (.35, 100, "uncertain")]
    results = [read_scenario(i, *d) for i, d in enumerate(designs)]
    proof = (ROOT / "Proof.md").read_text(encoding="utf-8")
    lines = [line for line in proof.splitlines() if line.startswith("|") and line.count("|") == 9]
    assert len(lines) == 8
    for i, line in enumerate(lines[2:]):
        mode = "cross" if i == 5 else "calibrated"
        values = results[0 if i == 5 else i]
        for e, printed in zip(forecast.eta_grid, line.split("|")[2:-1], strict=True):
            row = values[mode, "energy", e]
            k = round(float(row["power"])*12000)
            exact = (Decimal(k)/12000).quantize(Decimal(".0001"), rounding=ROUND_HALF_UP)
            assert exact == Decimal(printed), (i, e, printed, exact)
    overview = (ROOT / "README.md").read_text(encoding="utf-8")
    for i in (3, 0):
        line, = [s for s in overview.splitlines() if s.startswith("|") and f"run{i}.csv" in s]
        for e, printed in zip(forecast.eta_grid, line.split("|")[2:-1], strict=True):
            row = results[i]["calibrated", "energy", e]
            k = round(float(row["power"])*12000)
            exact = (Decimal(k)/120).quantize(Decimal(".01"), rounding=ROUND_HALF_UP)
            assert exact == Decimal(printed.strip().removesuffix("%")), (i, e, printed, exact)
    focus = results[3]["calibrated", "energy", .5]
    assert round(float(focus["power"])*12000) == 7059
    assert round(float(focus["fpr"])*12000) == 619
    print("Verified 280 rows, 560 intervals, 42 main table entries, 14 overview percentages and the additive example.")


if __name__ == "__main__":
    tables()
    grid.main(forecast)
    critical.main()
    arrays_check.main()
    print("All deterministic checks passed.")
