"""Read the authors' plotted paths and the released NANOGrav HD marginals.

No source population, timing array or fit parameters are generated here.
"""
from __future__ import annotations

import hashlib
import io
from pathlib import Path
import re
import urllib.request
import zipfile

import numpy as np
import pymupdf

INPUTS = {
    "2306.17021v4": (
        "https://arxiv.org/pdf/2306.17021v4",
        "d04b4af60c00ea8fea15d4a39809179b57b9115ac589ab086b5e2c9dd127356e"),
    "2308.08546v2": (
        "https://arxiv.org/pdf/2308.08546v2",
        "4efb143d4472b5c8f6cf0a6a89d375759d38a0436416b9625e2407a43eb71f6d"),
    "21844115": (
        "https://zenodo.org/records/21844115/files/ceffyl_data.zip?download=1",
        "9784c9d047f437a138bb8ede41b6a93aa87d530e9557f7225617df4cb82068a5"),
}
NAMES = ("cosmic_superstrings", "phase_transition", "domain_walls",
         "audible_axions", "first_order_GWs", "scalar_induced_GWs")


def source(cache: Path, key: str) -> bytes:
    url, digest = INPUTS[key]
    name = cache / ("PC8644-" + key + (".zip" if key.isdigit() else ".pdf"))
    if name.is_file():
        data = name.read_bytes()
    else:
        request = urllib.request.Request(url, headers={"User-Agent": "PC8644-reproduction/1"})
        with urllib.request.urlopen(request, timeout=70) as response:
            data = response.read()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"Unrecognized input {name}. Check the version and URL {url}")
    if not name.is_file():
        cache.mkdir(parents=True, exist_ok=True)
        name.write_bytes(data)
    return data


def points(g):
    lines = g["items"]
    assert all(item[0] == "l" for item in lines)
    assert all(a[2] == b[1] for a, b in zip(lines, lines[1:]))
    return np.array([item[1] for item in lines] + [lines[-1][2]]).T


def height(paths, bottom, y, base, span):
    """Interpolate the *axis coordinate* by the two horizontal frame lines."""
    y0 = paths[bottom]["rect"].y0
    y1 = paths[bottom+2]["rect"].y0
    assert y1 < y0 and paths[bottom]["rect"].height == 0
    return base + span * (y0-y) / (y0-y1)


def method(cache):
    with pymupdf.open(stream=source(cache, "2306.17021v4"), filetype="pdf") as doc:
        fig6 = doc[8].get_drawings()
        fig1 = doc[2].get_drawings()
        freq = np.array([float(f) for f in re.findall(
            r"=\s*([0-9.]+)\s*nHz", doc[8].get_text())])
    # Figure 1, solid environmental mean. Its 14 vertices are at f_j = j f_1.
    xm, ym = points(fig1[87])
    assert len(xm) == len(freq) == 14 and fig1[87]["dashes"] == "[] 0"
    np.testing.assert_allclose(2**((xm-xm[0])/(xm[1]-xm[0])), np.arange(1, 15), atol=.003)
    mean = 10**height(fig1, 93, ym, -10, 3)

    # Figure 6, green paths only. Panel positions vary slightly from row to row.
    curves = []
    for j, path in enumerate(fig6):
        if not np.allclose(path["color"] or (0, 0, 0), (.43, .7, .5027), atol=.0001):
            continue
        box = next(k for k in range(j+1, j+12) if
                   fig6[k]["rect"].width > 65 and fig6[k]["rect"].height == 0)
        ax = fig6[box]["rect"]
        x, y = points(path)
        assert np.all(np.diff(x) >= 0)
        # Keep the last ordinate at a vertical segment on the left boundary.
        # A single abscissa has zero probability mass.
        assert np.all(x[:-1][np.diff(x) == 0] == x[0])
        keep = np.r_[np.diff(x) > 0, True]
        u = -11 + 6*(x[keep]-ax.x0)/ax.width
        log_pdf = height(fig6, box, y[keep], -4, 5)
        curves.append((u, log_pdf))
    assert len(curves) == 14
    return freq, curves, mean


def original(cache, freq):
    with pymupdf.open(stream=source(cache, "2308.08546v2"), filetype="pdf") as doc:
        fig2 = doc[2].get_drawings()
        fig16 = doc[11].get_drawings()
    # Figure 2, symbols on both lines at bins 2,...,13.
    x5, x25 = [fig2[j]["rect"].x0 for j in (9, 29)]
    values = []
    for line in (1, 0):  # SMBH first, NG15 second
        x, y = points(fig2[line])
        np.testing.assert_allclose(5 + 20*(x-x5)/(x25-x5), freq[1:-1], atol=.006)
        values.append(height(fig2, 4, y, 0, 1))
    # Figure 16, use the centers of the 14 violins as interpolation coordinates.
    # Both axes are logarithmic. Only the relative shape of each line is used.
    centers = np.array([g["items"][0][1].x for g in fig16[20:34]])
    x2, x20 = (fig16[j]["rect"].x0 for j in (45, 46))
    np.testing.assert_allclose(2*10**((centers-x2)/(x20-x2)), freq, atol=.01)
    shapes = {}
    for i, name in enumerate(NAMES):
        x, y = points(fig16[i])
        assert x[0] <= centers[0] < centers[-1] <= x[-1] and np.all(np.diff(x) > 0)
        np.testing.assert_allclose(points(fig16[i+34]), (x, y))
        shapes[name] = 10**height(fig16, 40, np.interp(centers, x, y), -11, 5)
    return *values, shapes


def hd(cache, freq):
    """Read only numeric arrays, including the release's space after 'ceffyl'."""
    with zipfile.ZipFile(io.BytesIO(source(cache, "21844115"))) as z:
        def read(key):
            paths = [n for n in z.namelist() if n.split("/")[-2].strip() == "30f_fs{hd}_ceffyl"
                     and n.endswith("/" + key + ".npy")]
            assert len(paths) == 1
            return np.load(io.BytesIO(z.read(paths[0])), allow_pickle=False)
        rho = read("log10rhogrid")
        p = np.exp(read("density")[0, :14])
        f = read("freqs")[:14]
    np.testing.assert_allclose(f*1e9, freq, atol=.006)
    np.testing.assert_allclose(np.trapezoid(p, rho, axis=1), 1, atol=.0001)
    # All frequency-independent factors cancel in Eqs. (7)-(8).
    u = 2*rho[None, :] + 5*np.log10(f[:, None]/f[0])
    return [(x, np.log10(y/2)) for x, y in zip(u, p)]
