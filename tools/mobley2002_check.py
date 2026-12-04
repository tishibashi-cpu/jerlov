"""Mobley et al.'s (2002) Tables 1 to 3: rms differences between phase
functions (DECISIONS.md section 161).

Mobley, Sundman & Boss (2002), "Phase function effects on oceanic light
fields", Appl. Opt. 41, 1035-1050, doi:10.1364/AO.41.001035 (DATA.md
section 52). Eq. (6), with the sine inside the squared brace as it is
set, over 5-90, 90-180 and 5-180 degrees:

    100 [ 1/(psi2 - psi1) int ((b1 - b2) / ((b1 + b2)/2) sin psi)^2 dpsi ]^0.5

and without the sine. The analytic functions: Fournier-Forand (the
package's ``fournier_forand``, n = 1.10, mu = 3.5835), one-term
Henyey-Greenstein (g = 0.9185) and Haltrin's two-term (g1 = 0.9809, the
second term at -g2; section 161). Petzold's average-particle table, and
flat back (it below 90 degrees, 0.0183 / 2 pi above), are reported
beside them with two tables and two interpolations.

    python tools/mobley2002_check.py OUT.csv
"""

from __future__ import annotations

import csv
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from mobley1993_benchmark import TABLE2, TABLE2_MISPRINT  # noqa: E402
from shallow_rrs_mc import average_particle_table  # noqa: E402

import jerlov  # noqa: E402
from jerlov._data import trapezoid  # noqa: E402

FF = jerlov.fournier_forand(refractive_index=1.10, junge_slope=3.5835)
OTHG_G = 0.9185
HALTRIN_G1 = 0.9809
RANGES = ((5.0, 90.0), (90.0, 180.0), (5.0, 180.0))
NAMES = ("Petzold", "Flat back", "FF", "OTHG", "Haltrin")
ANALYTIC = ("FF", "OTHG", "Haltrin")

#: Tables 1 to 3 (pp. 1038-1039), without ad hoc: {range: {(row, column):
#: value}}. The upper-right triangle is without the sine, the lower-left
#: with it; (row, column) here is (first, second) in NAMES order, so the
#: value without the sine is at (first, second) and with it at (second,
#: first).
_PRINTED = {
    (5.0, 90.0): (
        (None, 6.2, 15.9, 18.3, 113.4),
        (6.2, None, 17.3, 19.9, 112.9),
        (9.3, 11.2, None, 28.9, 103.6),
        (7.1, 11.0, 14.4, None, 120.9),
        (84.8, 89.9, 79.4, 88.6, None)),
    (90.0, 180.0): (
        (None, 15.5, 6.4, 26.1, 88.8),
        (12.1, None, 11.7, 34.7, 85.3),
        (3.4, 10.2, None, 27.6, 87.9),
        (9.0, 19.5, 11.4, None, 102.3),
        (50.6, 45.9, 49.1, 56.4, None)),
    (5.0, 180.0): (
        (None, 11.7, 12.0, 23.3, 101.5),
        (9.4, None, 14.5, 28.4, 99.8),
        (7.0, 10.4, None, 28.3, 95.9),
        (8.1, 15.6, 12.9, None, 111.7),
        (69.2, 67.1, 65.4, 73.6, None)),
}


def printed(rng, first: str, second: str, sine: bool) -> float:
    i, j = NAMES.index(first), NAMES.index(second)
    table = _PRINTED[rng]
    return float(table[j][i] if sine else table[i][j])


def hg(psi, g):
    c = np.cos(np.radians(psi))
    return (1 - g * g) / (4 * math.pi * (1 + g * g - 2 * g * c) ** 1.5)


def haltrin_parameters(g1: float = HALTRIN_G1):
    g2 = -0.30614 + 1.0006 * g1 - 0.01826 * g1 ** 2 + 0.03644 * g1 ** 3
    alpha = g2 * (1 + g2) / ((g1 + g2) * (1 + g2 - g1))
    return g2, alpha


def haltrin(psi):
    g2, alpha = haltrin_parameters()
    return alpha * hg(psi, HALTRIN_G1) + (1 - alpha) * hg(psi, -g2)


def othg(psi):
    return hg(psi, OTHG_G)


def ff(psi):
    return np.asarray(FF.phase_function(psi), dtype=float)


def _table2():
    t = np.array(TABLE2, dtype=float)
    k = int(np.argmin(np.abs(t[:, 0] - TABLE2_MISPRINT)))
    t[k, 1] = math.exp(np.interp(math.log(t[k, 0]),
                                 np.log(t[[k - 1, k + 1], 0]),
                                 np.log(t[[k - 1, k + 1], 1])))
    return t[:, 0], t[:, 1]


def _webbook():
    angles, pf = average_particle_table()
    return np.asarray(angles, dtype=float), np.asarray(pf, dtype=float)


def _loglin(angles, values):
    x, y = np.log(angles), np.log(values)
    return lambda psi: np.exp(np.interp(np.log(psi), x, y))


def _spline(angles, values):
    """A natural cubic spline of log beta against log psi."""
    x, y = np.log(angles), np.log(values)
    n, h = len(x), np.diff(x)
    a = np.zeros((n, n))
    r = np.zeros(n)
    a[0, 0] = a[-1, -1] = 1.0
    for i in range(1, n - 1):
        a[i, i - 1], a[i, i], a[i, i + 1] = h[i - 1], 2 * (h[i - 1] + h[i]), h[i]
        r[i] = 3 * ((y[i + 1] - y[i]) / h[i] - (y[i] - y[i - 1]) / h[i - 1])
    c = np.linalg.solve(a, r)
    b = (y[1:] - y[:-1]) / h - h * (2 * c[:-1] + c[1:]) / 3
    d = (c[1:] - c[:-1]) / (3 * h)

    def f(psi):
        t = np.log(psi)
        i = np.clip(np.searchsorted(x, t) - 1, 0, n - 2)
        dx = t - x[i]
        return np.exp(y[i] + b[i] * dx + c[i] * dx ** 2 + d[i] * dx ** 3)
    return f


def petzold_versions():
    """(name, Petzold, flat back) for each table and interpolation."""
    out = []
    for table, (angles, values) in (("1993 Table 2", _table2()),
                                    ("Web Book", _webbook())):
        for how, make in (("log-log linear", _loglin),
                          ("log-log cubic", _spline)):
            p = make(angles, values)
            out.append((f"{table}, {how}", p,
                        lambda psi, p=p: np.where(psi <= 90, p(psi),
                                                  0.0183 / (2 * math.pi))))
    return out


def rms(f1, f2, lo: float, hi: float, sine: bool, n: int = 20001) -> float:
    psi = np.linspace(lo, hi, n)
    r = np.radians(psi)
    b1, b2 = f1(psi), f2(psi)
    d = (b1 - b2) / ((b1 + b2) / 2)
    if sine:
        d = d * np.sin(r)
    return 100 * math.sqrt(float(trapezoid(d * d, r)) / (r[-1] - r[0]))


def backscatter(f) -> float:
    psi = np.linspace(1e-4, 180.0, 400001)
    r = np.radians(psi)
    w = 2 * math.pi * np.sin(r) * f(psi)
    back = psi >= 90.0
    return float(trapezoid(w[back], r[back]) / trapezoid(w, r))


def rows() -> list[dict]:
    functions = {"FF": ff, "OTHG": othg, "Haltrin": haltrin}
    out = []
    for rng in RANGES:
        for i, first in enumerate(ANALYTIC):
            for second in ANALYTIC[i + 1:]:
                for sine in (False, True):
                    out.append(dict(
                        range=f"{rng[0]:g}-{rng[1]:g}", first=first,
                        second=second, sine=int(sine), petzold="",
                        computed=f"{rms(functions[first], functions[second], *rng, sine):.2f}",
                        printed=printed(rng, first, second, sine)))
        for version, p, flat in petzold_versions():
            pairs = [("Petzold", "Flat back", p, flat)]
            pairs += [("Petzold", s, p, functions[s]) for s in ANALYTIC]
            pairs += [("Flat back", s, flat, functions[s]) for s in ANALYTIC]
            for first, second, f1, f2 in pairs:
                for sine in (False, True):
                    out.append(dict(
                        range=f"{rng[0]:g}-{rng[1]:g}", first=first,
                        second=second, sine=int(sine), petzold=version,
                        computed=f"{rms(f1, f2, *rng, sine):.2f}",
                        printed=printed(rng, first, second, sine)))
    return out


def main(path: str) -> None:
    table = rows()
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(table[0]),
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
