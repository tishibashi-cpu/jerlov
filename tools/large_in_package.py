"""Whether the large soft particles go into the package, DECISIONS.md
sections 198 and 199.

    python tools/large_in_package.py share     # what the size limit cuts off
    python tools/large_in_package.py spheres   # spheres in place of spheroids
    python tools/large_in_package.py laws      # the same over a law of sizes
    python tools/large_in_package.py wave_laws # and beyond the limit
    python tools/large_in_package.py cost      # hours for a size distribution

Rows go to examples/data/large/package_*.csv.

This is a tool for the checks, not part of the package.
"""

from __future__ import annotations

import concurrent.futures as cf
import csv
import math

import numpy as np

import forward_wave
import pgoh
import tmatrix
import volume_wave

DATA = volume_wave.DATA
WAVELENGTH, WATER = 550.0, 1.34                # nm in vacuum, index
K = 2 * math.pi * WATER / (WAVELENGTH * 1e-3)  # per micrometre
INDICES = (1.02, 1.05, 1.05 + 0.005j)
SLOPES = (3.5, 4.0, 4.5)
LIMITS = (40.0, 100.0, 250.0)
PER_E = 32                                     # the package's sizes per e


def area_radius(eps):
    """The radius of the sphere of equal mean projected area (a quarter of
    the surface, Cauchy) over that of equal volume."""
    a, b = eps ** (1 / 3), eps ** (-2 / 3)
    if eps == 1:
        return 1.0
    if a > b:
        e = math.sqrt(1 - (b / a) ** 2)
        s = 2 * math.pi * a * a * (1 + (1 - e * e) / e * math.atanh(e))
    else:
        e = math.sqrt(1 - (a / b) ** 2)
        s = 2 * math.pi * a * a * (1 + b / (a * e) * math.asin(e))
    return math.sqrt(s / (4 * math.pi))


def _sphere(job):
    """C_sca and its backscattered part of one sphere."""
    import mie
    x, m = job
    mu, w = (np.asarray(v) for v in tmatrix.gauss_legendre(int(1.2 * x + 40)))
    mu, w = (mu - 1) / 2, w / 2                # the back half
    r = mie.sphere(x, complex(m).conjugate(), mu)
    f = (abs(r["s1"]) ** 2 + abs(r["s2"]) ** 2) / 2
    return r["qsca"] * math.pi * x * x, 2 * math.pi * float(np.sum(w * f))


def share_rows(per_e=200, r=(0.05, 50.0), workers=4):
    """What spheres beyond each limit give of the scattering and of the
    backscattering under Junge's law."""
    lo, hi = (math.log(K * v) for v in r)
    n = int((hi - lo) * per_e)
    ln = lo + (np.arange(n) + 0.5) * (hi - lo) / n
    x = np.exp(ln)
    rows = []
    with cf.ProcessPoolExecutor(workers) as pool:
        for m in INDICES:
            c = np.array(list(pool.map(_sphere, [(v, m) for v in x],
                                       chunksize=16)))
            for slope in SLOPES:
                each = c * (x ** (1 - slope))[:, None]
                row = {"m": pgoh._index_text(m), "slope": f"{slope:g}"}
                for limit in LIMITS:
                    part = each[x > limit].sum(axis=0) / each.sum(axis=0)
                    row[f"scattering_{limit:g}"] = f"{part[0]:.4f}"
                    row[f"back_{limit:g}"] = f"{part[1]:.4f}"
                rows.append(row)
    return rows


SAME = {"volume": lambda eps: 1.0, "area": area_radius}


def sphere_rows():
    """Spheres in place of random spheroids of one size, against the T
    matrix."""
    with open(DATA / "tmatrix.csv") as fh:
        refs = list(csv.DictReader(fh))
    rows = []
    for ref in refs:
        exact = forward_wave.read_reference(ref)
        eps, x_v, c = float(ref["a_over_b"]), float(ref["x_v"]), exact["csca"]
        want = np.array([exact["cext"], c, c, c * exact["g"],
                         c * exact["back"]])
        for same, scale in SAME.items():
            got = [volume_wave.lorenz_mie(x_v * scale(eps) * (1 + d), 1.05)
                   for d in pgoh.SPREAD]
            tool, bands = (sum(v) / len(got) for v in zip(*got, strict=True))
            rows.append(forward_wave._bands(pgoh._compared(
                {"x_v": ref["x_v"], "a_over_b": ref["a_over_b"],
                 "same": same}, tool, want), bands,
                c * np.array(exact["bands"])))
    return rows


def _law(job):
    """Junge's law of slope 4 between two size parameters, by the package's
    spheroids or its spheres: C_ext, g, the backscattered fraction and the
    light in each of BANDS."""
    import jerlov
    eps, same, lo, hi = job
    scale = SAME[same](eps) if same else 1.0
    law = {"slope": 4.0, "r_min_um": lo / K * scale,
           "r_max_um": hi / K * scale, "refractive_index": 1.05,
           "medium_refractive_index": WATER}
    r = (jerlov.mie_junge(WAVELENGTH, **law) if same else
         jerlov.spheroid_junge(WAVELENGTH, aspect_ratio=eps, **law))
    done = np.array([r.cumulative(v) for v in volume_wave.BANDS])
    return (r.extinction_cross_section_um2, r.asymmetry_factor,
            r.backscatter_ratio, np.diff(done))


def law_rows(shapes=(0.5, 2.0, 3.0), sizes=(20.0, 30.0), workers=3):
    jobs = [(eps, same, *sizes) for same in ("", *SAME) for eps in shapes]
    with cf.ProcessPoolExecutor(workers) as pool:
        got = dict(zip(jobs, pool.map(_law, jobs), strict=True))
    rows = []
    for eps in shapes:
        c0, g0, b0, bands0 = got[(eps, "", *sizes)]
        for same in SAME:
            c, g, b, bands = got[(eps, same, *sizes)]
            row = {"x_v": f"{sizes[0]:g}-{sizes[1]:g}", "a_over_b": f"{eps:g}",
                   "same": same, "rel_cext": f"{c / c0 - 1:.3e}",
                   "rel_one_minus_g": f"{(1 - g) / (1 - g0) - 1:.3e}",
                   "back_spheroids": f"{b0:.4e}",
                   "rel_back": f"{b / b0 - 1:.3e}"}
            rows.append(forward_wave._bands(row, bands, bands0))
    return rows


def _wave_size(job):
    eps, x, tilts = job
    return forward_wave.random_orientation(eps, x, 1.05, tilts)["cext"]


def wave_law_rows(shapes=(0.5, 2.0, 3.0), sizes=(40.0, 100.0), per_e=16,
                  tilts=24, workers=4):
    """C_ext of the same law beyond the limit, spheres against spheroids by
    the one-way wave (within 0.2 percent of the T matrix, section 195)."""
    lo, hi = (math.log(v) for v in sizes)
    n = math.ceil((hi - lo) * per_e)
    t, w = (np.asarray(v) for v in tmatrix.gauss_legendre(n))
    x = np.exp((lo + hi) / 2 + t * (hi - lo) / 2)
    w = w * x ** -3.0                          # r^-4 dr, dr = r d ln r
    jobs = [(eps, float(v), tilts) for eps in shapes for v in x]
    jobs.sort(key=lambda j: -j[1])
    with cf.ProcessPoolExecutor(workers) as pool:
        got = dict(zip(jobs, pool.map(_wave_size, jobs), strict=True))
    rows = []
    for eps in shapes:
        c0 = sum(wi * got[(eps, float(v), tilts)]
                 for v, wi in zip(x, w, strict=True)) / w.sum() / K ** 2
        for same in SAME:
            c = _law((eps, same, *sizes))[0]
            rows.append({"x_v": f"{sizes[0]:g}-{sizes[1]:g}",
                         "a_over_b": f"{eps:g}", "same": same, "sizes": n,
                         "cext_wave": f"{c0:.6g}",
                         "rel_cext": f"{c / c0 - 1:.3e}"})
    return rows


def cost_rows(limit=40.0, tops=(100.0, 250.0)):
    """Hours for one shape and index (m = 1.05) over sizes from the present
    limit, from the stored times of random spheroids of a / b = 2 at 60
    and 100 (24 tilts) and the power law through them."""
    rows = []
    for method, name in (("wave", "spheroids.csv"),
                         ("volume", "volume_spheroids.csv")):
        with open(DATA / name) as fh:
            t = {r["x_v"]: float(r["seconds"]) for r in csv.DictReader(fh)
                 if r["a_over_b"] == "2" and r.get("form", "wave") == "wave"}
        power = math.log(t["100"] / t["60"]) / math.log(100 / 60)
        for top in tops:
            n = math.ceil(PER_E * math.log(top / limit))
            x = limit * (top / limit) ** ((np.arange(n) + 0.5) / n)
            hours = float(np.sum(t["100"] * (x / 100) ** power)) / 3600
            rows.append({"method": method, "from": f"{limit:g}",
                         "to": f"{top:g}", "sizes": n,
                         "power": f"{power:.2f}", "hours": f"{hours:.3g}"})
    return rows


WHAT = {"share": share_rows, "spheres": sphere_rows, "laws": law_rows,
        "wave_laws": wave_law_rows, "cost": cost_rows}


if __name__ == "__main__":
    import sys
    if len(sys.argv) != 2 or sys.argv[1] not in WHAT:
        raise SystemExit(__doc__)
    found = WHAT[sys.argv[1]]()
    pgoh._write(DATA / f"package_{sys.argv[1]}.csv", found)
    for one in found:
        print(one)
