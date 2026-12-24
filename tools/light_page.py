"""The runs behind docs/pages/light.html: the light in clear water with a
chlorophyll peak at a chosen depth, under a chosen sun and wind. DECISIONS.md
section 208.

    python tools/light_page.py run [PROCESSES]   # writes or completes runs.csv
    python tools/light_page.py between           # the check of PAR

The water is that of examples/chlorophyll_profile.py. Each row is one run at
one wavelength: Ed and Eu, over Ed just above the surface, at DEPTHS, and
their standard errors relative to them.
"""

from __future__ import annotations

import csv
import itertools
import math
import pathlib
import runpy

import numpy as np

import jerlov

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "examples" / "data" / "light_page"

SUNS = ("30", "60", "80", "overcast")
WINDS = ("flat", "5", "10")
PEAKS = ("none", "10", "30", "50", "70")
WAVELENGTHS = tuple(range(400, 701, 25))
#: The check of PAR: the wavelengths between, for two cases.
BETWEEN = tuple(range(412, 701, 25))
BETWEEN_CASES = (("30", "flat", "none"), ("30", "flat", "50"))
DEPTHS = (1.0, *(10.0 * i for i in range(1, 11)))
PHOTONS, BATCHES, SEED = 4_000, 10, 208_000
LAYER_M = 5.0
KEYS = ("sun", "wind", "peak", "nm")
FIELDS = (*KEYS, *(f"{q}_{z:g}" for q in ("ed", "eu", "ed_se", "eu_se")
                   for z in DEPTHS))


def example():
    return runpy.run_path(str(ROOT / "examples" / "chlorophyll_profile.py"),
                          run_name="chlorophyll_profile")


def layers(peak, nm):
    """The example's layers at a wavelength."""
    made = example()
    made["layer"].__globals__["WAVELENGTH"] = float(nm)
    if peak == "none":
        return [made["layer"](0.0, made["BACKGROUND"])]
    return made["cut"](float(peak), LAYER_M)


def field(sun, wind, peak, nm, seed):
    return jerlov.monte_carlo_layered_light_field(
        layers(peak, nm), float(nm), salinity_psu=35.0, cut_deg=1.0,
        refractive_index=1.34,
        sun_zenith_deg=None if sun == "overcast" else float(sun),
        depth_m=math.inf, bottom_albedo=None, depths_m=DEPTHS, slab_m=1.0,
        zenith_step_deg=30.0, azimuth_step_deg=90.0, photons=PHOTONS,
        batches=BATCHES, seed=seed,
        wind="flat" if wind == "flat" else float(wind),
        surface_facets=None if wind == "flat" else "all")


def row(case):
    """One run as a row. A standard error is left empty where no photon
    came."""
    sun, wind, peak, nm, seed = case
    f = field(sun, wind, peak, nm, seed)
    out = {"sun": sun, "wind": wind, "peak": peak, "nm": str(nm)}
    for q, batches in (("ed", f.batch_ed), ("eu", f.batch_eu)):
        b = np.asarray(batches, dtype=float)
        mean = b.mean(axis=0)
        se = b.std(axis=0, ddof=1) / math.sqrt(len(b))
        for z, m, s in zip(DEPTHS, mean, se, strict=True):
            out[f"{q}_{z:g}"] = f"{m:.5g}"
            out[f"{q}_se_{z:g}"] = f"{s / m:.2g}" if m > 0 else ""
    return out


def cases(wavelengths=WAVELENGTHS, chosen=None):
    """Every case with a seed of its own, batches apart."""
    chosen = chosen or list(itertools.product(SUNS, WINDS, PEAKS))
    first = SEED if wavelengths is WAVELENGTHS else SEED + 100_000
    return [(*c, nm, first + 100 * k) for k, (c, nm) in enumerate(
        itertools.product(chosen, wavelengths))]


def read(name="runs.csv"):
    path = DATA / name
    if not path.exists():
        return {}
    with open(path, newline="") as handle:
        return {tuple(r[k] for k in KEYS): r for r in csv.DictReader(handle)}


def write(name, rows):
    DATA.mkdir(parents=True, exist_ok=True)
    with open(DATA / name, "w", newline="") as handle:
        out = csv.DictWriter(handle, FIELDS, lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def complete(name, todo, processes=1):
    """Run what is not in the file yet, keeping it as it goes."""
    import concurrent.futures as cf
    done = read(name)
    order = [(*c[:3], str(c[3])) for c in todo]
    left = [c for c, key in zip(todo, order, strict=True) if key not in done]
    with cf.ProcessPoolExecutor(processes) as pool:
        for k, r in enumerate(pool.map(row, left), 1):
            done[tuple(r[key] for key in KEYS)] = r
            if k % 20 == 0 or k == len(left):
                write(name, [done[key] for key in order if key in done])
                print(f"{k} of {len(left)}", flush=True)


def main(argv):
    if argv[:1] == ["run"]:
        complete("runs.csv", cases(), int(argv[1]) if argv[1:] else 1)
    elif argv == ["between"]:
        complete("between.csv", cases(BETWEEN, BETWEEN_CASES))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    import sys
    main(sys.argv[1:])
