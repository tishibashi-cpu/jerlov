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
import functools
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


# -- PAR (DECISIONS.md section 208) -------------------------------------------

FINE = np.arange(400, 701)
#: Fewer photons than this relative standard error needs, and the light is
#: continued from the depth above.
TRUSTED = 0.1


@functools.lru_cache
def photons():
    """Sunlight's photons by nanometre, a clear sky with the sun at 30
    degrees, in relative units."""
    sky = jerlov.gregg1990_irradiance(
        FINE, sun_zenith_deg=30.0, visibility_km=15.0, day_of_year=172,
        pressure_hpa=1013.25, air_mass_type=1, relative_humidity=80.0,
        precipitable_water_cm=1.5, wind_speed_24h=3.0, wind_speed=5.0,
        ozone_du=300.0).above
    return np.asarray(sky, dtype=float) * FINE


@functools.lru_cache
def absorbed(peak, wavelengths):
    """The water's absorption summed from the surface to DEPTHS, by
    wavelength (rows) and depth."""
    nm = np.asarray(wavelengths, dtype=float)
    made = example()
    if peak == "none":
        tops, chl = [0.0], [made["BACKGROUND"]]
    else:
        tops = list(np.arange(0.0, made["CUT_M"], LAYER_M))
        chl = [float(made["chlorophyll"](
            top + (np.arange(50) + 0.5) * LAYER_M / 50, float(peak)).mean())
            for top in tops]
        tops, chl = [*tops, made["CUT_M"]], [*chl, made["BACKGROUND"]]
    aw = np.asarray(jerlov.pure_water_absorption_table(nm, source="pope1997"))
    out = aw[:, None] * np.array(DEPTHS)
    for top, below, c in zip(tops, [*tops[1:], math.inf], chl, strict=True):
        aph = np.asarray(jerlov.bricaud1995_aph(nm, chlorophyll_mg_m3=c))
        inside = np.clip(np.array(DEPTHS), top, below) - top
        out = out + aph[:, None] * inside
    return out


def spectra(rows, case, wavelengths=WAVELENGTHS, q="ed"):
    """Ed (or Eu) of a case by wavelength and depth, and the relative
    standard errors, infinite where no photon came."""
    found = [rows[(*case, str(nm))] for nm in wavelengths]
    value = np.array([[float(r[f"{q}_{z:g}"]) for z in DEPTHS] for r in found])
    se = np.array([[float(r[f"{q}_se_{z:g}"] or "inf") for z in DEPTHS]
                   for r in found])
    return value, se


def par(rows, case, wavelengths=WAVELENGTHS):
    """PAR over PAR just above the surface at DEPTHS, and its relative
    standard error."""
    ed, se = spectra(rows, case, wavelengths)
    peak = case[2]
    coarse, fine = absorbed(peak, wavelengths), absorbed(peak, tuple(FINE))
    # to 1 m: what is left over exp(-absorption), nearly the same at every
    # wavelength; from there on: attenuation over absorption
    start = ed[:, 0] / np.exp(-coarse[:, 0])
    ratio = np.ones_like(ed)
    for i in range(len(ed)):
        for k in range(1, len(DEPTHS)):
            good = se[i, k] < TRUSTED
            ratio[i, k] = (math.log(ed[i, 0] / ed[i, k])
                           / (coarse[i, k] - coarse[i, 0]) if good
                           else ratio[i, k - 1])
    nm, weight = np.asarray(wavelengths, dtype=float), photons()
    out, error = [], []
    for k in range(len(DEPTHS)):
        first = np.interp(FINE, nm, start) * np.exp(-fine[:, 0])
        left = first * np.exp(-np.interp(FINE, nm, ratio[:, k])
                              * (fine[:, k] - fine[:, 0]))
        parts = weight * left
        out.append(parts.sum() / weight.sum())
        # each run's error weighs as the light near its wavelength
        near = np.abs(FINE[:, None] - nm).argmin(axis=1)
        share = np.array([parts[near == i].sum() for i in range(len(nm))])
        share /= parts.sum()
        known = np.where(se[:, k] < TRUSTED, se[:, k], TRUSTED)
        error.append(math.sqrt(float(np.sum((share * known) ** 2))))
    return np.array(out), np.array(error)


def page_data():
    """What the page embeds, for the cases whose runs are all there."""
    rows = read()

    def numbers(values, digits):
        return [None if not np.isfinite(v) else float(f"{v:.{digits}g}")
                for v in values]

    runs = {}
    for case in itertools.product(SUNS, WINDS, PEAKS):
        if any((*case, str(nm)) not in rows for nm in WAVELENGTHS):
            continue
        ed, ed_se = spectra(rows, case)
        eu, eu_se = spectra(rows, case, q="eu")
        total, total_se = par(rows, case)
        runs["|".join(case)] = {
            "par": numbers(total, 4), "par_se": numbers(total_se, 2),
            "ed": [numbers(v, 4) for v in ed],
            "ed_se": [numbers(v, 2) for v in ed_se],
            "r": numbers(eu[:, 0] / ed[:, 0], 4),
            # Ed is nearly certain at 1 m beside Eu
            "r_se": numbers(np.hypot(eu_se[:, 0], ed_se[:, 0]), 2)}
    return {"jerlov_version": jerlov.__version__, "suns": list(SUNS),
            "winds": list(WINDS), "peaks": list(PEAKS),
            "wl": list(WAVELENGTHS), "depths": list(DEPTHS), "runs": runs}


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
