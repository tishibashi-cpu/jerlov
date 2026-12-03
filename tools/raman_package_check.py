"""The package's Raman Monte Carlo (``monte_carlo_raman_light_field``,
DECISIONS.md section 156) against Mobley et al.'s (1993) problem 7 and
against section 154's run of open question 7.

    python tools/raman_package_check.py OUT_DIR

writes ``problem7.csv`` and ``question7.csv`` to OUT_DIR (kept in
``examples/data/raman_package/``).

Problem 7 is posed through the engine the public function uses
(``monte_carlo._raman_batch``), with the Rayleigh phase function of
``tools/mobley1993_benchmark.py``, as section 140 did for problems 1 to 6:
the public function takes only Petzold's stations and Fournier-Forands.
Question 7 is posed through the public function itself.

This is a tool for the comparison, not part of the package.
"""

from __future__ import annotations

import csv
import math
import pathlib
import sys

import numpy as np

import jerlov
from jerlov import monte_carlo as mc

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import mobley1993_benchmark as bench  # noqa: E402
import raman_mc as tool  # noqa: E402

PHOTONS, BATCHES, SEED = 200_000, 10, 1956
Q7_PHOTONS = 100_000


def problem7():
    """Ed and Eu at 486 nm at 0, 50 and 100 m, per unit irradiance on a
    plane normal to the sun at 417 nm, through ``_raman_batch``."""
    ray = bench.rayleigh()
    gamma = (1 - tool.RHO) / (1 + 3 * tool.RHO)
    depths = np.array([50.0, 100.0])
    runs = [mc._raman_batch(
        SEED + k, a=tool.A[486], b=tool.B[486], bw=tool.B[486],
        particles=ray, water=ray, excitation_a=tool.A[417],
        excitation_b=tool.B[417], excitation_bw=tool.B[417],
        excitation_water=ray, ratio=1.0, emit_b=tool.B_RAMAN, gamma=gamma,
        sun_zenith=tool.SUN_DEG, photons=PHOTONS, depths=depths,
        half_slab=0.5, n_water=tool.N_WATER, d_zenith=5.0, d_azimuth=45.0,
        depth=math.inf, albedo=None, slope_variance=None,
        surface_facets="one")[2] for k in range(BATCHES)]
    scale = math.cos(math.radians(tool.SUN_DEG))
    rows = []
    for name, col, surface, key in (("Ed", 0, "ed_surface", "ed"),
                                    ("Eu", 1, "eu_surface", "eu")):
        per = np.array([[r[surface], *r[key]] for r in runs]) * scale
        x = per.mean(axis=0)
        se = per.std(axis=0, ddof=1) / math.sqrt(BATCHES)
        for k, d in enumerate(tool.DEPTHS):
            models = np.array(tool.TABLE6[d][col])
            m, s = models.mean(), models.std(ddof=1)
            ok = abs(x[k] - m) <= 2 * s + 3 * se[k] + 0.005 * m
            rows.append({"depth_m": d, "quantity": name,
                         "jerlov": f"{x[k]:.6e}", "jerlov_se": f"{se[k]:.2e}",
                         "table6_mean": f"{m:.6e}", "table6_sd": f"{s:.2e}",
                         "agrees": int(ok)})
    return rows


def question7():
    """Over 0-10 m, pure water, Smith & Baker's absorption, the public
    function against section 154's run (examples/data/raman_question7)."""
    ex = tool._example()
    caught: set = set()
    stored = {(r["emitted_nm"], r["depth_m"]): r
              for r in csv.DictReader(open(
                  HERE.parent / "examples" / "data" / "raman_question7"
                  / "runs.csv"))
              if r["source"] == "smith1981" and r["b_r"] == "b_r"}
    ff = jerlov.mobley2002_fournier_forand(0.0183)    # no particles: unused
    grid = np.arange(350.0, 701.0)
    sky = np.asarray(jerlov.gregg1990_irradiance(grid, **ex["SKY"]).below)
    rows = []
    for centre in tool.Q7_CENTRES:
        lp = ex["exciting_nm"](centre)
        both = np.array([centre, lp])
        a, ap = (float(v) for v in ex["aw"](both, "smith1981", caught))
        bb, bbp = (float(v) for v in jerlov.pure_water_backscattering(
            both, salinity_psu=35.0))
        ratio = float(np.interp(lp, grid, sky) / np.interp(centre, grid, sky))
        r = jerlov.monte_carlo_raman_light_field(
            a, 2 * bb, centre, pure_water_b=2 * bb, salinity_psu=35.0,
            phase_function=ff, cut_deg=1.0, excitation_nm=lp,
            excitation_a=ap, excitation_b=2 * bbp,
            excitation_pure_water_b=2 * bbp, excitation_ratio=ratio,
            raman_b=ex["RAMAN_B"], raman_depolarisation=tool.RHO,
            raman_units="energy", raman_in_absorption=True,
            refractive_index=tool.N_WATER, sun_zenith_deg=tool.Q7_SUN_DEG,
            depth_m=math.inf, bottom_albedo=None, depths_m=[0.05, 10.0],
            slab_m=0.1, zenith_step_deg=10.0, azimuth_step_deg=30.0,
            photons=Q7_PHOTONS, batches=BATCHES, seed=SEED, wind="flat",
            surface_facets=None)
        # Kd over 0-10 m from Ed just below the surface, as section 154
        sun = np.stack([r.sun_batch_ed_surface, r.sun.batch_ed[:, 1]], axis=1)
        ram = np.stack([r.raman_batch_ed_surface, r.raman_batch_ed[:, 1]],
                       axis=1)
        kd0 = -np.log(sun[:, 1] / sun[:, 0]) / 10.0
        tot = sun + ram
        kd = -np.log(tot[:, 1] / tot[:, 0]) / 10.0
        red = 1 - kd / kd0
        x = red.mean()
        se = red.std(ddof=1) / math.sqrt(BATCHES)
        s = stored[(f"{centre:.1f}", "10.0")]
        y, yse = float(s["reduction"]), float(s["reduction_se"])
        ok = abs(x - y) <= 3 * math.hypot(se, yse)
        rows.append({"emitted_nm": centre, "exciting_nm": f"{lp:.1f}",
                     "reduction": f"{x:.6e}", "reduction_se": f"{se:.2e}",
                     "tools_reduction": f"{y:.6e}",
                     "tools_reduction_se": f"{yse:.2e}", "agrees": int(ok)})
    return rows


def lu_check():
    """DECISIONS.md section 157: the Raman light's lu (a collision
    estimator) against its radiance in the cell nearest straight up."""
    ex = tool._example()
    caught: set = set()
    ff = jerlov.mobley2002_fournier_forand(0.0183)
    grid = np.arange(350.0, 701.0)
    sky = np.asarray(jerlov.gregg1990_irradiance(grid, **ex["SKY"]).below)
    rows = []
    for centre in tool.Q7_CENTRES:
        lp = ex["exciting_nm"](centre)
        both = np.array([centre, lp])
        a, ap = (float(v) for v in ex["aw"](both, "smith1981", caught))
        bb, bbp = (float(v) for v in jerlov.pure_water_backscattering(
            both, salinity_psu=35.0))
        ratio = float(np.interp(lp, grid, sky) / np.interp(centre, grid, sky))
        r = jerlov.monte_carlo_raman_light_field(
            a, 2 * bb, centre, pure_water_b=2 * bb, salinity_psu=35.0,
            phase_function=ff, cut_deg=1.0, excitation_nm=lp,
            excitation_a=ap, excitation_b=2 * bbp,
            excitation_pure_water_b=2 * bbp, excitation_ratio=ratio,
            raman_b=ex["RAMAN_B"], raman_depolarisation=tool.RHO,
            raman_units="energy", raman_in_absorption=True,
            refractive_index=tool.N_WATER, sun_zenith_deg=tool.Q7_SUN_DEG,
            depth_m=math.inf, bottom_albedo=None, depths_m=[2.0, 5.0],
            slab_m=1.0, zenith_step_deg=5.0, azimuth_step_deg=180.0,
            photons=Q7_PHOTONS, batches=BATCHES, seed=SEED, wind="flat",
            surface_facets=None)
        cap = r.raman_batch_radiance[:, :, -1, 0]
        cap_mean = cap.mean(axis=0)
        cap_se = cap.std(axis=0, ddof=1) / math.sqrt(BATCHES)
        for k, depth in enumerate((2.0, 5.0)):
            x, se = float(r.raman_lu[k]), float(r.raman_lu_se[k])
            y, yse = float(cap_mean[k]), float(cap_se[k])
            ok = abs(x - y) <= 0.05 * y + 3 * math.hypot(se, yse)
            rows.append({"emitted_nm": centre, "depth_m": depth,
                         "raman_lu": f"{x:.6e}", "raman_lu_se": f"{se:.2e}",
                         "cap_radiance": f"{y:.6e}", "cap_se": f"{yse:.2e}",
                         "agrees": int(ok)})
    return rows


def main(out: str) -> None:
    folder = pathlib.Path(out)
    folder.mkdir(parents=True, exist_ok=True)
    only = sys.argv[2:] if len(sys.argv) > 2 else None
    for name, make in (("problem7.csv", problem7),
                       ("question7.csv", question7), ("lu.csv", lu_check)):
        if only and name not in only:
            continue
        rows = make()
        with open(folder / name, "w", newline="") as f:
            w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        for r in rows:
            print(r)


if __name__ == "__main__":
    main(sys.argv[1])
