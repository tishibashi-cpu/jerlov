"""What the particles' phase function does to the light field, by
jerlov.discrete_ordinates_light_field: the checks of DECISIONS.md section 249;
section 250 has the results.

    OPENBLAS_NUM_THREADS=1 python tools/ordinates_phase.py OUT_DIR

This is a tool for the checks, not part of the package.
"""

from __future__ import annotations

import concurrent.futures as cf
import csv
import itertools
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import adjoint  # noqa: E402
import adjoint_in_package as decision  # noqa: E402
import adjoint_phase as phase_tool  # noqa: E402
import shallow_rrs_mc as mc  # noqa: E402

import jerlov  # noqa: E402
from jerlov import _ordinates as engine  # noqa: E402
from jerlov import ordinates as package  # noqa: E402

DATA = HERE.parent / "examples" / "data" / "adjoint"
TENS = np.arange(0.0, 181.0, 10.0)
STEP = 1e-3

#: Check 2's fields: what each changes of the first.
FIELDS = {
    "sun, deep": {},
    "waves": dict(wind=7.0, surface_facets="all"),
    "sky and bottom": dict(sky_share=0.4, depth_m=12.0, bottom_albedo=0.3),
    "overcast": dict(sun_zenith_deg=None, sky_share=1.0),
}
QUANTITIES = ("rrs", ("kd", 0), ("eu_over_ed", 1),
              ("radiance_over_ed", 1, 140.0, 90.0))


def two_layers(**change):
    return jerlov.discrete_ordinates_light_field(
        [jerlov.WaterLayer(0.0, 0.1, 0.303, 0.003,
                           jerlov.mobley2002_fournier_forand(0.0183), None,
                           None),
         jerlov.WaterLayer(4.0, 0.2, 1.003, 0.003,
                           jerlov.petzold_scattering("NUC 2240"), 35.0,
                           None)],
        500.0, **{**dict(
            salinity_psu=35.0, cut_deg=1.0, refractive_index=1.34,
            sun_zenith_deg=30.0, sky_share=0.0, depth_m=math.inf,
            bottom_albedo=None, depths_m=[0.0, 10.0], directions=32,
            wind="flat", surface_facets=None), **change})


def _difference_task(task):
    """By differences: the function scaled in one range, and solved."""
    name, quantity, edges = task
    f = two_layers(**FIELDS[name])
    told = f.phase_sensitivity(quantity, edges)
    n = f.inputs["directions"]
    water, particles = package._shapes(f.layers, f.inputs, n)
    rows = []
    for k, low in itertools.product(range(2), range(len(edges) - 1)):
        part = engine.between(particles[k], *np.radians(edges[low:low + 2]))
        values = []
        for sign in (1, -1):
            shape = object.__new__(engine.Shape)
            whole = particles[k]
            shape.moments = whole.moments + sign * STEP * part.moments
            shape.at = (lambda x, w=whole, p=part, s=sign:
                        w.at(x) + s * STEP * p.at(x))
            changed = list(particles)
            changed[k] = shape
            ((v, _),) = f._gradients([quantity], n, package._SLOPES, water,
                                     changed)
            values.append(v)
        solved = (values[0] - values[1]) / (2 * STEP)
        rows.append({"field": name, "quantity": str(quantity), "layer": k,
                     "from_deg": edges[low], "to_deg": edges[low + 1],
                     "value": f"{told.value:.8e}",
                     "told": f"{told.by_vsf[k, low]:.8e}",
                     "solved": f"{solved:.8e}"})
    return rows


def differences(pool):
    """Check 2."""
    edges = np.array([0.0, 10.0, 60.0, 90.0, 120.0, 150.0, 180.0])
    tasks = [(n, q, edges) for n in FIELDS for q in QUANTITIES]
    return [r for rows in pool.map(_difference_task, tasks) for r in rows]


def against_tool():
    """Check 3: section 225's stored parts, by its own kernel."""
    rows = []
    n = adjoint.STREAMS
    for r in csv.DictReader(open(DATA / "phase_pairs.csv", newline="")):
        a, depth, sun = (float(r[k]) for k in ("a", "depth_m", "sun_deg"))
        radians, p, share, _ = phase_tool.table(r["station"])
        bp = phase_tool.table(mc.STATION)[2] * float(r["bp_over_a"]) * a \
            / share
        particles = engine.Shape(radians, p, 2 * n)
        psi = np.linspace(0.0, math.pi, 721)
        water = engine.Shape(psi, mc.water_pdf(psi), 2 * n)
        deep = math.isinf(depth)
        s = engine.Solution(
            [(depth, a, engine.Scattering((mc.BW, water), (bp, particles)))],
            math.cos(math.radians(sun)), 0.0, mc.N_WATER, [0.0],
            None if deep else 0.0, n)
        found = s.results()
        ed, lu = found["ed"][0], found["lu"][0]
        g = s.gradient({"lu": [1 / ed], "ed": [-lu / ed ** 2]})
        mine = [bp * engine.by_shape(g, 0, engine.between(
            particles, *np.radians(x))) * ed / lu for x in phase_tool.PARTS]
        theirs = [float(r["to_10"]), float(r["to_90"]),
                  float(r["to_180"]) + float(r["single"])]
        rows.append({**{k: r[k] for k in ("a", "bp_over_a", "depth_m",
                                          "sun_deg", "station")},
                     **{f"package_{h:g}": f"{v:.6f}" for (_, h), v in zip(
                         phase_tool.PARTS, mine)},
                     **{f"tool_{h:g}": f"{v:.6f}" for (_, h), v in zip(
                         phase_tool.PARTS, theirs)}})
    return rows


def _converge_task(case):
    """Check 4."""
    shape, cut, salinity = decision._package_shape(case["shape"])
    wind, sun = case["wind_m_s"], case["sun_deg"]
    made = []
    for n in (32, 64):
        f = jerlov.discrete_ordinates_light_field(
            [jerlov.WaterLayer(0.0, case["a"], case["b"], decision.WATER_B,
                               shape, salinity, None)],
            decision.WAVELENGTH_NM, salinity_psu=decision.SALINITY,
            cut_deg=cut, refractive_index=decision.N_WATER,
            sun_zenith_deg=sun, sky_share=1.0 if sun is None else 0.0,
            depth_m=case["depth_m"], bottom_albedo=case["albedo"],
            depths_m=[0.0, min(10.0, case["depth_m"])], directions=n,
            wind="flat" if wind is None else wind,
            surface_facets=None if wind is None else "all")
        made.append([f.phase_sensitivity(q, TENS) for q in QUANTITIES[:3]])
    rows = []
    for q, coarse, fine in zip(QUANTITIES, *made):
        off = np.abs(coarse.by_vsf - fine.by_vsf)[0] / abs(fine.value)
        error = coarse.by_vsf_error[0] / abs(fine.value)
        far = off > 1e-4
        rows.append({"case": case["case"], "sun_deg": "overcast" if sun is None
                     else f"{sun:.4f}", "wind_m_s": wind or "flat",
                     "quantity": str(q), "ranges": off.size,
                     "largest_off": f"{off.max():.3e}",
                     "within_1_percent": int(np.sum(off <= 0.01)),
                     "off_by_more_than_1e-4": int(far.sum()),
                     "covered": int(np.sum(far & (error >= off))),
                     "covered_by_twice": int(np.sum(far & (2 * error >= off))),
                     "most_over_error": f"{np.max(off[far] / error[far]):.2f}"
                     if far.any() else ""})
    engine.waves.cache_clear()
    return rows


def converge(pool):
    return [r for rows in pool.map(_converge_task, decision.cases()[::10])
            for r in rows]


def _water(a, over_a, shape, salinity):
    return jerlov.discrete_ordinates_light_field(
        [jerlov.WaterLayer(0.0, a, 0.003 + over_a * a, 0.003, shape, salinity,
                           None)], 500.0, salinity_psu=35.0, cut_deg=1.0,
        refractive_index=1.34, sun_zenith_deg=30.0, sky_share=0.0,
        depth_m=math.inf, bottom_albedo=None, depths_m=[0.0, 10.0],
        directions=32, wind="flat", surface_facets=None)


def _worth_task(task):
    """Check 5: one phase function in place of another."""
    a, over_a, kind, name, other = task
    if kind == "Fournier-Forand":
        shapes = [jerlov.mobley2002_fournier_forand(x) for x in (name, other)]
        salinity = None
    else:
        shapes = [jerlov.petzold_scattering(x) for x in (name, other)]
        salinity = 35.0
    f, g = (_water(a, over_a, s, salinity) for s in shapes)
    from_, to = (float(x._backscatter_ratio()[0]) for x in (f, g))
    ratio = np.log(g._shares(TENS)[0] / f._shares(TENS)[0])
    rows = []
    for q in ("rrs", ("kd", 0)):
        by = f.sensitivity(q)
        parts = f.phase_sensitivity(q, TENS)
        end = g.rrs if q == "rrs" else float(g.kd[0])
        told = (by.by_particle_backscatter_ratio[0] * from_ / by.value
                * math.log(to / from_))
        rows.append({
            "a": a, "b_over_a": over_a, "kind": kind, "from": name,
            "to": other, "ratio_from": f"{from_:.6f}", "ratio_to": f"{to:.6f}",
            "quantity": str(q),
            "solved": f"{math.log(end / by.value):.6f}",
            "by_ratio": f"{told:.6f}",
            "by_ranges": f"{float(parts.by_shape[0] @ ratio) / by.value:.6f}"})
    return rows


def worth(pool):
    stations = (mc.STATION, *mc.OTHER_STATIONS)
    pairs = [("Fournier-Forand", x, x * y) for x in (0.01, 0.0183, 0.03)
             for y in (0.9, 1.1)]
    pairs += [("Petzold", x, y) for x in stations for y in stations if x != y]
    tasks = [(a, r, *p) for a in (0.05, 0.2) for r in (1.0, 3.0, 10.0)
             for p in pairs]
    return [r for rows in pool.map(_worth_task, tasks) for r in rows]


def main(argv):
    if len(argv) != 1:
        raise SystemExit(__doc__)
    out = pathlib.Path(argv[0])
    adjoint._write(out / "ordinates_angles_tool.csv", against_tool())
    with cf.ProcessPoolExecutor() as pool:
        adjoint._write(out / "ordinates_angles_differences.csv", differences(pool))
        adjoint._write(out / "ordinates_angles_worth.csv", worth(pool))
        adjoint._write(out / "ordinates_angles_converge.csv", converge(pool))


if __name__ == "__main__":
    main(sys.argv[1:])
