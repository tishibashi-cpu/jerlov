"""Checks 2 and 3 of DECISIONS.md section 165: the package's engine with
water in layers.

    python tools/layered_check.py nulls OUT.csv      # check 2
    python tools/layered_check.py problem3 OUT.csv   # check 3

Check 2 runs two identical layers with the largest c doubled (the
engine's private ``majorant``), so that about half the collisions drawn
are null, beside one layer of the same water, with the scalar equation
and with Kokhanovsky's (2003) matrix. Check 3 runs problem 3 of Mobley et
al. (1993) (``tools/mobley1993_stratified.py``) on the engine in layers
LAYER_M thick to DEEP_M, each with the profile's mean a and b over it,
and C0's water below, with Table 2's phase function as section 140 runs
it.

This is a tool for the checks, not part of the package.
"""

from __future__ import annotations

import csv
import math
import pathlib
import sys

import numpy as np

import jerlov
from jerlov import monte_carlo as mc

import mobley1993_benchmark as bench
import mobley1993_stratified as strat

PHOTONS, BATCHES = 100_000, 10

#: Check 2's water: a Fournier-Forand at 450 nm, sun at 30 degrees.
WAVELENGTH, SALINITY, CUT, N_WATER, SUN = 450.0, 35.0, 1.0, 1.34, 30.0
A, B, SPLIT_M, MAJORANT = 0.1, 0.5, 3.0, 2.0
FF = dict(refractive_index=1.10, junge_slope=3.8)
DEPTHS = (1.0, 2.0, 5.0, 10.0)
SEED_NULLS = 1650

#: Check 3's layers.
LAYER_M, DEEP_M, SEED_P3 = 0.1, 100.0, 1651


def _assemble(runs, depths, matrix):
    return mc._assemble(runs, np.asarray(depths, dtype=float), (10.0, 45.0),
                        {}, (), matrix)


def nulls():
    """Check 2: rows of (case, quantity, depth, one layer, its SE, two
    layers with null collisions, their SE)."""
    bw = float(jerlov.pure_water_scattering(WAVELENGTH,
                                            salinity_psu=SALINITY))
    particles = mc._particle_phase(jerlov.fournier_forand(**FF), CUT, None)
    water = mc._water_phase(WAVELENGTH, SALINITY)
    common = dict(photons=PHOTONS, depths=np.array(DEPTHS), half_slab=0.1,
                  n_water=N_WATER, d_zenith=10.0, d_azimuth=45.0)
    rows = []
    for case, matrix in (("scalar", None),
                         ("kokhanovsky2003",
                          jerlov.kokhanovsky2003_scattering_matrix())):
        one = _assemble([mc._simulate(A, B, bw, particles, water, SUN,
                                      SEED_NULLS + k, matrix=matrix,
                                      **common)
                         for k in range(BATCHES)], DEPTHS, matrix)
        stack = mc._layered([0.0, SPLIT_M], [A, A], [B, B], [bw, bw],
                            [0, 0], [(particles, matrix)],
                            majorant=MAJORANT)
        two = _assemble([mc._simulate(None, None, None, None, water, SUN,
                                      SEED_NULLS + 100 + k, matrix=matrix,
                                      layers=stack, **common)
                         for k in range(BATCHES)], DEPTHS, matrix)
        names = ["ed", "eu", "e0", "lu"]
        if matrix is not None:
            names += ["lu_q", "lu_u"]
        for name in names:
            for k, depth in enumerate(DEPTHS):
                rows.append(_row(case, name, depth, one, two, name, k))
        rows.append(_row(case, "rrs", "", one, two, "rrs", None))
    return rows


def _batch_se(result, name, k):
    batch = {"ed": result.batch_ed, "eu": result.batch_eu,
             "e0": result.batch_e0, "lu": result.batch_lu,
             "lu_q": result.batch_lu_q, "lu_u": result.batch_lu_u,
             "rrs": result.batch_rrs}[name]
    values = np.asarray(batch) if k is None else np.asarray(batch)[:, k]
    return (float(values.mean()),
            float(values.std(ddof=1) / math.sqrt(values.size)))


def _row(case, quantity, depth, one, two, name, k):
    m1, s1 = _batch_se(one, name, k)
    m2, s2 = _batch_se(two, name, k)
    return {"case": case, "quantity": quantity, "depth_m": depth,
            "one_layer": f"{m1:.6e}", "one_layer_se": f"{s1:.2e}",
            "two_layers": f"{m2:.6e}", "two_layers_se": f"{s2:.2e}"}


def problem3_layers():
    """Tops, mean a and b over each layer (by the trapezoid on 101
    points), and C0's water below DEEP_M."""
    tops = np.arange(0.0, DEEP_M, LAYER_M)
    a, b = [], []
    for top in tops:
        z = np.linspace(top, top + LAYER_M, 101)
        la, lb = strat.iops(z)
        a.append(jerlov._data.trapezoid(la, z) / LAYER_M)
        b.append(jerlov._data.trapezoid(lb, z) / LAYER_M)
    deep_a, deep_b = (float(x) for x in strat.iops(0.0, h=0.0))
    return (np.append(tops, DEEP_M), np.append(a, deep_a),
            np.append(b, deep_b))


def problem3():
    """Check 3: Table 5's entries beside the layered engine and the
    tool's continuous profile."""
    tops, a, b = problem3_layers()
    stack = mc._layered(tops, a, b, np.full(tops.size, strat.B_W),
                        np.zeros(tops.size, int), [(bench.table2(), None)])
    runs = [mc._simulate(None, None, None, None, bench.rayleigh(), strat.SUN,
                         SEED_P3 + k, photons=PHOTONS,
                         depths=np.array(strat.DEPTHS),
                         half_slab=strat.HALF_SLAB, n_water=strat.N_WATER,
                         d_zenith=5.0, d_azimuth=45.0, layers=stack)
            for k in range(BATCHES)]
    stored = (pathlib.Path(__file__).resolve().parent.parent / "examples"
              / "data" / "mobley1993" / "stratified.csv")
    with open(stored, newline="") as f:
        tool = {(r["depth_m"], r["quantity"]): r for r in csv.DictReader(f)}
    scale = math.cos(math.radians(strat.SUN))
    rows = []
    for j, zk in enumerate(strat.DEPTHS):
        per = np.array([[r["ed"][j], r["e0u"][j], r["lu"][j]] for r in runs])
        mean = per.mean(axis=0) * scale
        se = per.std(axis=0, ddof=1) / math.sqrt(BATCHES) * scale
        table, spread = strat.TABLE5[zk]
        for q, name in enumerate(("Ed", "Eou", "Lu")):
            t = tool[(f"{zk:g}", name)]
            rows.append({
                "depth_m": f"{zk:g}", "quantity": name,
                "layers": f"{mean[q]:.6e}", "layers_se": f"{se[q]:.2e}",
                "continuous": t["jerlov"], "continuous_se": t["jerlov_se"],
                "table5": f"{table[q]:.3e}",
                "table5_s_over_x": f"{spread[q]:.3f}"})
    return rows


def main(part: str, path: str) -> None:
    rows = {"nulls": nulls, "problem3": problem3}[part]()
    for r in rows:
        print(r, flush=True)
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main(*sys.argv[1:3])
