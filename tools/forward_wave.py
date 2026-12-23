"""Large soft spheroids: the field inside by a one-way wave equation, the
far field by the volume integral. DECISIONS.md section 194.

The field is carried along the incident direction plane by plane: the
exact propagation of the angular spectrum in the medium by FFT, and the
phase (m - 1) dz where the plane lies inside the particle. The far field is
Eq. (23) of P. Yang et al. (2019), Progress In Electromagnetics Research
164, 27-61, on those planes; the amplitude inside carries the transmission
at normal incidence, 2 / (1 + m). Light reflected inside the particle and
the turning of the polarisation are left out. Good for indices close to 1
and for the cross sections and the forward light; not for the
backscattered light (section 195 says how far).

Lengths are in units of the wavelength in the medium divided by 2 pi
(k = 1), the time factor is exp(-i omega t), m = n + ik with k >= 0 for
absorption, and the aspect ratio eps = a / b is the semi-axis across the
axis of symmetry over the one along it, as in tools/tmatrix.py.

This is a tool for the checks, not part of the package.
"""

from __future__ import annotations

import math
import pathlib

import numpy as np

import pgoh
import tmatrix

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE.parent / "examples" / "data" / "large"

STEP = 1.2             # across, in units of 1/k: 5.2 points a wavelength
STEP_Z = 0.5           # along
PAD = 1.35             # the grid's half width over the particle's
BORDER = 20            # points at the border over which the wave is absorbed


def _fft_size(n: int) -> int:
    """The next even number of at least n with no factor above 5."""
    n += n % 2
    while True:
        k = n
        for p in (2, 3, 5):
            while k % p == 0:
                k //= p
        if k == 1:
            return n
        n += 2


def chords(semi, tilt, x, y):
    """Where the line through (x, y) along z enters and leaves the spheroid
    of semi-axes (a, b), its axis tilted by tilt from z in the x-z plane
    (equal values where it misses)."""
    a, b = semi
    c, s = math.cos(tilt), math.sin(tilt)
    # |(x cos - z sin)/a|^2 + |y/a|^2 + |(x sin + z cos)/b|^2 = 1
    qa = (s / a) ** 2 + (c / b) ** 2
    qb = x * s * c * (1 / b ** 2 - 1 / a ** 2)
    qc = (x * c / a) ** 2 + (y / a) ** 2 + (x * s / b) ** 2 - 1
    half = np.sqrt(np.maximum(qb * qb - qa * qc, 0.0)) / qa
    mid = -qb / qa
    return mid - half, mid + half


def one(semi, m, tilt, step=STEP, step_z=STEP_Z, pad=PAD):
    """One orientation: C_ext by the optical theorem, C_abs from the field
    inside, and the scalar amplitude on the grid of transverse directions
    q (forward and backward halves), with kz = |cos(theta)| and the
    element of q."""
    m = complex(m)
    a, b = semi
    c, s = math.cos(tilt), math.sin(tilt)
    half_x = math.hypot(a * c, b * s)
    half_z = math.hypot(a * s, b * c)
    nx, ny = (_fft_size(int(2 * h * pad / step) + 2 * BORDER)
              for h in (half_x, a))
    x, y = ((np.arange(n) - n // 2) * step for n in (nx, ny))
    enter, leave = chords(semi, tilt, x[:, None], y[None, :])
    # the box around the particle's outline: nothing is inside elsewhere
    bx, by = (slice(max(0, n // 2 - int(h / step) - 2),
                    n // 2 + int(h / step) + 3)
              for n, h in ((nx, half_x), (ny, a)))
    enter, leave = enter[bx, by], leave[bx, by]
    qx, qy = (2 * math.pi * np.fft.fftfreq(n, step) for n in (nx, ny))
    q2 = qx[:, None] ** 2 + qy[None, :] ** 2
    kz = np.sqrt((1 - q2).astype(complex))
    nz = math.ceil(2 * half_z / step_z)
    dz = 2 * half_z / nz
    go = np.exp(1j * dz * (kz - 1))
    away = q2 < 1
    cos = np.where(away, kz.real, 0.0)
    del kz, q2

    def absorber(n):
        i = np.arange(n)
        depth = np.clip((BORDER - np.minimum(i, n - 1 - i)) / BORDER, 0, 1)
        return np.exp(-0.5 * dz * depth ** 2)

    damp = absorber(nx)[:, None] * absorber(ny)[None, :]
    # u = the field over exp(iz), less the incident 1
    u = np.zeros((nx, ny), dtype=complex)
    plane = np.zeros((nx, ny), dtype=complex)
    fwd = np.zeros((nx, ny), dtype=complex)
    bwd = np.zeros((nx, ny), dtype=complex)
    turn = np.exp(1j * dz * cos)           # exp(i kz z), carried along
    back = np.exp(-1j * (half_z - dz / 2) * cos)
    inside2 = 0.0
    for i in range(nz):
        z = -half_z + (i + 0.5) * dz
        if i:
            u = np.fft.ifft2(go * np.fft.fft2(u)) * damp
        # the part of this step inside, column by column
        part = np.clip((np.minimum(leave, z + dz / 2)
                        - np.maximum(enter, z - dz / 2)) / dz, 0.0, 1.0)
        phase = np.exp(0.5j * (m - 1) * dz * part)
        psi = (1 + u[bx, by]) * phase
        inside2 += float(np.sum(part * abs(psi) ** 2))
        plane[bx, by] = psi * part * np.exp(1j * z)
        f = np.fft.fft2(plane)
        fwd += f * np.conj(back)
        bwd += f * back
        back *= turn
        u[bx, by] = psi * phase - 1
    factor = (step * step * dz * 1j * (1 - m * m) / (4 * math.pi)
              * 2 / (1 + m))
    # over one step the integrand exp(i (1 -+ kz) z) is integrated exactly
    fwd *= factor * np.sinc((1 - cos) * dz / 2 / math.pi)
    bwd *= factor * np.sinc((1 + cos) * dz / 2 / math.pi)
    vol = step * step * dz
    return {"cext": 4 * math.pi * float(fwd[0, 0].real),
            "cabs": (2 * m.real * m.imag * abs(2 / (1 + m)) ** 2
                     * inside2 * vol),
            "forward": fwd, "backward": bwd, "cos": cos, "away": away,
            "dq": float((qx[1] - qx[0]) * (qy[1] - qy[0])),
            "grid": (nx, ny, nz)}


BANDS = (0.0, 10.0, 20.0, 40.0, 90.0, 140.0, 180.0)


def moments(res):
    """C_sca, C_sca g and the backscattered cross section by the sum over
    directions, and the light in each of BANDS (degrees)."""
    cos = res["cos"][res["away"]]
    edges = np.radians(BANDS)
    out = np.zeros(3 + len(BANDS) - 1)
    for sign, key in ((1, "forward"), (-1, "backward")):
        mu = sign * cos
        # unpolarised: (|S1|^2 + |S2|^2) / 2, S2 = S1 cos(theta)
        w = (abs(res[key][res["away"]]) ** 2 * (1 + mu * mu) / 2
             * res["dq"] / np.maximum(cos, 1e-3))
        out[0] += w.sum()
        out[1] += (w * mu).sum()
        if sign < 0:
            out[2] += w.sum()
        out[3:] += np.histogram(np.arccos(mu), edges, weights=w)[0]
    return out


def random_orientation(eps, x_v, m, ntilt, log=None, **steps):
    """The average over orientations: C_ext, C_abs and moments()."""
    x, w = tmatrix.gauss_legendre(ntilt)
    semi = pgoh.spheroid_semi(eps, x_v)
    total = np.zeros(2)
    mom = 0.0
    for ct, wk in zip((np.asarray(x) + 1) / 2, np.asarray(w) / 2,
                      strict=True):
        r = one(semi, m, math.acos(ct), **steps)
        total += wk * np.array([r["cext"], r["cabs"]])
        mom = mom + wk * moments(r)
        if log:
            log(f"tilt {math.degrees(math.acos(ct)):.1f} {r['cext']:.6g}")
    return {"cext": total[0], "cabs": total[1], "moments": mom}


# -- the checks of section 194 ------------------------------------------------

INDICES = (1.02 + 0j, 1.05 + 0j, 1.05 + 0.005j, 1.2 + 0.005j)


def step_row(x, m, changes, tilt=0.0):
    """Check 1: a sphere with the steps changed, against the defaults."""
    base = one((x, x), m, 0.0)["cext"]
    r = one((x, x), m, tilt, **dict(changes))
    return {"x": f"{x:g}", "m": pgoh._index_text(m),
            "change": " ".join(f"{k}={v:g}" for k, v in changes)
            or f"tilt={tilt:g}", "rel_cext": f"{r['cext'] / base - 1:.3e}"}


def sphere_row(x, m, sizes=5):
    """Check 2: spheres against Lorenz-Mie, as pgoh.sphere_row, with the
    light in each of BANDS as a ratio."""
    import mie
    m = complex(m)
    mu, w = (np.asarray(v) for v in
             tmatrix.gauss_legendre(2 * int(1.25 * x + 50)))
    # the bands' own quadrature: each split evenly in angle
    edges = np.radians(BANDS)
    tool, exact = np.zeros(5), np.zeros(5)
    band_t, band_e = np.zeros(len(edges) - 1), np.zeros(len(edges) - 1)
    for dx in pgoh.SPREAD if sizes == 5 else (0.0,):
        y = x * (1 + dx)
        r = one((y, y), m, 0.0)
        t = moments(r)
        tool += [r["cext"], r["cext"] - r["cabs"], *t[:3]]
        band_t += t[3:]
        ref = mie.sphere(y, m.conjugate(), mu)
        f = (abs(ref["s1"]) ** 2 + abs(ref["s2"]) ** 2) / 2
        c, g, b = pgoh.integrals(f, mu, w)
        area = math.pi * y * y
        exact += [ref["qext"] * area, ref["qsca"] * area, c, c * g, c * b]
        for i in range(len(edges) - 1):
            n = int(8 * y * (edges[i + 1] - edges[i])) + 9
            th = edges[i] + (np.arange(n) + 0.5) * (edges[i + 1]
                                                    - edges[i]) / n
            ref = mie.sphere(y, m.conjugate(), np.cos(th))
            f = (abs(ref["s1"]) ** 2 + abs(ref["s2"]) ** 2) / 2
            band_e[i] += (2 * math.pi * np.sum(f * np.sin(th))
                          * (edges[i + 1] - edges[i]) / n)
    row = pgoh._compared({"x": f"{x:g}", "m": pgoh._index_text(m),
                          "sizes": sizes}, tool, exact)
    return _bands(row, band_t, band_e)


def _bands(row, tool, exact):
    for i in range(len(BANDS) - 1):
        row[f"band_{BANDS[i]:g}_{BANDS[i + 1]:g}"] = f"{tool[i] / exact[i]:.4f}"
    return row


def _call(job):
    import time
    fn, args = job
    t0 = time.time()
    row = globals()[fn](*args)
    row["seconds"] = f"{time.time() - t0:.0f}"
    return row


def _run(jobs, path, workers, log=print):
    import concurrent.futures as cf
    rows = [None] * len(jobs)
    with cf.ProcessPoolExecutor(workers) as pool:
        todo = {pool.submit(_call, job): i for i, job in enumerate(jobs)}
        for done in cf.as_completed(todo):
            rows[todo[done]] = done.result()
            log(done.result())
            pgoh._write(path, [r for r in rows if r])
    return rows


def check_steps(path, workers=2, log=print):
    """Check 1."""
    jobs = [("step_row", (150.0, m, ch)) for m in (1.05, 1.2 + 0.005j)
            for ch in ((("step", STEP / 2), ("step_z", STEP_Z / 2)),
                       (("pad", 1.25 * PAD),))]
    jobs.append(("step_row", (150.0, 1.05, (), 0.7)))
    return _run(jobs, path, workers, log)


def check_spheres(path, workers=2, log=print):
    """Check 2."""
    jobs = [("sphere_row", (x, m, 5 if x <= 300 else 1))
            for x in (60.0, 100.0, 150.0, 300.0, 600.0) for m in INDICES]
    return _run(jobs, path, workers, log)


def exact_orientation(coef, cext, csca):
    """C_ext, C_sca, g, the backscattered fraction and the light in each
    of BANDS (over C_sca) of a T-matrix particle in random orientation,
    from its expansion coefficients."""
    x, w = (np.asarray(v) for v in tmatrix.gauss_legendre(400))

    def between(hi, lo):
        mu = lo + (x + 1) / 2 * (hi - lo)
        f = tmatrix.scattering_matrix_elements(
            coef, np.degrees(np.arccos(mu)))["f11"]
        return float(np.sum(w * f)) * (hi - lo) / 4

    e = np.cos(np.radians(BANDS))
    return {"cext": cext, "csca": csca, "g": float(coef["alpha1"][1]) / 3,
            "back": between(0.0, -1.0),
            "bands": [between(a, b) for a, b in zip(e, e[1:], strict=False)]}


def spheroid_row(eps, x_v, m, ntilt, exact, form="wave", nphi=48):
    """Check 3: random orientation against the T matrix; form "wave", or
    "surface" or "volume" for the rays of tools/pgoh.py."""
    row = {"x_v": f"{x_v:g}", "a_over_b": f"{eps:g}",
           "m": pgoh._index_text(m), "form": form, "tilts": ntilt}
    want = np.array([exact["cext"], exact["csca"], exact["csca"],
                     exact["csca"] * exact["g"],
                     exact["csca"] * exact["back"]])
    if form == "wave":
        r = random_orientation(eps, x_v, m, ntilt)
        mom = r["moments"]
        bands = mom[3:]
    else:
        n = int(2.5 * max(pgoh.spheroid_semi(eps, x_v)) + 80)
        mu, w = (np.asarray(v) for v in tmatrix.gauss_legendre(n))
        r = pgoh.random_orientation(eps, x_v, m, ntilt, nphi, mu, form)
        mom = np.array(pgoh.integrals(r["f11"], mu, w))
        mom[1:] *= mom[0]
        bands = 2 * math.pi * np.histogram(
            np.arccos(mu), np.radians(BANDS), weights=w * r["f11"])[0]
    got = np.array([r["cext"], r["cext"] - r["cabs"], *mom[:3]])
    row = pgoh._compared(row, got, want)
    return _bands(row, bands, exact["csca"] * np.array(exact["bands"]))


REFERENCES = ((2.0, 60.0, 125, 500), (0.5, 60.0, 150, 600),
              (3.0, 60.0, 150, 600), (2.0, 100.0, 175, 700))


def references(path, cases=REFERENCES, m=1.05, log=print):
    """The T matrix in double-double (tools/tmatrix.py, section 175) for
    check 3: equal-volume x_v, n_max and Gauss points as given. Six
    minutes to over an hour each."""
    rows = []
    for eps, xv, nmax, ng in cases:
        b = tmatrix.t_matrix(eps, xv, m, nmax, ng, "volume",
                             method="stable", precision="double-double")
        cext, csca = tmatrix.cross_sections(b)
        coef = tmatrix.expansion(tmatrix.orientation_d(b, nmax), csca, nmax)
        rows.append(reference_row(eps, xv, m, nmax, ng, cext, csca, coef))
        log(rows[-1])
        pgoh._write(path, rows)
    return rows


def reference_row(eps, xv, m, nmax, ng, cext, csca, coef):
    e = exact_orientation(coef, cext, csca)
    row = {"x_v": f"{xv:g}", "a_over_b": f"{eps:g}",
           "m": pgoh._index_text(m), "nmax": nmax, "ng": ng,
           "cext": f"{cext:.12g}", "csca": f"{csca:.12g}",
           "g": f"{e['g']:.10g}", "back": f"{e['back']:.8g}"}
    for i, v in enumerate(e["bands"]):
        row[f"band_{BANDS[i]:g}_{BANDS[i + 1]:g}"] = f"{v:.8g}"
    return row


def read_reference(row):
    return {**{k: float(row[k]) for k in ("cext", "csca", "g", "back")},
            "bands": [float(row[f"band_{a:g}_{b:g}"])
                      for a, b in zip(BANDS, BANDS[1:], strict=False)]}


def check_spheroids(path_ref, path, ntilt=24, workers=2, log=print):
    """Check 3, the wave at every reference and the rays at x_v = 60, a/b
    = 2 (8 tilts for the volume integral)."""
    import csv
    with open(path_ref) as fh:
        refs = list(csv.DictReader(fh))
    jobs = []
    for r in refs:
        eps, xv = float(r["a_over_b"]), float(r["x_v"])
        exact = read_reference(r)
        jobs.append(("spheroid_row", (eps, xv, 1.05, ntilt, exact)))
        if eps == 2.0 and xv == 60.0:
            jobs += [("spheroid_row", (eps, xv, 1.05, 24, exact,
                                       "surface")),
                     ("spheroid_row", (eps, xv, 1.05, 8, exact, "volume"))]
    return _run(jobs, path, workers, log)


def adda_row(x_v, eps, tilt, cext_x, cext_y, dpl, iterations):
    """Check 4: C_ext at fixed orientation, both polarisations of ADDA."""
    if eps == 1.0:
        import mie
        got = mie.sphere(x_v, 1.05)["qext"] * math.pi * x_v ** 2
        what = "Lorenz-Mie"
    else:
        got = one(pgoh.spheroid_semi(eps, x_v), 1.05,
                  math.radians(tilt))["cext"]
        what = "wave"
    adda = (cext_x + cext_y) / 2
    return {"x_v": f"{x_v:g}", "a_over_b": f"{eps:g}", "tilt": f"{tilt:g}",
            "dipoles_per_wavelength": f"{dpl:.3f}",
            "iterations": iterations, "cext_adda_x": f"{cext_x:.10g}",
            "cext_adda_y": f"{cext_y:.10g}", "other": what,
            "cext_other": f"{got:.10g}", "rel": f"{got / adda - 1:.3e}"}


def main(argv):
    """python tools/forward_wave.py steps|spheres|references|spheroids
    [OUT_DIR]"""
    what, out = argv[0], pathlib.Path(argv[1] if len(argv) > 1 else DATA)
    if what == "steps":
        check_steps(out / "steps.csv")
    elif what == "spheres":
        check_spheres(out / "spheres.csv")
    elif what == "references":
        references(out / "tmatrix.csv")
    elif what == "spheroids":
        check_spheroids(out / "tmatrix.csv", out / "spheroids.csv")
    else:
        raise SystemExit(main.__doc__)


if __name__ == "__main__":
    import sys
    main(sys.argv[1:])
