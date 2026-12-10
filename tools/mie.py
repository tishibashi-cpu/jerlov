"""Mie scattering by homogeneous spheres, DECISIONS.md section 167.

    python tools/mie.py wiscombe1979 TRANSCRIPTION.csv OUT.csv  # check 1
    python tools/mie.py mvtstnew MVTstNew.f OUT.csv              # check 1b
    python tools/mie.py osoaa_sphere MIEFILE ANGLES OUT.csv      # check 2
    python tools/mie.py osoaa_granu MIEFILE ANGLES HYD.Log OUT.csv  # 3

MIEFILE is OSOAA's unformatted Mie file, ANGLES its MIE_UsedAngles.txt
and HYD.Log its -HYD.Log trace; MVTstNew.f is Wiscombe's test program
(github.com/cfinch/Mie_scattering, commit c1c5413), of which only the
numbers of its BLOCK DATA are read.

Written from the formulas of W. J. Wiscombe (1979), "Mie Scattering
Calculations: Advances in Technique and Fast, Vector-Speed Computer
Codes", NCAR Technical Note NCAR/TN-140+STR, doi:10.5065/D6ZP4414, not
from any code: the size parameter x = 2 pi r / lambda, the relative
refractive index m = m_re - i m_im with m_im >= 0 for absorption (his
Eq. 3), Q_ext, Q_sca and g (his Eqs. 6 to 8), S1 and S2 (Eqs. 9), the
coefficients a_n and b_n (Eqs. 16) with the Riccati-Bessel functions
zeta_n = psi_n + i chi_n, chi_n by upward recurrence (Eqs. 17, 19) and
psi_n by downward recurrence (his scheme (c), p. 13), the logarithmic
derivative A_n(mx) = psi_n'(mx) / psi_n(mx) by downward recurrence from
A_N by Lentz's method (Eqs. 22 to 35), and the number of terms by his
Eq. (50).

The Mueller elements are F11 = (|S2|^2 + |S1|^2) / 2, F12 = (|S2|^2 -
|S1|^2) / 2, F33 = Re(S2 S1*), F34 = Im(S2 S1*), F22 = F11, F44 = F33.

This is a tool for the checks, not part of the package.
"""

from __future__ import annotations

import csv
import math
import pathlib
import re
import struct
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE.parent / "examples" / "data" / "mie"


# -- one sphere ---------------------------------------------------------------

def n_terms(x: float) -> int:
    """Wiscombe's Eq. (50): the number of terms of the Mie series."""
    if x <= 8.0:
        n = x + 4.0 * x ** (1 / 3) + 1.0
    elif x < 4200.0:
        n = x + 4.05 * x ** (1 / 3) + 2.0
    else:
        n = x + 4.0 * x ** (1 / 3) + 2.0
    return max(int(n), 2)


def lentz(n: int, z: complex, eps1: float = 1e-2,
          eps2: float = 1e-15) -> complex:
    """A_n(z) by Lentz's product form of the continued fraction
    (Wiscombe's Eqs. 23 to 35), with his two-step stride where a
    numerator or denominator has lost its digits (Eq. 32)."""

    def term(k):
        return (-1) ** (k + 1) * (2 * n + 2 * k - 1) / z

    a1 = (n + 1) / z
    prod = a1                                    # T_1 = a_1 = N_1
    k = 2
    ak = term(2)
    num = ak + 1.0 / a1                          # N_2
    den = ak                                     # D_2
    while True:
        if abs(num / ak) < eps1 or abs(den / ak) < eps1:
            # Eqs. 33 to 35: stride two iterations.
            ak1 = term(k + 1)
            xi1, xi2 = 1.0 + ak1 * num, 1.0 + ak1 * den
            prod *= xi1 / xi2
            ak2 = term(k + 2)
            num, den = ak2 + num / xi1, ak2 + den / xi2
            k += 2
            ak = ak2
            continue
        t = num / den
        prod *= t
        if abs(t.real - 1.0) < eps2 and abs(t.imag) < eps2:
            return prod
        k += 1
        ak = term(k)
        num, den = ak + 1.0 / num, ak + 1.0 / den
        if k > 10_000_000:
            raise RuntimeError("Lentz's method did not converge")


def _psi_down(x: float, nmax: int) -> np.ndarray:
    """psi_0 .. psi_nmax by downward recurrence from psi_{N*+1} = 0,
    psi_{N*} = 1 with N* well above nmax and x, rescaled as it goes to
    stay in range, then normalised against psi_0 and psi_1."""
    nstar = int(max(1.5 * nmax, nmax + 2 * x ** (1 / 3) + 30, 1.1 * x + 30))
    u = np.zeros(nstar + 2)
    u[nstar] = 1.0
    for n in range(nstar, 0, -1):
        u[n - 1] = (2 * n + 1) / x * u[n] - u[n + 1]
        if abs(u[n - 1]) > 1e150:
            u[n - 1:] *= 1e-150
    psi0, psi1 = math.sin(x), math.sin(x) / x - math.cos(x)
    if x < 0.5:
        psi1 = x * x / 3 * (1 - x * x / 10 + x**4 / 280 - x**6 / 15120)
    big = max(abs(u[0]), abs(u[1]))
    v0, v1 = u[0] / big, u[1] / big
    scale = (psi0 * v0 + psi1 * v1) / (v0 * v0 + v1 * v1) / big
    return u[:nmax + 1] * scale


def coefficients(x: float, m: complex,
                 nmax: int | None = None) -> tuple[np.ndarray, np.ndarray]:
    """a_n and b_n, n = 1 .. N (Wiscombe's Eqs. 16); N is Wiscombe's
    Eq. (50) unless nmax is given (to compare with a T matrix of that
    order)."""
    if nmax is None:
        nmax = n_terms(x)
    z = m * x
    # A_n(z) by downward recurrence (Eq. 22) from A_N by Lentz's method.
    a = np.zeros(nmax + 1, dtype=complex)
    a[nmax] = lentz(nmax, z)
    for n in range(nmax, 1, -1):
        a[n - 1] = n / z - 1.0 / (a[n] + n / z)
    an = a[1:]
    # chi_n by upward recurrence (Eqs. 17, 19), which is stable; psi_n
    # by downward recurrence in Miller's manner (Wiscombe's scheme (c),
    # p. 13), which keeps its digits where psi_n is small (n > x, and
    # small x), scaled to psi_0 = sin x and psi_1 = sin x / x - cos x.
    chi = np.empty(nmax + 1)
    chi[0] = math.cos(x)
    if nmax >= 1:
        chi[1] = chi[0] / x + math.sin(x)
    for n in range(1, nmax):
        chi[n + 1] = (2 * n + 1) / x * chi[n] - chi[n - 1]
    psi = _psi_down(x, nmax)
    zeta = psi + 1j * chi
    n = np.arange(1, nmax + 1)
    da = an / m + n / x
    db = m * an + n / x
    a_n = (da * psi[1:] - psi[:-1]) / (da * zeta[1:] - zeta[:-1])
    b_n = (db * psi[1:] - psi[:-1]) / (db * zeta[1:] - zeta[:-1])
    return a_n, b_n


def angular(mu: np.ndarray, nmax: int) -> tuple[np.ndarray, np.ndarray]:
    """pi_n(mu) and tau_n(mu), n = 1 .. nmax, as (nmax, len(mu)) arrays."""
    mu = np.asarray(mu, dtype=float)
    pi = np.zeros((nmax + 1, mu.size))
    tau = np.zeros((nmax + 1, mu.size))
    pi[1] = 1.0
    tau[1] = mu
    for n in range(2, nmax + 1):
        pi[n] = ((2 * n - 1) * mu * pi[n - 1] - n * pi[n - 2]) / (n - 1)
        tau[n] = n * mu * pi[n] - (n + 1) * pi[n - 1]
    return pi[1:], tau[1:]


_ANGULAR: dict = {}


def _angular_cached(mu: np.ndarray, nmax: int):
    """angular() kept for the last set of cosines, extended as needed."""
    key = mu.tobytes()
    held = _ANGULAR.get(key)
    if held is None or held[0].shape[0] < nmax:
        _ANGULAR.clear()
        grown = 2 * held[0].shape[0] if held is not None else 64
        held = angular(mu, max(nmax, grown))
        _ANGULAR[key] = held
    return held[0][:nmax], held[1][:nmax]


def sphere(x: float, m: complex, mu=None) -> dict:
    """Q_ext, Q_sca, Q_abs, g and, at the cosines mu, S1 and S2."""
    a_n, b_n = coefficients(x, m)
    nmax = a_n.size
    n = np.arange(1, nmax + 1)
    qext = 2.0 / x**2 * float(np.sum((2 * n + 1) * (a_n + b_n).real))
    qsca = 2.0 / x**2 * float(np.sum((2 * n + 1)
                                     * (abs(a_n)**2 + abs(b_n)**2)))
    k = n[:-1]
    g_sum = (np.sum(k * (k + 2) / (k + 1)
                    * (a_n[:-1] * np.conj(a_n[1:])
                       + b_n[:-1] * np.conj(b_n[1:])).real)
             + np.sum((2 * n + 1) / (n * (n + 1))
                      * (a_n * np.conj(b_n)).real))
    out = {"qext": qext, "qsca": qsca, "qabs": qext - qsca,
           "g": 4.0 / (x**2 * qsca) * float(g_sum), "terms": nmax}
    if mu is not None:
        pi, tau = _angular_cached(np.atleast_1d(np.asarray(mu, dtype=float)),
                                  nmax)
        c = (2 * n + 1) / (n * (n + 1))
        out["s1"] = (c * a_n) @ pi + (c * b_n) @ tau
        out["s2"] = (c * a_n) @ tau + (c * b_n) @ pi
    return out


def mueller(s1: np.ndarray, s2: np.ndarray) -> dict:
    """F11, F12, F33 and F34 from S1 and S2."""
    i1, i2 = abs(s1) ** 2, abs(s2) ** 2
    return {"f11": (i2 + i1) / 2, "f12": (i2 - i1) / 2,
            "f33": (s2 * np.conj(s1)).real, "f34": (s2 * np.conj(s1)).imag}


# -- size distributions -------------------------------------------------------

def junge(r: np.ndarray, nu: float, rmin: float, rmax: float) -> np.ndarray:
    """Junge's law as OSOAA's hydrosols (its Eq. 11): zero at and below
    r_min, r^-nu up to r_max, zero above."""
    r = np.asarray(r, dtype=float)
    return np.where((r > rmin) & (r <= rmax), r ** -nu, 0.0)


def lognormal(r: np.ndarray, rm: float, sigma: float) -> np.ndarray:
    """The log-normal law (OSOAA's Eq. 12)."""
    r = np.asarray(r, dtype=float)
    b = np.log(r / rm) / sigma
    return np.exp(-b * b / 2) / (r * sigma * math.sqrt(2 * math.pi))


def osoaa_steps(alpha: np.ndarray) -> np.ndarray:
    """The step OSOAA's GRANU uses at each size parameter of its grid."""
    alpha = np.asarray(alpha, dtype=float)
    step = np.full(alpha.shape, 0.0001)
    step[alpha > 0.10] = 0.001
    step[alpha > 1.0] = 0.01
    step[alpha > 10.0] = 0.05
    step[alpha > 30.0] = 0.10
    step[alpha > 100.0] = 1.00
    return step


def distribution(alpha, weights, qext, qsca, f=None):
    """Sum over spheres of size parameters alpha, each with number
    weight (N(r) dr) and efficiencies: the number of particles, the
    extinction and scattering cross sections per particle in units of
    (lambda / 2 pi)^2 times pi, and F weighted by each sphere's
    scattering cross section, normalised by the total."""
    alpha = np.asarray(alpha, dtype=float)
    w = np.asarray(weights, dtype=float)
    area = w * alpha**2
    out = {"number": float(w.sum()),
           "ext": float(np.sum(area * qext)), "sca": float(np.sum(area * qsca))}
    if f is not None:
        k = area * qsca
        out["f"] = {name: (k[:, None] * v).sum(0) / out["sca"]
                    for name, v in f.items()}
    return out


# -- a ScatteringMatrix -------------------------------------------------------

def scattering_matrix(angles_deg, f, source):
    """A jerlov.ScatteringMatrix from summed Mueller elements."""
    import jerlov
    f11 = np.asarray(f["f11"])
    return jerlov.ScatteringMatrix(
        angles_deg=np.asarray(angles_deg, dtype=float),
        f12=np.asarray(f["f12"]) / f11, f22=np.ones_like(f11),
        f33=np.asarray(f["f33"]) / f11, f34=np.asarray(f["f34"]) / f11,
        f44=np.asarray(f["f33"]) / f11, source=source)


# -- check 1: Wiscombe (1979), Appendix III -----------------------------------

def wiscombe1979(path_in, path_out):
    """Rows of the transcribed Appendix III beside the tool."""
    with open(path_in, newline="") as fh:
        rows = list(csv.DictReader(fh))
    out = []
    cases = {}
    for r in rows:
        cases.setdefault((r["x"], r["m_re"], r["m_im"]), []).append(r)
    for (xs, mre, mim), rs in cases.items():
        x, m = float(xs), complex(float(mre), -float(mim))
        angles = [float(r["angle"]) for r in rs if r["angle"] != ""]
        mu = np.cos(np.radians(angles))
        s = sphere(x, m, mu)
        k = 0
        for r in rs:
            o = dict(r)
            if r["angle"] == "":
                o.update(t_qext=f"{s['qext']:.9e}", t_qsca=f"{s['qsca']:.9e}",
                         t_qabs=f"{s['qabs']:.9e}", t_g=f"{s['g']:.9e}")
            else:
                s1, s2 = s["s1"][k], s["s2"][k]
                i1, i2 = abs(s1)**2, abs(s2)**2
                o.update(t_s1_re=f"{s1.real:.9e}", t_s1_im=f"{s1.imag:.9e}",
                         t_s2_re=f"{s2.real:.9e}", t_s2_im=f"{s2.imag:.9e}",
                         t_intensity=f"{(i1 + i2) / 2:.9e}",
                         t_polarisation=f"{(i2 - i1) / (i2 + i1):.9e}")
                k += 1
            out.append(o)
    names = ["t_qext", "t_qsca", "t_qabs", "t_g", "t_s1_re", "t_s1_im",
             "t_s2_re", "t_s2_im", "t_intensity", "t_polarisation"]
    out = [{**o, **{n: o.get(n, "") for n in names}} for o in out]
    _write(path_out, out)


# -- check 1b: Wiscombe's MVTstNew --------------------------------------------

_NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?"


def read_mvtstnew(path):
    """The test cases' inputs and answers from MVTstNew.f's BLOCK DATA
    CHEKMI: x, m, Q_ext, Q_sca, g Q_sca, S(0), S(180), S1 and S2 at
    0, 30, ..., 180 degrees."""
    text = pathlib.Path(path).read_text()
    block = text[text.index("BLOCK DATA CHEKMI"):]
    # join continuation lines (column 6 non-blank)
    lines = []
    for line in block.splitlines():
        if line[:1] in ("c", "C", "!"):
            continue
        if len(line) > 5 and line[5] not in (" ", "0") and lines:
            lines[-1] += " " + line[6:]
        else:
            lines.append(line)
    body = "\n".join(lines)

    def num(s):
        return float(s.replace("D", "E").replace("d", "e"))

    def cplx(s):
        a, b = re.findall(_NUM, s)
        return complex(num(a), num(b))

    cases = {}
    for k in range(1, 20):
        c = {}
        c["x"] = num(re.search(rf"TestXX\({k}\)\s*/\s*({_NUM})\s*/",
                               body).group(1))
        c["m"] = cplx(re.search(rf"TestCR\({k}\)\s*/\s*(\([^)]*\))", body)
                      .group(1))
        for key in ("QE", "QS", "GQ"):
            c[key] = num(re.search(rf"Test{key}\({k}\)\s*/\s*({_NUM})\s*/",
                                   body).group(1))
        for key in ("SF", "SB"):
            c[key] = cplx(re.search(rf"Test{key}\({k}\)\s*/\s*(\([^)]*\))",
                                    body).group(1))
        m = re.search(rf"DATA\s*\(\s*TestS1\(\s*I,\s*{k}\s*\),\s*TestS2\(\s*I,"
                      rf"\s*{k}\s*\),\s*I\s*=\s*1,\s*7\s*\)\s*/(.*?)/", body,
                      re.S)
        pairs = re.findall(r"\(([^)]*)\)", m.group(1))
        vals = [cplx("(" + p + ")") for p in pairs]
        c["S1"], c["S2"] = vals[0::2], vals[1::2]
        cases[k] = c
    return cases


def mvtstnew(path_in, path_out):
    cases = read_mvtstnew(path_in)
    angles = np.arange(0, 181, 30.0)
    mu = np.cos(np.radians(angles))
    mu[-1] = -1.0
    mu[3] = 0.0
    out = []
    for k, c in cases.items():
        if c["m"] == 0:            # perfectly conducting, not posed
            continue
        s = sphere(c["x"], c["m"], mu)
        ref = abs(c["SF"])
        mine = {"QE": s["qext"], "QS": s["qsca"], "GQ": s["g"] * s["qsca"]}
        for key in ("QE", "QS", "GQ"):
            out.append(_mv_row(k, c, key, "", c[key], mine[key], 0.0))
        for key, v in (("SF", s["s1"][0]), ("SB", s["s1"][-1])):
            for part in ("re", "im"):
                out.append(_mv_row(k, c, key, part, getattr(c[key], _p(part)),
                                   getattr(v, _p(part)), ref))
        for j, angle in enumerate(angles):
            for key, arr in (("S1", s["s1"]), ("S2", s["s2"])):
                for part in ("re", "im"):
                    out.append(_mv_row(k, c, key, part,
                                       getattr(c[key][j], _p(part)),
                                       getattr(arr[j], _p(part)), ref,
                                       angle))
    _write(path_out, out)


def _p(part):
    return "real" if part == "re" else "imag"


def _mv_row(k, c, key, part, wiscombe, tool, ref, angle=""):
    return {"case": k, "x": f"{c['x']:g}", "m_re": f"{c['m'].real:g}",
            "m_im": f"{-c['m'].imag:g}", "quantity": key, "part": part,
            "angle": "" if angle == "" else f"{angle:g}",
            "wiscombe": f"{wiscombe:.6e}", "tool": f"{tool:.9e}",
            "s_forward_abs": f"{ref:.6e}" if ref else ""}


# -- checks 2 and 3: OSOAA ----------------------------------------------------

def read_osoaa_mie(path):
    """OSOAA's unformatted Mie file (its SOS_MIE): header (m_re, m_im,
    alpha_F, Gauss angles), then per size parameter alpha, Q_ext, Q_sca
    (single precision), g (double) and I, Q, U at the 2N+1 angles."""
    raw = pathlib.Path(path).read_bytes()
    pos = 0

    def record():
        nonlocal pos
        (n,) = struct.unpack_from("<i", raw, pos)
        body = raw[pos + 4:pos + 4 + n]
        pos += n + 8
        return body

    head = record()
    m_re, m_im, alpha_f = struct.unpack_from("<3d", head)
    (nbmu,) = struct.unpack_from("<i", head, 24)
    k = 2 * nbmu + 1
    rows = []
    while pos < len(raw):
        body = record()
        alpha, qext, qsca = struct.unpack_from("<3f", body)
        (g,) = struct.unpack_from("<d", body, 12)
        arr = np.frombuffer(body, dtype="<f4", offset=20, count=3 * k)
        rows.append((alpha, qext, qsca, g, arr[:k], arr[k:2 * k],
                     arr[2 * k:]))
    return {"m": complex(m_re, m_im), "alpha_f": alpha_f, "nbmu": nbmu,
            "rows": rows}


def read_osoaa_angles(path):
    """The cosines of OSOAA's Mie angles (MIE_UsedAngles.txt): index,
    cosine, weight."""
    cos = {}
    for line in pathlib.Path(path).read_text().splitlines():
        parts = line.split()
        if len(parts) == 3 and re.fullmatch(r"-?\d+", parts[0]):
            cos[int(parts[0])] = float(parts[1].replace("D", "E"))
    return cos


def _f32(v):
    return float(np.float32(v))


def osoaa_grid(alpha_f: float) -> list[float]:
    """The size parameters, in double precision, at which OSOAA's SOS_MIE
    computes: from 0.0001 by steps written as single-precision literals
    (0.0001, 0.001 above 0.1, 0.01 above 1, 0.05 above 10, 0.1 above 30,
    1 above 100) while not past alpha_F. The file keeps them in single
    precision only."""
    rules = ((100.0, _f32(1.0)), (30.0, _f32(0.1)), (10.0, _f32(0.05)),
             (1.0, _f32(0.01)), (0.1, _f32(0.001)))
    alpha, out = 0.0001, []
    while True:
        step = _f32(0.0001)
        for threshold, s in rules:
            if alpha > threshold:
                step = s
                break
        out.append(alpha)
        alpha += step
        if not alpha <= alpha_f:
            return out


def osoaa_sphere(mie_path, angles_path):
    """Check 2: each size parameter of the file beside the tool, one row
    per size parameter: Q_ext, Q_sca and g of both, and over OSOAA's
    I, Q and U at its angles the number of values, the number within
    1e-5 of the value plus 1e-7 of the largest I, and the largest
    ratios of the difference to that and to 1e-3 of the value plus the
    same floor. OSOAA's values at index j are at the scattering cosine
    RMU(j), normalised by 2 / (Q_sca alpha^2), with U = 2 Re(S1 S2*)
    times the same: its forward peak lies at index +N (cosine 1) and its
    smallest spheres follow Rayleigh's U = 1.5 mu. Index 0 is left out:
    OSOAA_HYDROSOLS.F sets the cosines at +-1 .. N only, so its value
    there is undefined."""
    f = read_osoaa_mie(mie_path)
    cosines = read_osoaa_angles(angles_path)
    nb = f["nbmu"]
    rmu = np.array([math.copysign(cosines[abs(j)], j) if j else 0.0
                    for j in range(-nb, nb + 1)])
    m = complex(f["m"].real, f["m"].imag)
    grid = osoaa_grid(f["alpha_f"])
    if len(grid) != len(f["rows"]) or any(
            np.float32(x) != np.float32(r[0]) for x, r in zip(grid, f["rows"])):
        raise ValueError("OSOAA's grid not reproduced")
    out = []
    for x, (alpha, qe, qs, g, imie, qmie, umie) in zip(grid, f["rows"]):
        s = sphere(x, m, rmu)
        coef = 2.0 / (s["qsca"] * x * x)
        i1, i2 = abs(s["s1"])**2, abs(s["s2"])**2
        keep = np.arange(2 * nb + 1) != nb
        tool = np.concatenate([
            (coef * (i1 + i2))[keep], (coef * (i2 - i1))[keep],
            (coef * 2 * (s["s1"] * np.conj(s["s2"])).real)[keep]])
        osoaa = np.concatenate([imie[keep], qmie[keep],
                                umie[keep]]).astype(float)
        floor = 1e-7 * float(np.max(np.abs(imie[keep])))
        d = np.abs(tool - osoaa)
        tol5 = 1e-5 * np.abs(osoaa) + floor
        tol3 = 1e-3 * np.abs(osoaa) + floor
        out.append({"alpha": f"{x:.12g}",
                    "qext_osoaa": f"{qe:.7e}", "qext_tool": f"{s['qext']:.9e}",
                    "qsca_osoaa": f"{qs:.7e}", "qsca_tool": f"{s['qsca']:.9e}",
                    "g_osoaa": f"{g:.12e}", "g_tool": f"{s['g']:.12e}",
                    "values": d.size, "within": int(np.sum(d <= tol5)),
                    "worst_1e5": f"{float(np.max(d / tol5)):.4g}",
                    "worst_1e3": f"{float(np.max(d / tol3)):.4g}"})
    return out


def read_hyd_log(path):
    """From OSOAA's -HYD.Log, its GRANU block: wavelength in the water,
    the law and its parameters, the number of particles, the cross
    sections per particle, and P11, P12, P33 at each angle index."""
    text = pathlib.Path(path).read_text(errors="replace")
    block = text[text.index("* SUBROUTINE GRANU"):]
    block = block[:block.index("* HYDROSOL COMPUTATIONS")] \
        if "* HYDROSOL COMPUTATIONS" in block else block

    def value(label):
        m = re.search(re.escape(label) + r"\s*:?\s*(" + _NUM + ")", block)
        return float(m.group(1).replace("D", "E"))

    out = {"wa": value("Wavelength in microns"),
           "number": value("Number of particles (by unit volume micron^3)"),
           "ext": value("Extinction cross-section (mic^2) - no trunca. "
                        "applied:"),
           "sca": value("Scattering cross-section (mic^2) - no trunca. "
                        "applied:")}
    if "Junge's Law" in block:
        out["law"] = ("junge", value("R0 in microns"), value("Slope"),
                      value("RMAX in microns"))
    else:
        out["law"] = ("lognormal", value("rm in microns"), value("sig"))
    rows = []
    started = False
    for line in block.splitlines():
        if "P33(mu)" in line:
            started = True
            continue
        parts = line.split()
        if started and len(parts) == 4:
            try:
                rows.append([float(v) for v in parts])
            except ValueError:
                break
        elif started and rows and not parts:
            break
    out["table"] = rows
    return out


def osoaa_granu(mie_path, angles_path, log_path):
    """Check 3: OSOAA's GRANU sum (OSOAA_PARTICLES_RAD.F) done again with
    the tool's efficiencies and phase functions at OSOAA's double-
    precision size parameters, and OSOAA's own single-precision ones
    for the radius, the steps and the stopping rule, as GRANU declares
    them. Rows: the number of particles and the cross sections per
    particle, then P11, P12 and P33 at each angle index but 0."""
    f = read_osoaa_mie(mie_path)
    log = read_hyd_log(log_path)
    cosines = read_osoaa_angles(angles_path)
    nb = f["nbmu"]
    rmu = np.array([math.copysign(cosines[abs(j)], j) if j else 0.0
                    for j in range(-nb, nb + 1)])
    grid = osoaa_grid(f["alpha_f"])
    m = complex(f["m"].real, f["m"].imag)
    wa, law = log["wa"], log["law"]
    kmat1 = kmat2 = somme = 0.0
    p11 = np.zeros(2 * nb + 1)
    p12 = np.zeros(2 * nb + 1)
    p33 = np.zeros(2 * nb + 1)
    pas = np.float32(0.0001)
    for x, row in zip(grid, f["rows"]):
        alpha = np.float32(row[0])
        r = float(alpha) * wa / 2.0 / math.pi
        if float(alpha) >= f["alpha_f"] - float(pas):
            break
        if alpha > np.float32(0.10):
            pas = np.float32(0.001)
        if alpha > np.float32(1.00):
            pas = np.float32(0.01)
        if alpha > np.float32(10.0):
            pas = np.float32(0.05)
        if alpha > np.float32(30.0):
            pas = np.float32(0.10)
        if alpha > np.float32(100.0):
            pas = np.float32(1.00)
        if law[0] == "lognormal":
            b = math.log(r / law[1]) / law[2]
            nr = math.exp(-b * b / 2.0) / (r * law[2] * math.sqrt(2 * math.pi))
        else:
            r0, nu, rmax = law[1], law[2], law[3]
            if r > rmax:
                break
            nr = 0.0 if r <= r0 else r ** -nu
        s = sphere(x, m, rmu)
        coef = 2.0 / (s["qsca"] * x * x)
        i1, i2 = abs(s["s1"]) ** 2, abs(s["s2"]) ** 2
        pr = wa * float(pas) / 2.0 / math.pi
        x1 = nr * pr * math.pi * r ** 2
        kmat1 += x1 * s["qext"]
        kmat2 += s["qsca"] * x1
        x1 = s["qsca"] * x1
        p11 += coef * (i1 + i2) * x1
        p12 += coef * (i2 - i1) * x1
        p33 += coef * 2 * (s["s1"] * np.conj(s["s2"])).real * x1
        somme += nr * pr
    p11, p12, p33 = p11 / kmat2, p12 / kmat2, p33 / kmat2
    out = [{"quantity": q, "angle_deg": "", "osoaa": f"{log[k]:.15e}",
            "tool": f"{v:.15e}"}
           for q, k, v in (("number", "number", somme),
                           ("ext_cross_section", "ext", kmat1 / somme),
                           ("sca_cross_section", "sca", kmat2 / somme))]
    table = log["table"]
    for j in range(2 * nb + 1):
        if j == nb:
            continue
        teta, o11, o12, o33 = table[j]
        for q, o, t in (("p11", o11, p11[j]), ("p12", o12, p12[j]),
                        ("p33", o33, p33[j])):
            out.append({"quantity": q, "angle_deg": f"{teta:.2f}",
                        "osoaa": f"{o:.4e}", "tool": f"{t:.9e}"})
    return out


def fine_distribution(law, wa, m, nodes_per_e=200):
    """The tool's own sum over a size distribution, for check 3's report:
    Gauss-Legendre in ln r (nodes_per_e nodes per factor e of radius)
    over the law's range (Junge: r_min to r_max; log-normal: five
    standard deviations either side), giving the number, the cross
    sections per particle and g weighted by scattering."""
    if law[0] == "junge":
        lo, hi = math.log(law[1]), math.log(law[3])
    else:
        lo = math.log(law[1]) - 5 * law[2]
        hi = math.log(law[1]) + 5 * law[2]
    n = max(int((hi - lo) * nodes_per_e), 64)
    t, w = np.polynomial.legendre.leggauss(n)
    lnr = (hi - lo) / 2 * t + (hi + lo) / 2
    w = w * (hi - lo) / 2
    r = np.exp(lnr)
    if law[0] == "junge":
        nr = r ** -law[2]
    else:
        nr = lognormal(r, law[1], law[2])
    dn = nr * r * w                                  # N(r) dr
    qe, qs, g = (np.array(v) for v in zip(*[
        (d["qext"], d["qsca"], d["g"])
        for d in (sphere(2 * math.pi * ri / wa, m) for ri in r)]))
    area = math.pi * r ** 2 * dn
    number = float(dn.sum())
    return {"number": number, "ext": float((area * qe).sum()) / number,
            "sca": float((area * qs).sum()) / number,
            "g": float((area * qs * g).sum() / (area * qs).sum())}


def read_pm_asymmetry(path):
    """The asymmetry factor OSOAA prints in PM_PHYTO.txt."""
    text = pathlib.Path(path).read_text()
    return float(re.search(r"ASYMMETRY FACTOR \(no truncation\)\s*:\s*(" +
                           _NUM + ")", text).group(1))


def _write(path, rows):
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    part = sys.argv[1]
    if part == "wiscombe1979":
        wiscombe1979(sys.argv[2], sys.argv[3])
    elif part == "mvtstnew":
        mvtstnew(sys.argv[2], sys.argv[3])
    elif part == "osoaa_sphere":
        _write(sys.argv[4], osoaa_sphere(sys.argv[2], sys.argv[3]))
    elif part == "osoaa_granu":
        _write(sys.argv[5], osoaa_granu(sys.argv[2], sys.argv[3],
                                        sys.argv[4]))
    else:
        raise SystemExit(f"unknown part {part}")
