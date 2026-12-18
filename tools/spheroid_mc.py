"""Check 5 of DECISIONS.md section 188: a SpheroidScattering in the
Monte Carlo, against tools/polarised_underwater.py's own photons, as
section 169's check 4 (tools/mie_package_check.py's case).

    python tools/spheroid_mc.py --case W SUN PART.csv
    python tools/spheroid_mc.py --merge OUT.csv PART.csv ...

This is a tool for the checks, not part of the package.
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import mie_package_check as mpc  # noqa: E402
import polarised_underwater as pu  # noqa: E402

import jerlov  # noqa: E402

#: Equal-volume radii to 1.5 um at the tool's 450 nm (x_v 28).
SPHEROID_5 = dict(slope=4.0, r_min_um=0.05, r_max_um=1.5, aspect_ratio=2.0,
                  refractive_index=1.05 + 0.0005j,
                  medium_refractive_index=1.34)


def particles():
    return jerlov.spheroid_junge(pu.WAVELENGTH, **SPHEROID_5)


if __name__ == "__main__":
    args = sys.argv[1:]
    if args[:1] == ["--case"]:
        mpc._write(args[3], mpc.case(int(args[1]), float(args[2]),
                                     particles()))
    elif args[:1] == ["--merge"]:
        mpc.merge(args[1], args[2:])
    else:
        sys.exit(__doc__)
