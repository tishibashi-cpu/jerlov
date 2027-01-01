"""Timing and full angular outputs for fresh CPU and Metal processes."""
import json
import os
import platform
import sys
import time
from pathlib import Path

import numpy as np

import jerlov as jr
from benchmark_spectral import arrays, inputs


def main():
    dest = Path(sys.argv[1])
    dest.mkdir(exist_ok=True, parents=True)
    device = os.getenv("JERLOV_MIE_DEVICE", "cpu")
    info = dict(device=device, workers=os.getenv("JERLOV_WORKERS"), numpy=np.__version__,
                python=platform.python_version(), backend=jr._backend.active, cases={})
    for case in ('log', 'junge', 'large', 'forward', 'weak', 'narrow', 'below', 'above'):
        _, model, kw = inputs('large' if case in ('forward', 'weak') else case)
        if case in ('below', 'above'):
            x = 999 if case == 'below' else 1001
            kw.update(r_max_um=x*.55/(2*np.pi*1.34))
        if case == 'forward':
            kw.update(r_min_um=70., r_max_um=100., slope=3.5, refractive_index=1.15+.002j)
        if case == 'narrow':
            kw.update(r_min_um=99.9999, r_max_um=100., refractive_index=1.05+0j)
        if case == 'weak':
            kw.update(r_max_um=15., refractive_index=1.001+0j)
        wl = 450. if case in ('large', 'forward') else 550.
        times = []
        for i in range(4):
            start = time.perf_counter()
            r = getattr(jr, model)(wl, **kw)
            times.append(time.perf_counter()-start)
            data = dict(arrays(r, ''))
            if not i:
                first = data
            for k, a in data.items():
                assert np.isfinite(a).all()
                np.testing.assert_array_equal(a, first[k])
        np.savez(dest / (case+'.npz'), **data)
        info['cases'][case] = dict(seconds=times, nodes=int(r.inputs['nodes']), wavelength=wl)
        selected = r.inputs.get("angular_backend", "cpu-fp64")
        info["cases"][case]["selected"] = selected
        if selected == "metal-fp32":
            import _jerlov_metal
            info['hardware'] = _jerlov_metal.device()
        print(case, times, flush=True)
        (dest / 'times.json').write_text(json.dumps(info, indent=2))


if __name__ == '__main__':
    main()
