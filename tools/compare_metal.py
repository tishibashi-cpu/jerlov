"""Compare two benchmark_metal output directories, reference first."""
import json
import sys
from pathlib import Path
from statistics import median

import numpy as np


def compare(ref, trial):
    a, b = [json.loads((p / "times.json").read_text())["cases"] for p in (ref, trial)]
    assert a.keys() == b.keys()
    print("|Case|Nodes|CPU ms|Trial ms|Speedup|Scalar abs|Backscatter abs|Phase abs|Phase rel|Matrix abs|")
    print("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for case in a:
        t, u = [median(d[case]["seconds"][1:]) for d in (a, b)]
        assert a[case]["nodes"] == b[case]["nodes"]
        with np.load(ref / (case+".npz")) as x, np.load(trial / (case+".npz")) as y:
            assert x.files == y.files
            e = {k: np.max(abs(x[k]-y[k])) for k in x.files}
            assert np.isfinite(list(e.values())).all()
            assert e["angles_deg"] == e["matrix.angles_deg"] == 0
            scalar = max(e[k] for k in x.files[:5])
            matrix = max(e[k] for k in e if k.startswith("matrix.f"))
            phase = x["phase_values"]
            rel = np.max(abs(phase-y["phase_values"])/np.maximum(abs(phase), 1e-300))
            print(f"|{case}|{a[case]['nodes']}|{1000*t:.2f}|{1000*u:.2f}|{t/u:.3f}|"
                  f"{scalar:.3g}|{e['backscatter_ratio']:.3g}|{e['phase_values']:.3g}|"
                  f"{rel:.3g}|{matrix:.3g}|")


if __name__ == "__main__":
    compare(Path(sys.argv[1]), Path(sys.argv[2]))
