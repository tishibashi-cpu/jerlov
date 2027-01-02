# jerlov-native

Optional C++ kernels for [jerlov](https://github.com/tishibashi-cpu/jerlov), the inherent optical
properties of the Jerlov water types. It has no functions of its own to call: with it installed, jerlov
1.48.0 or later uses it for

- the coefficients of Mie scattering,
- the recurrence behind the orientation average of spheroids,
- the table lookups of the Monte Carlo light field.

```sh
pip install jerlov jerlov-native
python -c "from jerlov import _backend; print(_backend.active)"   # cpp
```

Results differ from those of the Python equations, which stay the reference, by rounding only. Set
`JERLOV_BACKEND=python` before starting Python to go back to them, and `JERLOV_WORKERS` to use more
than one core. jerlov's own README describes both.

Where there is no wheel for a machine, pip builds the extension, which takes a C++17 compiler. The
experimental Apple GPU path is not in the wheels; it is built from the source with
`JERLOV_BUILD_METAL=1`.
