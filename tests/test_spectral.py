import numpy as np
import pytest
import jerlov as j

kw = dict(slope=4., r_min_um=.05, r_max_um=.1, refractive_index=1.05+.001j,
          medium_refractive_index=1.34)


@pytest.mark.parametrize("model", ["mie_junge", "mie_lognormal",
                                   "spheroid_junge", "spheroid_lognormal"])
def test_reference(model):
    p = kw.copy()
    if model.startswith("spheroid"):
        p["aspect_ratio"] = 2.
    if model.endswith("lognormal"):
        for key in ("slope", "r_min_um", "r_max_um"):
            del p[key]
        p.update(r_mode_um=.06, sigma=.06)
    s = j.ScatteringSweep()
    a, b = s.run([550, 550], model=model, **p)
    ref = getattr(j, model)(550, **p)
    np.testing.assert_array_equal(a.phase_values, ref.phase_values)
    assert not a.phase_values.flags.writeable
    a.phase_values.setflags(write=True)
    a.phase_values[:] = 0
    np.testing.assert_array_equal(b.phase_values, ref.phase_values)
    np.testing.assert_array_equal(s.run([550], model=model, **p)[0].phase_values,
                                  ref.phase_values)
    assert s.cache_info()["hits"] == 2


def test_order_and_limit():
    s = j.ScatteringSweep(1, parallel_bands=True)
    p = dict(kw, refractive_index=[1.05, 1.06], medium_refractive_index=[1.34, 1.35])
    a, b = s.run([550, 550], **p)
    assert not np.array_equal(a.phase_values, b.phase_values)
    assert s.cache_info()["size"] == 1
    s.clear()
    assert s.cache_info()["misses"] == 0
    t = j.ScatteringSweep(0)
    assert len(list(t.iter_results([550, 500], **kw))) == 2
    assert t.cache_info()["size"] == 0


def test_invalid():
    with pytest.raises(ValueError):
        j.ScatteringSweep(True)
    s = j.ScatteringSweep()
    for wavelengths in ([], [True], [np.nan]):
        with pytest.raises(ValueError):
            s.run(wavelengths, **kw)
    with pytest.raises(ValueError):
        s.run([500], **dict(kw, refractive_index=[1., 2.]))
    with pytest.raises(ValueError):
        s.run([500], **dict(kw, slope=True))


def test_exact_growth():
    from jerlov import _mie
    mu = np.linspace(-1, 1, 9)
    _mie._angular_cached(mu, 10, exact=True)
    _mie._angular_cached(mu, 11, exact=True)
    assert next(iter(_mie._ANGULAR.values()))[0].shape[0] == 11
