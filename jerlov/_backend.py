"""Select once, at import. Only a missing optional module is ignored."""
import importlib
import os

mode = os.environ.get("JERLOV_BACKEND", "auto").lower()
if mode not in ("python", "cpp", "auto"):
    raise ValueError("JERLOV_BACKEND must be python, cpp or auto")

native = None
if mode != "python":
    try:
        native = importlib.import_module("_jerlov_native_v1")
    except ModuleNotFoundError as error:
        if error.name != "_jerlov_native_v1":
            raise
        if mode == "cpp":
            raise ImportError(
                "JERLOV_BACKEND=cpp requires jerlov-native. Run "
                "'python -m pip install ./native' from the source tree."
            ) from error

active = "cpp" if native is not None else "python"

mie_device = os.environ.get("JERLOV_MIE_DEVICE", "cpu").lower()
if mie_device not in ("cpu", "metal", "auto", "adaptive"):
    raise ValueError("JERLOV_MIE_DEVICE must be cpu, metal, auto or adaptive")
metal = None
if mie_device == "metal":
    if native is None:
        raise ImportError("Metal requires the native Mie extension")
    try:
        metal = importlib.import_module("_jerlov_metal")
    except ModuleNotFoundError as error:
        raise ImportError("Build native with JERLOV_BUILD_METAL=1") from error


def angular_device(x_max, nodes):
    """Conservative M3 heuristic. Never require Metal in auto mode."""
    if mie_device not in ("auto", "adaptive"):
        return metal
    # x_max approximates the angular expansion width. Avoid small
    # products and very narrow distributions even at large x_max.
    if native is None or nodes < 200 or x_max < 200:
        return None
    if mie_device == "auto" and (x_max < 320 or x_max * nodes < 120_000):
        return None
    try:
        device = importlib.import_module("_jerlov_metal")
    except (ImportError, OSError):
        return None
    if mie_device == "adaptive":
        from . import _autotune
        if not _autotune.use_metal(device, x_max, nodes):
            return None
    return device
