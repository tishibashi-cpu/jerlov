import os
import sys

from pybind11.setup_helpers import Pybind11Extension
from setuptools import setup

flags = (["/O2", "/fp:strict"] if sys.platform == "win32" else
         ["-O3", "-fno-fast-math", "-ffp-contract=off"])
extensions = [Pybind11Extension(
    "_jerlov_native_v1", ["kernels.cpp", "mie.cpp"],
    cxx_std=17, extra_compile_args=flags)]
if os.environ.get("JERLOV_BUILD_METAL") == "1":
    if sys.platform != "darwin":
        raise RuntimeError("JERLOV_BUILD_METAL requires macOS")
    extensions.append(Pybind11Extension(
        "_jerlov_metal", ["metal.cpp"], cxx_std=17,
        extra_compile_args=["-ObjC++", "-fobjc-arc", "-O3"],
        extra_link_args=["-framework", "Foundation", "-framework", "Metal",
                         "-framework", "MetalPerformanceShaders"]))
setup(packages=[], ext_modules=extensions)
