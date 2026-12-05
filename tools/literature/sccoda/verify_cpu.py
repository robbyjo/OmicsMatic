"""Verify the exact upstream scCODA HMC source, required numerical stack and CPU imports."""
import hashlib
import json
import os
import platform
import sys
from importlib.metadata import distribution, version
from pathlib import Path

os.environ.update(CUDA_VISIBLE_DEVICES="-1", TF_CPP_MIN_LOG_LEVEL="3", OPENBLAS_NUM_THREADS="1")
PINS = {"scCODA": "0.1.9", "tensorflow-cpu": "2.12.1", "tensorflow-probability": "0.20.1",
        "numpy": "1.23.5", "scipy": "1.10.1", "pandas": "1.5.3", "anndata": "0.8.0",
        "arviz": "0.12.1", "xarray": "2023.1.0", "xarray-einstats": "0.5.1", "patsy": "0.5.6",
        "matplotlib": "3.7.5", "h5py": "3.9.0", "netCDF4": "1.6.5"}
SOURCES = {"sccoda/util/comp_ana.py": "31b42fcadbb8ddd4ddf8bd9352f918747b8039dcbe92e86ec1c02b2df3456730",
           "sccoda/model/scCODA_model.py": "8f70db0e43acdeb10092f51907704d4c272b0e3885efc1aa8e6ba423b1709f0b",
           "sccoda/util/result_classes.py": "81f72e7aa4ae843984dd07297399134b1f964e69bf910f1020eb84073d924b89"}


def main():
    if sys.version_info[:2] != (3, 10):
        raise RuntimeError("The qualified CPU stack uses Python 3.10.")
    for pkg, pin in PINS.items():
        if version(pkg) != pin:
            raise RuntimeError(f"{pkg} version differs from {pin}")
    d = distribution("scCODA")
    for name, digest in SOURCES.items():
        if hashlib.sha256(Path(d.locate_file(name)).read_bytes()).hexdigest() != digest:
            raise RuntimeError("Scientific source differs from the pinned PyPI release: " + name)
    import anndata
    import arviz
    import netCDF4
    import tensorflow as tf
    import tensorflow_probability as tfp
    from sccoda.util.comp_ana import CompositionalAnalysis
    assert CompositionalAnalysis and anndata.AnnData and arviz.InferenceData and netCDF4.Dataset
    with tf.device("/CPU:0"):
        value = tfp.distributions.Normal(tf.constant(0., tf.float64), tf.constant(1., tf.float64)).mean().numpy()
    if value != 0.:
        raise RuntimeError("TensorFlow Probability CPU smoke test failed.")
    print(json.dumps({"tool": "scCODA", "license": "BSD-3-Clause", "versions": PINS,
                      "python": platform.python_version(), "platform": platform.machine(), "cpu_smoke": True,
                      "source_sha256": SOURCES,
                      "wheel_sha256": "5f48321bf951fcc8f3bb0c9a033b19cd00df030a2690f42fa1401fd9d10dfd35",
                      "sdist_sha256": "786692a5ca546985583784179a6b2d535a54b37b30892fb9e264c5e854585dac"}, indent=2))


if __name__ == "__main__":
    main()
