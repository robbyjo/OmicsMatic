"""Measure the packaged gsMap tail against original SciPy/NumPy at fixed binary64 statistics."""
import argparse
import hashlib
import json
import math
import subprocess
from pathlib import Path

import numpy as np
import scipy
from scipy.stats import cauchy

from run_upstream import verify_source

JAVA = """package org.jlinalg.cli;
import java.io.*;
public class TailPointProbe {
    public static void main(String[] args) throws IOException {
        DataInputStream input = new DataInputStream(new BufferedInputStream(System.in));
        DataOutputStream output = new DataOutputStream(new BufferedOutputStream(System.out));
        try {
            while (true) {
                double x = input.readDouble();
                output.writeDouble(GsMapCauchy.cauchyTail(x));
                output.writeDouble(GsMapCauchy.cauchyTail(-x));
            }
        } catch (EOFException finished) {
            output.flush();
        }
    }
}
"""
EXAMPLES = {
    "human_cs8_MCHC_HEP": "0x1.5701bebcc5d5dp+26",
    "human_cs8_MCHC_visceral_endoderm": "0x1.1bf4f24604411p+26",
    "human_cs8_MCHC_erythroid": "0x1.458e6a4836b2fp+23",
    "human_cs8_height_mesoderm": "0x1.69f08c0016c97p+45",
    "targeted_reciprocal_rounding_boundary": "0x1.1b17c67f2bae3p+44"
}
RANGES = [(1, 2.4375), (2.4375, 8), (8, 64), (64, 1024), (1024, 1e5),
          (1e5, 1e7), (1e7, 1e10), (1e10, 1e13), (1e13, 1e15)]


def packaged(x, java_args):
    response = subprocess.run(java_args, input=x.astype(">f8").tobytes(), stdout=subprocess.PIPE,
                              check=True)
    out = np.frombuffer(response.stdout, dtype=">f8")
    if out.size != 2 * x.size:
        raise ValueError("Incomplete Java tail response")
    return out.reshape(-1, 2)


def compare(x, java_args):
    actual = packaged(x, java_args)
    expected = np.stack([1 - cauchy.cdf(x), 1 - cauchy.cdf(-x)], axis=1)
    abs_error = np.abs(actual - expected)
    rel_error = abs_error / expected
    log_error = np.abs(np.log10(actual) - np.log10(expected))
    row, col = np.unravel_index(np.argmax(log_error), log_error.shape)
    return {"positive_statistics": len(x), "comparisons_both_signs": 2 * len(x),
            "different_positive_p": int(np.count_nonzero(abs_error[:, 0])),
            "different_negative_p": int(np.count_nonzero(abs_error[:, 1])),
            "max_abs_p": float(abs_error.max()), "max_relative_p": float(rel_error.max()),
            "max_absolute_log10_p": float(log_error.max()),
            "example_at_max_log_error": {"statistic_hex": float(x[row] if col == 0 else -x[row]).hex(),
                                          "original_p": float(expected[row, col]), "packaged_p": float(actual[row, col])}}


def midpoint_inputs(low, high, rng):
    # The SVML reciprocal branch adds a residual to binary64 pi/2. Select the
    # inputs near rounding midpoints of that final addition, then test neighbors.
    ulp = np.longdouble(2) ** -52
    lower = max(0, int(np.arctan(np.longdouble(1) / high) / ulp) - 2)
    upper = int(np.arctan(np.longdouble(1) / low) / ulp) + 3
    positions = (np.arange(lower, upper + 1) if upper - lower <= 50000
                 else rng.integers(lower, upper + 1, size=50000))
    delta = (positions.astype(np.longdouble) + np.longdouble(.5)) * ulp
    center = (np.longdouble(1) / np.tan(delta)).astype(np.float64).view(np.uint64)
    around = np.unique(np.concatenate([center + n if n >= 0 else center - (-n) for n in range(-5, 6)]))
    values = around.view(np.float64)
    return values[(values >= low) & (values <= high)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    verify_source()
    if args.out.exists() or (args.workdir.exists() and any(args.workdir.iterdir())):
        raise ValueError("Supply a new result file and empty work directory")
    args.workdir.mkdir(parents=True, exist_ok=True)
    src = args.workdir / "TailPointProbe.java"
    src.write_text(JAVA, encoding="utf-8")
    jar = args.jar.resolve()
    subprocess.run(["javac", "-cp", str(jar), "-d", str(args.workdir), str(src)], check=True)
    import os
    cmd = ["java", "-cp", os.pathsep.join([str(args.workdir), str(jar)]), "org.jlinalg.cli.TailPointProbe"]
    rng_random = np.random.default_rng(647431)
    rng_midpoint = np.random.default_rng(43982809)
    sweeps = []
    for low, high in RANGES:
        values = np.exp(rng_random.uniform(math.log(low), math.log(high), size=150000))
        row = {"interval": [low, high], "random_log_uniform": compare(values, cmd)}
        if low >= 8:
            row["targeted_rounding_boundaries"] = compare(midpoint_inputs(low, high, rng_midpoint), cmd)
        sweeps.append(row)
    examples = {}
    for name, stat in EXAMPLES.items():
        x = float.fromhex(stat)
        ref = float(1 - cauchy.cdf(x))
        packed = float(packaged(np.array([x]), cmd)[0, 0])
        angle = math.pi / 2 - math.atan(1 / x)
        plain = 1 - (.5 + (1 / math.pi) * angle)
        examples[name] = {"statistic_hex": stat, "numpy_atan_hex": float(np.arctan(x)).hex(),
                          "system_libm_atan_hex": math.atan(x).hex(), "reciprocal_atan_hex": angle.hex(),
                          "original_p": ref, "packaged_p": packed, "system_reciprocal_p": plain,
                          "absolute_log10_p_difference": abs(math.log10(ref) - math.log10(packed))}
    sources = {"numpy_loop_dispatch": "https://github.com/numpy/numpy/blob/v1.26.4/numpy/core/src/umath/loops_umath_fp.dispatch.c.src",
               "avx512_kernel": "https://github.com/numpy/SVML/blob/1b21e453f6b1ba6a6aca392b1d810d9d41576123/linux/avx512/svml_z0_atan_d_la.s"}
    out = {"jar_sha256": hashlib.sha256(jar.read_bytes()).hexdigest(), "scipy": scipy.__version__,
           "numpy": np.__version__, "avx512_skx": bool(np.core._multiarray_umath.__cpu_features__.get("AVX512_SKX")),
           "sources": sources, "study_and_boundary_examples": examples, "sweeps": sweeps,
           "interpretation": "Each test supplied the same statistic directly to the shipped Java Cauchy-tail method and original SciPy CDF. Both signs were tested in the ordinary gsMap CDF range. Forced rounding-boundary inputs expose remaining platform differences in very small probabilities. The public-study aggregation comparison has its own ledger.",
           "counts": {}}
    for kind in ("random_log_uniform", "targeted_rounding_boundaries"):
        rows = [r[kind] for r in sweeps if kind in r]
        out["counts"][kind] = {"comparisons": sum(r["comparisons_both_signs"] for r in rows),
                               "different_p": sum(r["different_positive_p"] + r["different_negative_p"] for r in rows),
                               "max_abs_p": max(r["max_abs_p"] for r in rows),
                               "max_relative_p": max(r["max_relative_p"] for r in rows),
                               "max_absolute_log10_p": max(r["max_absolute_log10_p"] for r in rows)}
    args.out.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
