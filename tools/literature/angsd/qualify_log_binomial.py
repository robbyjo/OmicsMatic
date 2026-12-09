"""Check the packaged ANGSD coefficient against its GNU libc 2.39 Linux oracle."""
import argparse
import ctypes
import functools
import hashlib
import json
import math
import os
from pathlib import Path
import random
import struct
import subprocess
import tempfile

DRIVER = """
import java.io.*;
import java.lang.invoke.*;
public class Coefficients {
    public static void main(String[] args) throws Throwable {
        Class<?> model = Class.forName("org.jlinalg.cli.AngsdLogBinomial");
        var lookup = MethodHandles.privateLookupIn(model, MethodHandles.lookup());
        var signature = MethodType.methodType(double.class, int.class, int.class);
        var coefficient = lookup.findStatic(model, "logChoose", signature);
        var in = new DataInputStream(new BufferedInputStream(System.in));
        var out = new DataOutputStream(new BufferedOutputStream(System.out));
        for (int i = in.readInt(); i > 0; i--) {
            out.writeDouble((double) coefficient.invokeExact(in.readInt(), in.readInt()));
        }
        out.flush();
    }
}
"""


def cases():
    for depth in range(201):
        for errors in range(depth + 1):
            yield depth, errors
    rng = random.Random(0x7612)
    for depth in range(201, 65537):
        for errors in (1, depth // 2, depth - 1):
            yield depth, errors
    for _ in range(65536):
        # n+1 must fit in int in ANGSD's original C expression.
        depth = rng.randrange(65537, 2**31 - 1)
        yield depth, rng.randrange(1, depth)
    yield 2**31 - 2, 100000


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def qualify(jar):
    libc = os.confstr("CS_GNU_LIBC_VERSION")
    if libc != "glibc 2.39":
        raise RuntimeError(f"This ANGSD reference profile requires glibc 2.39. Found {libc}.")
    libm = Path("/lib/x86_64-linux-gnu/libm.so.6")
    lgamma = ctypes.CDLL(str(libm)).lgamma
    lgamma.argtypes = [ctypes.c_double]
    lgamma.restype = ctypes.c_double

    @functools.lru_cache(maxsize=200000)
    def log_factorial(n):
        return lgamma(n + 1.0)

    pairs = list(cases())
    with tempfile.TemporaryDirectory(prefix="angsd-coefficients-") as temp:
        source = Path(temp) / "Coefficients.java"
        source.write_text(DRIVER)
        raw = subprocess.run(["java", "-XX:-UsePerfData", "--class-path", str(jar), str(source)],
                             input=struct.pack(">i", len(pairs)) + b"".join(
                                 struct.pack(">ii", *pair) for pair in pairs),
                             stdout=subprocess.PIPE, check=True).stdout

    counts = {"default": 0, "higher": 0}
    matches = dict(counts)
    max_abs = max_input_ulps = 0.0
    for (depth, errors), (actual,) in zip(pairs, struct.iter_unpack(">d", raw), strict=True):
        terms = [log_factorial(depth), log_factorial(errors), log_factorial(depth - errors)]
        reference = 0.0 if errors in (0, depth) else terms[0] - terms[1] - terms[2]
        group = "default" if depth <= 200 else "higher"
        counts[group] += 1
        matches[group] += int(actual == reference)
        if not math.isfinite(actual):
            raise ArithmeticError(f"Nonfinite coefficient at depth {depth}, errors {errors}")
        if group == "higher":
            error = abs(actual - reference)
            max_abs = max(max_abs, error)
            max_input_ulps = max(max_input_ulps, error / sum(math.ulp(x) for x in terms))
    if counts["default"] != matches["default"]:
        raise ArithmeticError("Default-depth coefficients differ from the pinned Linux oracle")
    return dict(package_sha256=sha(jar), oracle=libc, libm_sha256=sha(libm),
                default_cases=counts["default"], default_exact=matches["default"],
                higher_cases=counts["higher"], higher_exact=matches["higher"],
                higher_max_absolute_error=max_abs, higher_max_error_over_sum_input_ulps=max_input_ulps,
                high_depth_design="Depths 201 through 65536 at k=1, floor(n/2), n-1; then 65536 seeded larger depth/error pairs and a near-INT_MAX case.",
                scope="Default depths were exhaustive. Higher depths were sampled. A higher-depth libm rounding difference can change the final digits of an ML jackknife.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jar", type=Path)
    print(json.dumps(qualify(parser.parse_args().jar.resolve(strict=True)), indent=2))
