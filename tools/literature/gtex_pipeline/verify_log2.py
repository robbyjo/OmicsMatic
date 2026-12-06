"""Check the packaged GTEx logarithm against the pinned NumPy AVX512_SKX runtime."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from numpy.core import _multiarray_umath

# Temporary callers exercise the shipped class and measure the AVX512 instructions
# NumPy uses to choose its polynomial interval. All inputs are synthetic.
JAVA = r"""package org.jlinalg.cli;
import java.io.*;
public final class CheckLog {
    public static void main(String[] args) throws Exception {
        try (var in = new DataInputStream(new BufferedInputStream(System.in));
             var out = new DataOutputStream(new BufferedOutputStream(System.out))) {
            if (args.length == 1 && args[0].equals("float")) {
                while (true) {
                    float x;
                    try { x = in.readFloat(); } catch (EOFException end) { break; }
                    out.writeFloat(GtexNumpyLog2.value(x));
                }
                return;
            }
            while (true) {
                double d;
                try { d = in.readDouble(); } catch (EOFException end) { break; }
                out.writeDouble(GtexNumpyLog2.value(d));
            }
        }
    }
}
"""
C = r"""#include <immintrin.h>
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdint.h>
#include <string.h>
static int reciprocal_bin(uint64_t u) {
 double x;
 memcpy(&x,&u,sizeof(x));
 __m512d m = _mm512_set1_pd(x);
 __m512d r = _mm512_rcp14_pd(m);
 __m512d y = _mm512_roundscale_round_pd(r,0x58,_MM_FROUND_NO_EXC);
 return (int)(_mm_cvtsd_f64(_mm512_castpd512_pd128(y))*32.0);
}
int main(void) {
 for (int bin=31;bin>=16;--bin) {
   uint64_t lo=UINT64_C(0x3ff0000000000000),hi=UINT64_C(0x3fffffffffffffff);
   while(lo<hi){
    uint64_t mid=lo+(hi-lo)/2;
    if(reciprocal_bin(mid)<=bin) hi=mid; else lo=mid+1;
   }
   double x;memcpy(&x,&lo,8);
   printf("%d %a %016" PRIx64 " %d %d\n",bin,x,lo,reciprocal_bin(lo-1),reciprocal_bin(lo));
 }
}"""

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if np.__version__ != "1.26.4" or not _multiarray_umath.__cpu_features__.get("AVX512_SKX"):
        raise SystemExit("Run on the pinned NumPy 1.26.4 AVX512_SKX Linux environment.")
    jar = args.jar.resolve(strict=True)
    with TemporaryDirectory(prefix="gtex-svml-") as tmp:
        root = Path(tmp)
        java_source = root / "CheckLog.java"
        java_source.write_text(JAVA)
        subprocess.run(["javac", "-cp", jar, "-d", root, java_source], check=True)
        cpu_source = root / "calibrate.c"
        cpu_source.write_text(C)
        cpu = root / "calibrate"
        subprocess.run(["cc", "-std=c11", "-O2", "-mavx512f", cpu_source, "-o", cpu], check=True)
        bins = []
        for line in subprocess.check_output([cpu], text=True).splitlines():
            b, x, bits, prior, current = line.split()
            assert int(prior) == int(b) + 1 and int(current) == int(b)
            bins.append(int(bits, 16))
        assert len(bins) == 16 and bins == sorted(set(bins))
        rng = np.random.default_rng(20261206)
        random_bits = rng.integers(1, 0x7ff0000000000000, 1200000, dtype=np.uint64)
        starts = (np.arange(65536, dtype=np.uint64) << np.uint64(36)) + np.uint64(0x3ff0000000000000)
        edges = np.concatenate([starts + np.uint64(i) for i in [0, 1, 0xfffffffff]])
        subnormal = rng.integers(1, 0x0010000000000000, 50000, dtype=np.uint64)
        x = np.concatenate([random_bits, edges, subnormal]).view(np.float64)
        # Deliberately compare bits, including sign of zero, without a tolerance.
        oracle = np.log2(x).view(np.uint64)
        command = ["java", "-cp", f"{root}:{jar}", "org.jlinalg.cli.CheckLog"]
        result = subprocess.run(command, input=x.astype(">f8").tobytes(), capture_output=True, check=True)
        actual = np.frombuffer(result.stdout, dtype=">u8")
        if actual.shape != oracle.shape:
            raise ValueError("The Java result count differs from the NumPy reference.")
        double_mismatches = int(np.sum(oracle != actual))
        f_random = rng.integers(1, 0x7f800000, 1200000, dtype=np.uint32)
        f_mantissas = np.arange(1 << 23, dtype=np.uint32) + np.uint32(0x3f800000)
        f_subnormal = rng.integers(1, 0x00800000, 50000, dtype=np.uint32)
        floats = np.concatenate([f_random, f_mantissas, f_subnormal]).view(np.float32)
        float_result = subprocess.run(command + ["float"], input=floats.astype(">f4").tobytes(),
                                      capture_output=True, check=True)
        float_actual = np.frombuffer(float_result.stdout, dtype=">u4")
        if float_actual.shape != floats.shape:
            raise ValueError("The Java float32 result count differs from NumPy.")
        float_mismatches = int(np.sum(np.log2(floats).view(np.uint32) != float_actual))
        mismatches = double_mismatches + float_mismatches
    with jar.open("rb") as source:
        sha = hashlib.file_digest(source, "sha256").hexdigest()
    receipt = dict(status="PASS" if mismatches == 0 else "DIFFERENCES", numpy=np.__version__,
                   cpu_dispatch="AVX512_SKX", random_seed=20261206,
                   binary64_values=int(x.size), binary32_values=int(floats.size),
                   binary64_bit_mismatches=double_mismatches, binary32_bit_mismatches=float_mismatches,
                   distinct_bin_transitions=len(bins), mantissa_transition_bits=[hex(b) for b in bins],
                   bit_mismatches=mismatches, jar_sha256=sha)
    with args.out.open("x", encoding="utf-8") as out:
        json.dump(receipt, out, indent=2)
        out.write("\n")
    print(json.dumps(receipt))
    if mismatches:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
