"""Run empirical native counts and full-panel source/native sampler diagnostics in private storage."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess


def work(case, args, env):
    folder, trim = case
    native = folder / "native-counts"
    if not native.exists():
        with (folder / "native.log").open("wb") as log:
            subprocess.run(["java", "-Xmx768m", "-jar", str(args.jar), "contammix", "counts",
                            "--bam", str(folder / "remapped.bam"), "--alignment", str(folder / "panel.fasta"),
                            "--min-baseq", "0", "--trim-bases", str(trim), "--out", str(native)],
                           check=True, stdout=log, stderr=log)
    count = native / "counts.mn"
    source = folder / "source.mn"
    if count.read_bytes() != source.read_bytes():
        raise ValueError("Native/original complete count evidence differs")
    with (folder / "posterior.log").open("wb") as log:
        subprocess.run([str(args.rscript), "--vanilla", str(args.r_code), str(source),
                        str(folder / "original-trace.tsv"), str(args.iterations)], env=env,
                       stdout=log, stderr=log, check=True)
        subprocess.run(["java", "-Xmx1024m", "-jar", str(args.jar), "contammix", "estimate",
                         "--mn", str(count), "--chains", "2", "--iterations", str(args.iterations),
                         "--alpha", "0.1", "--seed", "11", "--out", str(folder / "native-posterior")],
                       stdout=log, stderr=log, check=True)
    print("Verified a complete control count file and finished paired full-panel diagnostic chains.", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ["p045", "p071", "jar", "runtime", "rscript", "r_code", "dependencies"]:
        p.add_argument("--" + key.replace("_", "-"), type=Path, required=True)
    p.add_argument("--iterations", type=int, default=2000)
    args = p.parse_args()
    cases = [(m.parent, trim) for family, trim in [(args.p045, 0), (args.p071, 5)]
             for m in sorted(family.glob("*/source.mn"))]
    if len(cases) != 7 or args.iterations < 2:
        raise ValueError("Expected seven verified empirical controls and at least two iterations")
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", R_LIBS_USER=str(args.dependencies),
               R_LIBS=str(args.runtime / "library"))
    with ThreadPoolExecutor(2) as pool:
        futures = [pool.submit(work, case, args, env) for case in cases]
        for future in futures:
            future.result()


if __name__ == "__main__":
    main()
