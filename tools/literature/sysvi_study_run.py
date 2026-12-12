"""Run the public P062 SysVI qualifications through the upstream or packaged interface."""
import argparse
import json
import os
import subprocess
from pathlib import Path

CASES = {"glut5": ("glutamatergic", 5), "all100": ("all-types", 100), "glut30": ("glutamatergic", 30)}


def invoke(args, log, env):
    with log.open("x") as stream:
        p = subprocess.run([str(x) for x in args], stdout=stream, stderr=subprocess.STDOUT, env=env)
    if p.returncode:
        raise RuntimeError(f"Exit {p.returncode} from {args[0]}. See {log} for the original diagnostic")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prepared", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--phase", required=True, choices=["direct", "packaged"])
    p.add_argument("--python", required=True, type=Path)
    p.add_argument("--jar", type=Path)
    p.add_argument("--java", default="java")
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--case", choices=list(CASES), action="append")
    a = p.parse_args()
    if a.phase == "packaged" and not a.jar:
        p.error("Supply --jar for the packaged phase")
    a.out.mkdir(parents=True, exist_ok=False)
    prep = json.loads((a.prepared / "preparation.json").read_bytes())
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", JAX_PLATFORM_NAME="cpu", CUDA_VISIBLE_DEVICES="",
               NUMBA_NUM_THREADS=str(a.threads), MKL_NUM_THREADS=str(a.threads),
               OPENBLAS_NUM_THREADS=str(a.threads), OMP_NUM_THREADS=str(a.threads))
    jar = [a.java, "-Xmx8g", "-jar", a.jar, "sysvi"]
    for name in a.case or CASES:
        scope, epochs = CASES[name]
        base = a.out / name
        out = base / "fit"
        base.mkdir()
        train = a.prepared / f"{scope}-train.h5ad"
        full = a.prepared / f"{scope}-all.h5ad"
        print("Running", a.phase, name, flush=True)
        if a.phase == "direct":
            direct = Path(__file__).with_name("sysvi_study_direct.py")
            invoke([a.python, "-Bu", direct, "--prepared", a.prepared, "--case", name,
                    "--out", out, "--threads", a.threads], base / "fit.log", env)
            continue
        cells = prep["all_types" if scope == "all-types" else "glutamatergic_enriched"]["training_cells"]
        # np.linspace(0,cells-1,5,dtype=int) without importing an array library in the launcher.
        indices = ",".join(str((cells-1)*i//4) for i in range(5))
        flags = ["--no-config", "--no-log"]
        invoke(jar + ["fit", "--input", train, "--batch-key", "library", "--out", out,
                      "--python", a.python, "--epochs", epochs, "--seed", 17, "--threads", a.threads,
                      "--pseudoinput-indices", indices, "--cycle-weight", 5.0, *flags], base / "fit.log", env)
        invoke(jar + ["embed", "--input", full, "--reference", train, "--model", out / "model",
                      "--out", base / "embedded", "--python", a.python, "--seed", 17, "--threads", a.threads,
                      *flags], base / "embed.log", env)
        invoke(jar + ["encode", "--input", full, "--model", out / "encoder.h5",
                      "--out", base / "encoded", *flags], base / "encode.log", env)
    print("Completed", a.phase, flush=True)


if __name__ == "__main__":
    main()
