"""Execute SysVI H5AD fit, original inference and Java inference on the pancreas tutorial."""
import argparse
import json
import subprocess
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for opt in ("jar", "input", "out", "python"):
        parser.add_argument("--" + opt, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=False, parents=True)
    args.jar = args.jar.resolve()
    args.input = args.input.resolve()
    args.out = args.out.resolve()
    # Retain the venv interpreter's path when it is a symlink to system Python.
    python = str(args.python.absolute())
    base = [args.java, "-jar", str(args.jar), "sysvi"]
    fit = args.out / "fit"
    def run(op, dest, options):
        cmd = base + [op, "--input", str(args.input), "--out", str(dest), *options, "--no-config", "--no-log"]
        with (args.out / (op + ".log")).open("x") as log:
            p = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
        if p.returncode:
            raise RuntimeError(f"{op} exited {p.returncode}. Inspect {dest}/WARNINGS.md and {op}.log")
        status = json.loads((dest / "analysis-status.json").read_text())
        if status.get("exit_code") != 0:
            raise RuntimeError(f"Unexpected {op} analysis status {status}")
    shared = ["--python", python, "--threads", str(args.threads), "--accelerator", "cpu", "--batch-size", "128"]
    run("fit", fit, shared + ["--batch-key", "system", "--categorical-covariates", "batch", "--epochs", "200",
                               "--seed", "0", "--cycle-weight", "5", "--validation-every", "1",
                               "--hidden", "256", "--latent-dim", "15", "--layers", "2", "--prior", "vamp"])
    run("embed", args.out / "restored", shared + ["--model", str(fit / "model")])
    run("encode", args.out / "encoded", ["--model", str(fit / "encoder.h5")])
    print("Completed packaged fit, reload and native encoder", flush=True)


if __name__ == "__main__":
    main()
