"""Require exact packaged Cellpose masks and independent object/expansion checks on BBBC039."""
import argparse
import hashlib
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import tifffile

CASES = [("2.0", "nuclei", 30, True), ("2.0", "nuclei", 30, False),
         ("2.0", "cyto2", 17, True), ("3.0", "nuclei", 30, False),
         ("3.0", "cyto3", 30, False), ("3.0", "cyto2", 70, False),
         ("2.2.3", "cyto2", 17, False)]
WEIGHTS = {"nuclei": "nucleitorch_0", "cyto2": "cyto2torch_0", "cyto3": "cyto3"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "models", "bbbc", "python2", "python223", "python3", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--scripts", type=Path, default=Path(__file__).resolve().parents[1] / "cellpose")
    parser.add_argument("--expected-sha256", required=True)
    parser.add_argument("--direct", type=Path, help="Reuse predictions from an earlier direct control.")
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run the qualification without Python optimization.")
    if hashlib.sha256(args.jar.read_bytes()).hexdigest() != args.expected_sha256:
        parser.error("The JAR hash changed.")
    args.out.mkdir(parents=True)
    pythons = {"2.0": args.python2, "3.0": args.python3, "2.2.3": args.python223}
    image = args.bbbc / "bbbc039-image.tif"
    reference = args.bbbc / "bbbc039-instance-labels.tif"
    prefix = ["java", "-Xmx2g", "-jar", args.jar, "cellpose", "segment-original", "--no-log", "--no-config"]

    def run(case):
        version, model, diameter, avg = case
        py = pythons[version]
        name = f"{version}-{model}-{diameter}-{int(avg)}"
        direct = (args.direct or args.out / "direct") / (name + ".tif")
        base = ["--diameter", str(diameter), "--image", image, "--channels", "0,0"]
        if not args.direct:
            if version == "2.2.3":
                cmd = [py, Path(__file__).with_name("cellpose_223.py")]
            else:
                cmd = [py, args.scripts / "original_direct.py", "--model", model]
                if avg:
                    cmd.append("--average")
            subprocess.run(cmd + base + ["--models", args.models, "--out", direct], check=True)
        dest = args.out / name
        subprocess.run(prefix + base + ["--python", py, "--model", model, "--weights", args.models / WEIGHTS[model],
                       "--expected-version", version, "--expected-major", version[0],
                       "--net-avg", str(avg).lower(), "--out", dest], check=True)
        observed = tifffile.imread(str(dest / "masks.tif"))
        if not np.array_equal(observed, tifffile.imread(str(direct))):
            raise ValueError("Upstream and packaged masks diverge for " + name)
        return {"case": name, "label_differences": 0, "pixels": int(observed.size),
                "foreground": int(np.count_nonzero(observed))}, dest / "masks.tif"

    failures = []
    for case, py, version, avg, extra, expected, cue in [
            ("missing-python", args.out / "absent-python", "2.0", "false", [], 3, "--python"),
            ("wrong-version", args.python2, "3.0", "false", [], 3, "3.0"),
            ("ambiguous-averaging", args.python223, "2.2.3", "auto", [], 3, "--net-avg"),
            ("hash-mismatch", args.python2, "2.0", "false", ["--weights-sha256", "0" * 64], 2, "SHA-256")]:
        dest = args.out / case
        cmd = prefix + ["--image", image, "--python", py, "--model", "cyto2", "--weights",
                        args.models / WEIGHTS["cyto2"], "--diameter", "17", "--expected-major", version[0],
                        "--expected-version", version, "--net-avg", avg, "--out", dest] + extra
        proc = subprocess.run(cmd, text=True, capture_output=True)
        response = proc.stderr + proc.stdout
        if proc.returncode != expected or cue not in response or (dest / "masks.tif").exists():
            raise RuntimeError((case, proc.returncode, response[-1000:]))
        failures.append({"case": case, "exit": proc.returncode, "message_contains": cue, "mask": False})

    with ThreadPoolExecutor(args.workers) as pool:
        cases, predictions = zip(*pool.map(run, CASES))
    checks = args.out / "checks"
    subprocess.run([args.python3, args.scripts / "qualify_masks.py", "--jar", args.jar, "--reference",
                    reference, "--prediction", *predictions, "--out", checks], check=True)
    aggregate = json.loads((checks / "aggregate.json").read_text())
    for data, scores in zip(cases, aggregate["comparisons"]):
        data.update(scores)
    result = {"jar_sha256": args.expected_sha256, "controls": cases,
              "expansions": aggregate["expansion"], "warnings": failures}
    (args.out / "results.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
