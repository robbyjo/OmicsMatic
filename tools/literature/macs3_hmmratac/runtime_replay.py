"""Recheck a clean second locked installation on original yeast decoding and a fresh synthetic fit."""
import argparse
import json
import os
from pathlib import Path
import platform
import subprocess
import sys

from runtime_qualify import SAVED, THREAD_ENV, digest, intervals


def collect(env):
    verifier = Path(__file__).with_name("runtime_install.py")
    verified = json.loads(subprocess.check_output([sys.executable, verifier, "--verify", "--env", env], text=True))
    python = env / "bin/python"
    impl = subprocess.check_output([python, "--version"], text=True).strip()
    commands = subprocess.check_output([python, "-c",
        "from importlib.util import find_spec; print(find_spec('MACS3.Commands.hmmratac_cmd').origin)"],
        text=True).strip()
    return {"verification": verified, "python": impl, "hmmratac_command_sha256": digest(Path(commands))}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--first", type=Path, required=True)
    p.add_argument("--restored", type=Path, required=True)
    p.add_argument("--direct", type=Path, required=True, help="completed direct runtime_qualify.py result directory")
    p.add_argument("--reference", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True, help="new results directory")
    args = p.parse_args()
    args.out.mkdir()
    first, restored = collect(args.first.resolve()), collect(args.restored.resolve())
    if first != restored:
        raise ValueError("Installations differ in runtime package versions or command implementation")
    direct = args.direct.resolve()
    cases = [
        ("synthetic-positive", ["--input", direct / "control/fragments.bedpe", "--format", "BEDPE", "--no-fragem",
                                "--training", direct / "control/training.bed", *SAVED]),
        ("yeast-gaussian-reuse", ["--input", args.reference.resolve() / "yeast_500k_SRR1822137.bam",
                                  "--format", "BAMPE", "--model", direct / "yeast-gaussian/run_model.json"]),
    ]
    results = {}
    for case, flags in cases:
        dest = args.out / case
        dest.mkdir()
        with (args.out / (case + ".log")).open("wb") as log:
            subprocess.run([args.restored.resolve() / "bin/macs3", "hmmratac", *flags,
                            "--name", "run", "--outdir", dest.resolve()], env={**os.environ, **THREAD_ENV},
                           stdout=log, stderr=log, check=True)
        original = {f.name: digest(f) for f in (direct / case).glob("run_*")}
        reproduced = {f.name: digest(f) for f in dest.glob("run_*")}
        if original != reproduced:
            raise AssertionError(f"Restored runtime differs on {case}")
        results[case] = {"scientific_files": len(original), "all_output_sha256": reproduced,
                         "peak_count": len(intervals(dest / "run_accessible_regions.narrowPeak"))}
    report = {"status": "PASS", "runtime": first, "os": platform.freedesktop_os_release()["PRETTY_NAME"],
              "architecture": platform.machine(), "compiler": subprocess.check_output(
                  ["gcc", "--version"], text=True).splitlines()[0],
              "lock_sha256": digest(Path(__file__).with_name("runtime_lock.json")),
              "installer_sha256": digest(Path(__file__).with_name("runtime_install.py")),
              "first_environment_matches_restored": True, "scientific_cases": results}
    (args.out / "ORIGINAL-INSTALLER.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
