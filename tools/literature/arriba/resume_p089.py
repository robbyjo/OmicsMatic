"""Continue a P089 cell-line comparison at its next uncompleted original study phase."""
import argparse
import datetime
import fcntl
import json
import os
from pathlib import Path
import subprocess
import sys

from open_cell_lines import RUNS


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def resume(args):
    work = args.work.resolve(strict=True)
    ref = args.references.resolve(strict=True)
    jar = args.jar.resolve(strict=True)
    cell = args.cell
    marker = work / (cell + ".phases.json")
    case = work / cell
    with (work / (cell + ".resume.lock")).open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        history = json.loads(marker.read_bytes())
        phases = ["align", "call", "compare", "reads"]
        done = [r["phase"] for r in history]
        if done != phases[:len(done)] or not done or any(r["exit"] != 0 for r in history):
            raise ValueError("Inspect the existing phase history before resuming " + cell)
        for phase in phases[len(done):]:
            logfile = work / (cell + "-" + phase + ".log")
            if phase == "reads":
                cmd = [sys.executable, "-B", work / "junction_reads.py", "--cell", cell, "--work", work,
                       "--references", ref, "--out", case / "junctions.json"]
            else:
                cmd = [sys.executable, "-B", work / "open_cell_lines.py", "--phase", phase, "--cell", cell,
                       "--threads", str(args.threads), "--work", work, "--references", ref, "--jar", jar]
            command = list(map(str, cmd))
            with logfile.open("xb") as trace:
                started = now()
                result = subprocess.run(command, stdout=trace, stderr=subprocess.STDOUT, cwd=work)
            history.append(dict(phase=phase, command=command, started=started, finished=now(), exit=result.returncode))
            stage = marker.with_suffix(".new")
            with stage.open("x") as stream:
                json.dump(history, stream, indent=2)
                stream.write("\n")
            os.replace(stage, marker)
            if result.returncode:
                raise RuntimeError(f"{cell} phase {phase} failed. Inspect {logfile}.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--references", type=Path, required=True)
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--cell", choices=RUNS, required=True)
    p.add_argument("--threads", type=int, default=12)
    args = p.parse_args()
    os.umask(0o077)
    resume(args)
