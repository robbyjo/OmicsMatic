"""Run the published P011 figure analysis from its checked Zenodo release."""
import argparse
from importlib.metadata import PackageNotFoundError, version
import hashlib
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory

from study_replay import PREFIX, EXPECTED_VERSIONS


ARCHIVE_SHA256 = "dcf08127ed4a124988d8fd6a78da53bd8ecacdc5f524926f2e8a03030bf2ebcd"
INPUTS = (
    "scripts/make_figures.py", "data/10kb_bin_info.csv", "data/TA_repeats_hg19.bed",
    "data/COLO320DM__destruct_breakpoints.tsv", "data/COLO320DM-destruct-reads-cells.csv.gz",
)
WARNING = ("The original four-BAM DeStruct call was skipped. These figures use the authors’ deposited calls. "
           "The Figure 5 caption describes one-sided tests and the deposited code runs two-sided tests.")


def stop(out, code, message):
    status = "SKIP3" if code == 3 else "FAIL2"
    full = status + ". " + message
    if out is not None:
        (out / "WARNINGS.md").write_text("# P011 figure replay\n\n" + full + "\n", encoding="utf-8")
    print(full, file=sys.stderr)
    return code


def missing_versions():
    problems = []
    for package, expected in EXPECTED_VERSIONS.items():
        try:
            actual = platform.python_version() if package == "python" else version(package)
        except PackageNotFoundError:
            actual = "missing"
        if expected != actual:
            problems.append(f"{package} expected {expected}, found {actual}")
    return problems


def render(archive, out, work):
    with tarfile.open(archive, "r:gz") as release:
        for rel in INPUTS:
            entry = release.getmember(PREFIX + rel)
            if not entry.isfile():
                raise ValueError("Expected a regular file: " + rel)
            target = work / rel
            target.parent.mkdir(exist_ok=True)
            with release.extractfile(entry) as source, target.open("xb") as dest:
                shutil.copyfileobj(source, dest)
    figures = work / "figures"
    figures.mkdir()
    env = dict(os.environ, MPLBACKEND="Agg", MPLCONFIGDIR=str(work / "plot-cache"), PYTHONDONTWRITEBYTECODE="1")
    logs = [out / "original.stdout.log", out / "original.stderr.log"]
    with logs[0].open("xb") as stdout, logs[1].open("xb") as stderr:
        result = subprocess.run([sys.executable, "-B", "make_figures.py"], cwd=work / "scripts",
                                env=env, stdout=stdout, stderr=stderr)
    if result.returncode:
        return stop(out, 2, f"Author script exited {result.returncode}. Inspect original.stderr.log and original.stdout.log.")
    verifier = Path(__file__).with_name("study_replay.py").resolve()
    result = subprocess.run([sys.executable, "-B", str(verifier), str(archive), str(work),
                             "--out", str(work / "comparison.json")], capture_output=True, env=env)
    if result.returncode:
        (out / "comparison.stderr.log").write_bytes(result.stderr)
        return stop(out, 2, "Figures could not be verified. Inspect comparison.stderr.log and the author logs.")
    os.replace(figures, out / "figures")
    os.replace(work / "comparison.json", out / "comparison.json")
    (out / "WARNINGS.md").write_text("# P011 figure replay\n\n" + WARNING + "\n", encoding="utf-8")
    print("PASS. Seven author figures produced and six SVG measurements verified. See comparison.json and WARNINGS.md.")
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True, help="Original mmej-ecdna.tar.gz from Zenodo")
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    args = parser.parse_args()
    out = args.out.resolve()
    try:
        out.mkdir(parents=True, exist_ok=False)
    except OSError as error:
        return stop(None, 2, f"Choose a fresh output directory. {error}")
    try:
        archive = args.archive.resolve()
        if not archive.exists():
            return stop(out, 3, "Restore mmej-ecdna.tar.gz from Zenodo or its pinned source in STUDY-REFERENCES.json.")
        if not archive.is_file() or hashlib.sha256(archive.read_bytes()).hexdigest() != ARCHIVE_SHA256:
            return stop(out, 2, f"Use the original Zenodo archive with SHA-256 {ARCHIVE_SHA256}.")
        problems = missing_versions()
        if problems:
            return stop(out, 3, "Use Python 3.9.19 and install the authors’ exact package versions. "
                        + ". ".join(problems) + ". Run again with a fresh output directory.")
        with TemporaryDirectory(prefix="author-replay-", dir=out) as directory:
            return render(archive, out, Path(directory))
    except (OSError, tarfile.TarError, KeyError, ValueError) as error:
        return stop(out, 2, f"Figure processing failed. {error}. Correct the input or environment and retry in a fresh directory.")


if __name__ == "__main__":
    sys.exit(main())
