"""Prepare an isolated P248 caller environment on Linux with Python 3.12 and system pip."""

import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import urllib.request
import venv

RELEASES = {
    "cutesv": (
        "cuteSV",
        "2.1.1",
        "cuteSV-2.1.1.tar.gz",
        "https://files.pythonhosted.org/packages/30/3b/68278a636d9c74c9b64411cee170871525ab171559cde3cd8ed62d25ee82/cuteSV-2.1.1.tar.gz",
        "af4c50a3d0091275a09e50a025047fdf1afc7f8df5c98cf9ab27ea0ea559bc70",
    ),
    "svim": (
        "svim",
        "2.0.0",
        "svim-2.0.0-py3-none-any.whl",
        "https://files.pythonhosted.org/packages/30/e9/f6a00a8b69bd623b9c8d50f0d178a9b70caf20894515bfa02cc6e814b311/svim-2.0.0-py3-none-any.whl",
        "6a6e5d963055651bb6d89e574e06c405f5a2b2cc88c31a1ea8992a412d5edbe8",
    ),
}
SHARED = "numpy==1.26.4 scipy==1.14.1 pysam==0.23.3".split()
EXTRAS = {
    "cutesv": "biopython==1.84 Cigar==0.1.3 PyVCF3==1.0.4 scikit-learn==1.5.2".split(),
    "svim": "matplotlib==3.9.4 py-cpuinfo==9.0.0 edlib==1.3.9.post1 pyspoa==0.3.2".split(),
}


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run(argv, environment):
    p = subprocess.run(argv, env=environment, capture_output=True, text=True, timeout=900)
    if p.returncode:
        print((p.stdout + p.stderr)[-1400:], file=sys.stderr)
        raise OSError(
            "Check system pip (22.3+), dependency availability, build prerequisites and disk space"
        )
    return p.stdout


def prepare(a):
    if os.path.lexists(a.out):
        raise ValueError("Choose a new installation directory")
    if not sys.platform.startswith("linux") or sys.version_info[:2] != (3, 12):
        raise OSError("Use Linux with Python 3.12")
    names = list(RELEASES) if a.caller == "both" else [a.caller]
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=a.out.parent) as td:
        temp = Path(td)
        distributions = []
        for key in names:
            _, _, name, url, expected = RELEASES[key]
            if a.download:
                path = temp / name
                with urllib.request.urlopen(url, timeout=90) as response:
                    path.write_bytes(response.read(1024 * 1024))
            else:
                path = a.wheelhouse / name
            if sha(path) != expected:
                raise ValueError("Wrong archive digest for " + name)
            distributions.append(path)
        env = dict(
            os.environ,
            PIP_DISABLE_PIP_VERSION_CHECK="1",
            PIP_NO_CACHE_DIR="1",
            PYTHONNOUSERSITE="1",
            PYTHONDONTWRITEBYTECODE="1",
            OPENBLAS_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
            TMPDIR=td,
            MPLCONFIGDIR=td,
        )
        env.pop("PYTHONPATH", None)
        env.pop("PYTHONHOME", None)
        opts = [] if a.download else ["--no-index", "--find-links", str(a.wheelhouse)]
        a.out.mkdir(mode=0o700)
        try:
            # The launchers bind to this absolute interpreter. Do not relocate the environment.
            venv.EnvBuilder(with_pip=False, symlinks=False).create(a.out)
            python = a.out / "bin/python"
            run([sys.executable, "-m", "pip", "--python", python, "install", *opts, "pip==24.3.1"], env)
            pip = [python, "-m", "pip"]
            run([*pip, "install", *opts, "setuptools==75.8.2", "wheel==0.45.1"], env)
            deps = SHARED + [v for key in names for v in EXTRAS[key]]
            run([*pip, "install", *opts, "--no-build-isolation", *deps, *distributions], env)
            run([*pip, "check"], env)
            (a.out / "dependencies.txt").write_text(
                run([*pip, "list", "--format=freeze"], env), encoding="utf8"
            )
            for key in names:
                tool, version, _, _, archive = RELEASES[key]
                launcher = a.out / "bin" / tool
                v = subprocess.run(
                    [launcher, "--version"], env=env, capture_output=True, text=True, timeout=60
                )
                if v.returncode:
                    raise OSError("Cannot start " + tool + " in the new environment")
                if (v.stdout + v.stderr).strip() != tool + " " + version:
                    raise ValueError("Unexpected version of " + tool)
                files = [launcher, python, a.out / "dependencies.txt"]
                modules = a.out / "lib/python3.12/site-packages" / tool
                sources = sorted(modules.rglob("*.py"))
                if not sources:
                    raise ValueError("Missing source files for " + tool)
                rows = ["\t".join([key, version, archive])]
                for path in files + sources:
                    rows.append(sha(path) + "\t" + path.relative_to(a.out).as_posix())
                (a.out / (key + ".tsv")).write_text("\n".join(rows) + "\n", encoding="utf8")
        except BaseException:
            shutil.rmtree(a.out)
            raise
    print("Prepared", ", ".join(names), "at", a.out)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--caller", choices=["cutesv", "svim", "both"], required=True)
    p.add_argument("--out", required=True, type=lambda s: Path(s).absolute())
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--download", action="store_true")
    mode.add_argument("--wheelhouse", type=lambda s: Path(s).absolute())
    try:
        prepare(p.parse_args())
    except (OSError, subprocess.TimeoutExpired) as ex:
        print(
            "SKIP3. Unable to prepare caller.",
            ex,
            "Restore prerequisites or skip analysis where installation is disallowed.",
            file=sys.stderr,
        )
        return 3
    except ValueError as ex:
        print("FAIL2.", ex, "Check the selected release and destination.", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
