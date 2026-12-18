"""Prepare a private SVIM-asm or Truvari installation for the P109 comparisons."""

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
    "svim-asm-1.0.2": (
        "svim-asm",
        "1.0.2",
        "svim-asm-1.0.2.tar.gz",
        "https://files.pythonhosted.org/packages/c8/1d/c17fab33113629672840ee6ef30bc8c9bda3a72295a45e1d13c85e2f6d51/svim-asm-1.0.2.tar.gz",
        "d977a51d2ca81ee391abc0e36c462cd84784201c69d2efdee71c732d447aaf66",
    ),
    "svim-asm-1.0.3": (
        "svim-asm",
        "1.0.3",
        "svim_asm-1.0.3-py3-none-any.whl",
        "https://files.pythonhosted.org/packages/ec/6f/07e1050b40a1bace3b59b14b953e249f712a67b0ef1376441beb12b2ec18/svim_asm-1.0.3-py3-none-any.whl",
        "ccc55822fd070b9cfa468c7f77223319f1acccf91a467543c9d04592c5824b1d",
    ),
    "truvari-4.1.0": (
        "truvari",
        "4.1.0",
        "Truvari-4.1.0-py3-none-any.whl",
        "https://files.pythonhosted.org/packages/9e/d1/5a554f21f5731e1e528405f5f8b28d0b88e0a07805a1ee13da6d29e2d7f8/Truvari-4.1.0-py3-none-any.whl",
        "244b12c3529ccce916aea735c9b180a335042c15ac9f761713399ea9d4ae7e7e",
    ),
}
COMMON = "numpy==1.26.4 pysam==0.23.3 edlib==1.3.9.post1".split()
CALL = "scipy==1.14.1 matplotlib==3.9.4".split()
BENCH_BUILD = "cython==3.0.12 cffi==1.17.1 pandas==2.2.3 rich==13.9.4 joblib==1.4.2 intervaltree==3.1.0".split()
BENCH = "bwapy==0.1.4 pytabix==0.1 pywfa==0.6.0".split()


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run(argv, environment):
    p = subprocess.run(
        argv, env=environment, capture_output=True, text=True, timeout=900
    )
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
    tool, version, name, url, expected = RELEASES[a.tool]
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=a.out.parent) as td:
        temp = Path(td)
        if a.download:
            path = temp / name
            with urllib.request.urlopen(url, timeout=90) as response:
                path.write_bytes(response.read(1024 * 1024))
        else:
            path = a.wheelhouse / name
        if sha(path) != expected:
            raise ValueError("Wrong archive digest for " + name)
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
            venv.EnvBuilder(with_pip=False, symlinks=False).create(a.out)
            python = a.out / "bin/python"
            run(
                [
                    sys.executable,
                    "-m",
                    "pip",
                    "--python",
                    python,
                    "install",
                    *opts,
                    "pip==24.3.1",
                ],
                env,
            )
            pip = [python, "-m", "pip"]
            run([*pip, "install", *opts, "setuptools==75.8.2", "wheel==0.45.1"], env)
            bench = tool == "truvari"
            if bench:
                run([*pip, "install", *opts, *COMMON, *BENCH_BUILD], env)
            run(
                [
                    *pip,
                    "install",
                    *opts,
                    "--no-build-isolation",
                    *COMMON,
                    *(BENCH if bench else CALL),
                    path,
                ],
                env,
            )
            run([*pip, "check"], env)
            (a.out / "dependencies.txt").write_text(
                run([*pip, "list", "--format=freeze"], env), encoding="utf8"
            )
            launcher = a.out / "bin" / tool
            v = run([launcher, "version" if bench else "--version"], env).strip()
            if v != ("Truvari v" if bench else "svim-asm ") + version:
                raise ValueError("Unexpected version of " + tool)
            files = [launcher, python, a.out / "dependencies.txt"]
            modules = a.out / "lib/python3.12/site-packages" / tool.replace("-", "_")
            sources = sorted(modules.rglob("*.py"))
            if not sources:
                raise ValueError("Missing source files for " + tool)
            rows = ["\t".join([tool, version, expected])]
            for file in files + sources:
                rows.append(sha(file) + "\t" + file.relative_to(a.out).as_posix())
            (a.out / "runtime.tsv").write_text("\n".join(rows) + "\n", encoding="utf8")
        except BaseException:
            shutil.rmtree(a.out)
            raise
    print("Prepared", a.tool, "at", a.out)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tool", choices=sorted(RELEASES), required=True)
    p.add_argument("--out", required=True, type=lambda s: Path(s).absolute())
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--download", action="store_true")
    mode.add_argument("--wheelhouse", type=lambda s: Path(s).absolute())
    try:
        prepare(p.parse_args())
    except (OSError, subprocess.TimeoutExpired) as ex:
        print(
            "SKIP3. Unable to prepare runtime.",
            ex,
            "Restore prerequisites or skip analysis where installation is disallowed.",
            file=sys.stderr,
        )
        return 3
    except ValueError as ex:
        print(
            "FAIL2.", ex, "Check the selected release and destination.", file=sys.stderr
        )
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
