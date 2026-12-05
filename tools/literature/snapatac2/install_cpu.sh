#!/usr/bin/env bash
# Install the exact original CPython 3.10 Linux x86_64 wheel in a private venv.
set -euo pipefail
umask 077
version=${1:?Specify 1.99.99.3 or 2.4.0}
prefix=${2:?Supply a fresh absolute install prefix}
py310=${3:?Supply a CPython 3.10 interpreter}
downloads=${4:?Supply an absolute writable download directory}
[[ "$prefix" == /* && "$downloads" == /* ]] || { echo 'Supply absolute paths.' >&2; exit 2; }
case "$version" in
  1.99.99.3) digest=94633f42703ccc645a70baae297e38803a8afa980b95b2c732d07f55bed9d68a; anndata=0.8.0 ;;
  2.4.0) digest=c9f37e6b1ee2e8394c07643c73e4b9297d89fc623a86d56cd6cfde4923402313; anndata=0.9.2 ;;
  *) echo 'Choose a qualified release, 1.99.99.3 or 2.4.0.' >&2; exit 2 ;;
esac
"$py310" -c 'import platform,sys; assert sys.version_info[:2]==(3,10) and sys.platform=="linux" and platform.machine()=="x86_64"'
mkdir -p -- "$(dirname -- "$prefix")" "$downloads"
mkdir -- "$prefix" || { echo "Choose a new runtime prefix. Already exists or cannot create: $prefix" >&2; exit 2; }
trap 'echo "Incomplete installation at $prefix. Fix the reported dependency and retry with a fresh prefix. The usable launcher is published after an import and API check." >&2' ERR
"$py310" -m venv "$prefix/venv"
py="$prefix/venv/bin/python"
pip=("$py" -m pip --no-cache-dir --disable-pip-version-check)
"${pip[@]}" install 'pip==24.0' 'setuptools==69.5.1' 'wheel==0.43.0' 'Cython==0.29.37' 'numpy==1.24.4'
name="snapatac2-${version}-cp310-cp310-manylinux_2_17_x86_64.manylinux2014_x86_64.whl"
if [[ ! -f "$downloads/$name" ]]; then
  "${pip[@]}" download --no-deps --only-binary=:all: "snapatac2==$version" -d "$downloads"
fi
printf '%s  %s\n' "$digest" "$downloads/$name" | sha256sum -c
common=("anndata==$anndata" numpy==1.24.4 scipy==1.10.1 pandas==1.5.3 h5py==3.8.0 scikit-learn==1.2.2 umap-learn==0.5.3 numba==0.57.1 llvmlite==0.40.1 pynndescent==0.5.10 plotly==5.15.0 igraph==0.10.6)
if [[ "$version" == 2.4.0 ]]; then
  common+=(MACS2==2.2.9.1 polars==0.18.0 pyarrow==12.0.1 rustworkx==0.13.1 pyfaidx==0.7.2.1 kaleido==0.2.1 multiprocess==0.70.15 pooch==1.7.0)
else
  common+=(python-igraph==0.10.6)
fi
"${pip[@]}" install --no-build-isolation "${common[@]}" "$downloads/$name"
"$py" - "$version" "$digest" <<'PY' > "$prefix/RUNTIME.json"
import hashlib, json, sys
from pathlib import Path
from importlib import metadata
import snapatac2 as snap
from snapatac2 import _snapatac2
version, wheel = sys.argv[1:]
assert metadata.version('snapatac2') == version and callable(snap.pp.import_data) and callable(snap.pp.scrublet)
package = Path(snap.__file__).parent
paths = [Path(_snapatac2.__file__), package / 'preprocessing/_basic.py', package / 'preprocessing/_scrublet.py']
print(json.dumps(dict(version=version, wheel_sha256=wheel, python=sys.version, installed_sha256={str(p.relative_to(package)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}, dependencies={p:metadata.version(p) for p in ('anndata','numpy','scipy','pandas','scikit-learn','h5py')}), indent=2))
PY
"${pip[@]}" freeze --all > "$prefix/versions.txt"
mkdir -- "$prefix/bin"
printf '%s\n' '#!/bin/sh' 'exec "$(dirname -- "$0")/../venv/bin/python" "$@"' > "$prefix/.verified-python"
chmod 0755 "$prefix/.verified-python"
mv -- "$prefix/.verified-python" "$prefix/bin/python"
