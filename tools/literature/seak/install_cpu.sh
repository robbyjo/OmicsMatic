#!/usr/bin/env bash
# Install just the original SEAK 0.4.3 score-test engine and its CPU scientific dependencies.
set -euo pipefail
umask 077
prefix=${1:?Supply a new absolute runtime prefix}
py38=${2:?Supply a Python 3.8 interpreter}
work=${3:?Supply an absolute writable download directory}
[[ "$prefix" == /* && "$work" == /* ]] || { echo 'Use absolute paths.' >&2; exit 2; }
"$py38" -c 'import sys; assert sys.version_info[:2] == (3,8)'
mkdir -p -- "$(dirname -- "$prefix")" "$work"
mkdir -- "$prefix" || { echo "Choose a fresh writable runtime prefix; $prefix is unavailable." >&2; exit 2; }
trap 'echo "Incomplete SEAK installation at $prefix. Correct the error and retry with a fresh prefix. The verified launcher is written after a compiled-QFC smoke test." >&2' ERR
archive="$work/seak-v0.4.3.tar.gz"
if [[ ! -f "$archive" ]]; then
    curl -fLsS --retry 3 https://codeload.github.com/HealthML/seak/tar.gz/2d49c3977b22ed26587c864967726ab3bb6ba70e -o "$archive.part"
    printf '%s  %s\n' 5f1e56f4259e1f80aec72262692dcc86dc915d5e6c0bb5fb425a93e678b90355 "$archive.part" | sha256sum -c
    mv -- "$archive.part" "$archive"
fi
printf '%s  %s\n' 5f1e56f4259e1f80aec72262692dcc86dc915d5e6c0bb5fb425a93e678b90355 "$archive" | sha256sum -c
"$py38" -m venv "$prefix/venv"
py="$prefix/venv/bin/python"
pip=("$py" -m pip --disable-pip-version-check)
"${pip[@]}" install --no-cache-dir 'pip==23.1.2' 'setuptools==59.5.0' 'wheel==0.40.0' 'Cython==0.29.37' \
    'numpy==1.21.6' 'pandas==1.5.3' 'scipy==1.10.1' 'statsmodels==0.13.5'
"${pip[@]}" install --no-cache-dir --no-build-isolation --no-deps "$archive"
"$py" - <<'PY' > "$prefix/RUNTIME.json"
from importlib import metadata
from pathlib import Path
import hashlib,json
import numpy as np
from seak import scoretest
from seak.cppextension import wrap_qfc
source=Path(scoretest.__file__)
h=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert h(source)=="a6f3bb370c530b220b562d0e65f384c1122bdf56bdcdc5537d81d45f93ed00b7"
assert metadata.version("seak")=="0.4.3"
i=np.arange(20); y=np.sin(i); g=np.column_stack([i%3,i%4]).astype(float)
p=scoretest.ScoretestNoK(y,None).pv_alt_model(g)
assert np.isfinite(p) and 0 < p < 1
print(json.dumps(dict(seak="0.4.3", source_sha256=h(source), qfc_binary_sha256=h(wrap_qfc.__file__),smoke_p=float(p)),indent=2))
PY
"${pip[@]}" freeze --all > "$prefix/versions.txt"
mkdir -- "$prefix/bin"
printf '%s\n' '#!/bin/sh' 'exec "$(dirname -- "$0")/../venv/bin/python" "$@"' > "$prefix/.verified-python"
chmod 0755 "$prefix/.verified-python"
mv -- "$prefix/.verified-python" "$prefix/bin/python"
