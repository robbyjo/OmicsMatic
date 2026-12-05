#!/usr/bin/env bash
# Install the original 0.5 source against a private, Python 3.8 environment.
set -euo pipefail
umask 077
: "${1:?supply an existing Python 3.8 interpreter}"
: "${2:?supply a new or incomplete private installation prefix}"
: "${3:?supply a task-owned download directory}"
base=$1
prefix=$2
cache=$3
"$base" -c 'import sys; assert sys.version_info[:2] == (3, 8)'
mkdir -p "$cache"
archive="$cache/ancIBD-0.5.tar.gz"
curl --fail --location --silent --show-error --retry 3 -o "$archive" \
  https://files.pythonhosted.org/packages/ff/68/33d50ca2656eb03d69b9dae4f9b51c657185f2512ee9b2c157cca5b80319/ancIBD-0.5.tar.gz
echo "3a28d083197f39b2179c4cfeac5701958119778d756e4140ae6b281501ec281f  $archive" | sha256sum -c -
if test ! -f "$prefix/pyvenv.cfg"; then
  test ! -e "$prefix"
  "$base" -m venv "$prefix"
fi
python="$prefix/bin/python"
export PIP_NO_CACHE_DIR=1 PIP_DISABLE_PIP_VERSION_CHECK=1
"$python" -m pip install pip==24.3.1 setuptools==69.5.1 wheel==0.45.1 Cython==0.29.37
"$python" -m pip install numpy==1.24.4 scipy==1.10.1 pandas==1.5.3 h5py==3.8.0 \
  matplotlib==3.7.4 psutil==5.9.8 pysam==0.22.1 dask==2023.5.0 scikit-allel==1.3.7
"$python" -m pip install --no-deps --no-build-isolation "$archive"
"$python" -m pip check
"$python" -m pip freeze --all > "$prefix/installed-versions.txt"
"$python" -c 'from importlib.metadata import version; from ancIBD.run import hapBLOCK_chroms; assert version("ancIBD") == "0.5"'
"$prefix/bin/ancIBD-run" --help > "$cache/runtime-help.txt"
