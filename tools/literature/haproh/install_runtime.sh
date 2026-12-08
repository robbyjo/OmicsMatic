#!/bin/sh
# Install the unmodified hapROH 0.70 source into a new private Linux environment.
set -eu
[ "$#" = 1 ] || { echo "Usage: sh install_runtime.sh /path/to/new/venv" >&2; exit 2; }
[ ! -e "$1" ] || { echo "The requested environment already exists. Supply a new directory." >&2; exit 2; }
umask 077
python_bin="${HAPROH_BUILD_PYTHON:-python3}"
"$python_bin" -c 'import sys; assert sys.version_info[:2] == (3,12), "This recipe was tested with Python 3.12."'
"$python_bin" -m venv --without-pip "$1"
venv=$(cd "$1" && pwd)
pkg="$venv/haproh-0.70.tar.gz"
url=https://files.pythonhosted.org/packages/7c/ce/65a32bcd51a2f7fcf69e0ef5c709d5a726d2e18380aeff5b20925c8d78d5/haproh-0.70.tar.gz
curl -fsSL "$url" -o "$pkg"
printf '%s  %s\n' 731b187de1e1c302d1fb606d9ce8f7cac495d9bfcd6a515fd34f175665622673 "$pkg" | sha256sum -c -
if "$venv/bin/python" -m ensurepip --upgrade >/dev/null 2>&1; then
    install() { "$venv/bin/python" -m pip install --no-cache-dir "$@"; }
else
    install() { "$python_bin" -m pip --python "$venv/bin/python" install --no-cache-dir "$@"; }
fi
install numpy==1.26.4 scipy==1.14.1 pandas==2.2.3 h5py==3.12.1 psutil==6.1.1 numdifftools==0.9.41 \
    matplotlib==3.9.4 contourpy==1.3.1 pysam==0.22.1 setuptools==80.9.0 wheel==0.45.1 Cython==3.0.12
install --no-deps --no-build-isolation "$pkg"
MPLBACKEND=Agg MPLCONFIGDIR="$venv/plot-cache" "$venv/bin/python" -B -c \
    'from hapsburg.PackagesSupport.hapsburg_run import hapsb_ind,hapsb_ind_lowmem; from importlib.metadata import version; print("hapROH",version("hapROH"))'
rm -f "$pkg"
printf 'Supply --python %s/bin/python\n' "$venv"
