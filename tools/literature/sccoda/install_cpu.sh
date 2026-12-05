#!/usr/bin/env bash
# Isolated CPU runtime for scCODA's CompositionalAnalysis and sample_hmc APIs.
set -euo pipefail
umask 077
prefix=${1:?Pass a new absolute runtime prefix}
python310=${2:?Pass the path to a Python 3.10 interpreter}
[[ "$prefix" = /* ]] || { echo 'Use an absolute private runtime prefix.' >&2; exit 2; }
"$python310" -c 'import sys; assert sys.version_info[:2] == (3,10)'
tools_dir=$(cd -- "$(dirname -- "$0")" && pwd -P)
[[ -r "$tools_dir/verify_cpu.py" ]] || { echo 'Place verify_cpu.py next to this installer.' >&2; exit 2; }
mkdir -p -- "$(dirname -- "$prefix")"
# Atomic reservation prevents two installers from modifying the same path.
mkdir -- "$prefix" || { echo "Choose a new runtime prefix; $prefix already exists or is unwritable." >&2; exit 2; }
trap 'echo "Incomplete scCODA installation at $prefix. Inspect the error and retry with a new prefix. The public launcher is created only after verification." >&2' ERR
"$python310" -m venv "$prefix/venv"
py="$prefix/venv/bin/python"
pip=("$py" -m pip --disable-pip-version-check)
"${pip[@]}" install --no-cache-dir 'pip==24.3.1'
"${pip[@]}" install --no-cache-dir \
    'tensorflow-cpu==2.12.1' 'tensorflow-probability==0.20.1' 'numpy==1.23.5' 'scipy==1.10.1' \
    'pandas==1.5.3' 'anndata==0.8.0' 'arviz==0.12.1' 'xarray==2023.1.0' 'xarray-einstats==0.5.1' \
    'patsy==0.5.6' 'matplotlib==3.7.5' 'h5py==3.9.0' 'netCDF4==1.6.5' 'setuptools<81'
# Use the original wheel unchanged. The CPU distribution provides the tensorflow import.
# scanpy/rpy2 and alternative-regression dependencies are outside the original HMC path.
"${pip[@]}" install --no-cache-dir --no-deps \
    'https://files.pythonhosted.org/packages/35/e9/4f1ebf9efa3d0f34c6d2423ddbfa22c1a86ec2f9495af10ed49c0d3a35ae/scCODA-0.1.9-py3-none-any.whl#sha256=5f48321bf951fcc8f3bb0c9a033b19cd00df030a2690f42fa1401fd9d10dfd35'
"$py" "$tools_dir/verify_cpu.py" > "$prefix/RUNTIME.json"
"${pip[@]}" freeze --all > "$prefix/versions.txt"
mkdir -- "$prefix/bin"
printf '%s\n' '#!/bin/sh' 'exec "$(dirname -- "$0")/../venv/bin/python" "$@"' > "$prefix/.verified-python"
chmod 0755 "$prefix/.verified-python"
mv -- "$prefix/.verified-python" "$prefix/bin/python"
