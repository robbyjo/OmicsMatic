#!/usr/bin/env bash
# Install the publication-reproduction release and academic, noncommercial scoring models.
set -euo pipefail
umask 077
prefix=${1:?Supply a new absolute installation prefix}
py38=${2:?Supply a Python 3.8 interpreter}
archives=${3:?Supply a working directory for the public download archives}
[[ "$prefix" == /* && "$archives" == /* ]] || { echo 'Use absolute paths.' >&2; exit 2; }
"$py38" -c 'import sys; assert sys.version_info[:2] == (3, 8)'
mkdir -p -- "$(dirname -- "$prefix")" "$archives"
mkdir -- "$prefix" || { echo "Choose a new writable prefix; $prefix exists or is unwritable." >&2; exit 2; }
trap 'echo "Incomplete DeepRVAT installation at $prefix. Inspect the error and retry in a new prefix; the public launcher is installed only after a scoring smoke test." >&2' ERR
fetch() {
    local name=$1 url=$2 digest=$3
    if [[ ! -f "$archives/$name" ]]; then
        curl --fail --location --retry 3 --output "$archives/$name.part" "$url"
        printf '%s  %s\n' "$digest" "$archives/$name.part" | sha256sum -c
        mv -- "$archives/$name.part" "$archives/$name"
    fi
    printf '%s  %s\n' "$digest" "$archives/$name" | sha256sum -c
}
fetch release.tar.gz https://codeload.github.com/PMBio/deeprvat/tar.gz/f0a2e2535e32128b67c97b48b48082e6f344a173 6be3cd8cfe10cd80d94c807e832552ee03f80dd053aed58860f3cb9783ee4f0a
fetch pretrained_models.zip https://zenodo.org/api/records/12772611/files/pretrained_models.zip/content ec5ab8cb06685c4bd24409238152a624765a592c88972b897c3c685de9648ee7
fetch seak-0.4.3.tar.gz https://codeload.github.com/HealthML/seak/tar.gz/2d49c3977b22ed26587c864967726ab3bb6ba70e 5f1e56f4259e1f80aec72262692dcc86dc915d5e6c0bb5fb425a93e678b90355
"$py38" -m venv "$prefix/venv"
py="$prefix/venv/bin/python"
pip=("$py" -m pip --disable-pip-version-check)
"${pip[@]}" install --no-cache-dir 'pip==23.1.2' 'setuptools==59.5.0' 'wheel==0.40.0' 'numpy==1.21.6' 'Cython==0.29.37'
"${pip[@]}" install --no-cache-dir 'typing-extensions==4.12.2'
"${pip[@]}" install --no-cache-dir --no-deps --index-url https://download.pytorch.org/whl/cpu 'torch==1.13.1+cpu'
"${pip[@]}" install --no-cache-dir 'pytorch-lightning==1.5.10.post0' 'torchmetrics==0.10.3' \
    'numpy==1.21.6' 'pandas==1.5.3' 'scipy==1.10.1' 'pyarrow==11.0.0' 'h5py==3.8.0' \
    'dask[dataframe]==2023.5.0' 'pyranges==0.0.129' 'zarr==2.13.6' 'numcodecs==0.11.0' \
    'scikit-learn==1.1.3' 'optuna==2.10.1' 'sqlalchemy==1.4.54' 'statsmodels==0.13.5' \
    'pyyaml==6.0.1' 'click==8.1.8' 'tqdm==4.59.0' 'bgen==1.6.3'
"${pip[@]}" install --no-cache-dir --no-build-isolation --no-deps "$archives/seak-0.4.3.tar.gz" "$archives/release.tar.gz"
mkdir "$prefix/assets"
cp -- "$archives/pretrained_models.zip" "$prefix/assets/pretrained_models.zip"
tar -xOzf "$archives/release.tar.gz" deeprvat-f0a2e2535e32128b67c97b48b48082e6f344a173/pretrained_models/model_config.yaml > "$prefix/assets/model_config.yaml"
"$py" -m zipfile -e "$prefix/assets/pretrained_models.zip" "$prefix/assets/models"
helper=$(cd -- "$(dirname -- "$0")" && pwd)/verify_cpu.py
cp -- "$helper" "$prefix/venv/lib/python3.8/site-packages/omicsmatic_deeprvat_assets.py"
"$py" "$helper" "$prefix/assets" > "$prefix/RUNTIME.json"
"${pip[@]}" freeze --all > "$prefix/versions.txt"
mkdir "$prefix/bin"
printf '%s\n' '#!/bin/sh' 'exec "$(dirname -- "$0")/../venv/bin/python" "$@"' > "$prefix/.verified-python"
chmod 0755 "$prefix/.verified-python"
mv -- "$prefix/.verified-python" "$prefix/bin/python"
