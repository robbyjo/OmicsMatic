#!/bin/sh
# SPDX-License-Identifier: GPL-3.0-or-later
# Install the public upstream source and Python dependencies in a new private directory.
set -eu
umask 077
if [ "$#" -lt 1 ] || [ "$#" -gt 2 ] || [ -e "$1" ]; then
    echo "Usage: sh install_original.sh NEW_PRIVATE_DIR [PYTHON3.10]" >&2
    exit 2
fi
python_command=${2:-python3.10}
for tool in "$python_command" curl sha256sum tar; do
    command -v "$tool" >/dev/null || { echo "SKIP3. Install $tool or point to an existing installation." >&2; exit 3; }
done
"$python_command" -c 'import sys; sys.exit(sys.version_info[:2] != (3,10))' || { echo "SKIP3. Supply an existing Python 3.10 interpreter for the validated runtime." >&2; exit 3; }
mkdir -m 700 "$1"
dest=$(cd "$1" && pwd)
archive="$dest/source.tar.gz"
commit=9151eef7e99cba7b30393ba98a2b0781979e3876
url="https://codeload.github.com/gwas-catalog/sumstats-harmoniser/tar.gz/$commit"
curl -fsSL --retry 3 "$url" -o "$archive" || { echo "SKIP3. Enable permitted access to the official source archive or provide a matching local source installation." >&2; exit 3; }
printf '%s  %s\n' f1e662257ba8d4ae757f7218444d42f8626458463c7b3673b136f143358b679c "$archive" | sha256sum -c -
mkdir "$dest/source"
tar xzf "$archive" -C "$dest/source" --strip-components=1
rm -f -- "$archive"
"$python_command" -m venv "$dest/python" || { echo "SKIP3. Install the Python 3.10 venv support and retry in a fresh directory." >&2; exit 3; }
"$dest/python/bin/python" -m pip install --no-cache-dir numpy==1.26.4 pandas==2.1.4 duckdb==0.9.2 pysam==0.18.0 pyarrow==14.0.2 pyliftover==0.4 gwas-sumstats-tools==1.0.6 multimethod==1.9.1 || {
    echo "SKIP3. Enable permitted package downloads and provide the C compiler and Python development headers where binary wheels are unavailable. Retry with a fresh destination." >&2
    exit 3
}
"$dest/python/bin/python" -c 'import duckdb, pandas, pysam, pyarrow, pyliftover; from gwas_sumstats_tools.interfaces.data_table import SumStatsTable'
echo "Ready for original aligned. For the full workflow also provide Nextflow (tested 22.10.6), a compatible Java runtime, bash, bgzip and tabix."
