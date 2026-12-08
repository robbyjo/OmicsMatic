#!/bin/sh
# Compile two original executables in a new private user directory.
set -eu
[ "$#" = 2 ] || { echo "Usage: sh install_runtime.sh 0.935|0.944 NEW_DIRECTORY" >&2; exit 2; }
case "$1" in
  0.935) commit=fe3546fd4a8cb1f7462799b38b0aac620ca40fe0 ;;
  0.944) commit=32460d5932208f9bab12b26ba2bb1b0e8b4050d3 ;;
  *) echo "Supported ANGSD versions are 0.935 and 0.944" >&2; exit 2 ;;
esac
version=$1
umask 077
dest=$(realpath -m -- "$2")
[ ! -e "$dest" ] && [ ! -L "$dest" ] || { echo "Use a new installation directory" >&2; exit 2; }
for tool in git gcc g++ make autoreconf sha256sum; do
  command -v "$tool" >/dev/null || { echo "Missing $tool. Install the Linux build prerequisites or skip the original analysis." >&2; exit 3; }
done
stage=$(mktemp -d -- "$(dirname "$dest")/.angsd-build.XXXXXXXX")
trap 'rm -rf -- "$stage"' EXIT
trap 'exit 130' INT HUP TERM
git clone -q --depth 1 --branch "$version" https://github.com/ANGSD/angsd.git "$stage/angsd"
git clone -q --depth 1 --recursive --shallow-submodules --branch 1.20 https://github.com/samtools/htslib.git "$stage/htslib"
[ "$(git -C "$stage/angsd" rev-parse HEAD)" = "$commit" ]
[ "$(git -C "$stage/htslib" rev-parse HEAD)" = 0cadce238af0c6398751999bad703d4b19615860 ]
[ "$(git -C "$stage/htslib/htscodecs" rev-parse HEAD)" = ffda7310c4b3292955561d6c3b1743cb82bfe26b ]
cd "$stage/htslib"
autoreconf -i
./configure --without-libdeflate
make -j2 libhts.a
cd "$stage/angsd"
make -j2 HTSSRC="$stage/htslib" angsd
make -C misc contamination
mkdir "$dest" "$dest/misc"
cp angsd "$dest/angsd"
cp misc/contamination "$dest/misc/contamination"
{
  printf 'revision=%s\n' "$version"
  for bin in angsd misc/contamination; do
    printf '%s.sha256=' "$(basename "$bin")"
    sha256sum "$bin" | cut -d' ' -f1
  done
} > "$dest/angsd-runtime.properties"
printf 'Installed ANGSD %s. Use --runtime "%s".\n' "$version" "$dest"
