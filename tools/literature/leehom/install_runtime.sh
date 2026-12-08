#!/bin/sh
# Build a private historical leeHom runtime from upstream. No system installation.
set -eu
usage() { echo "Usage: sh install_runtime.sh 1.1.5|fa36f20 NEW_DIRECTORY" >&2; exit 2; }
[ "$#" = 2 ] || usage
case "$1" in
    p025|1.1.5|v.1.1.5|31f16ec94400ffc6c2fdd8879b0b0c09fa8a12e0)
        rev=31f16ec94400ffc6c2fdd8879b0b0c09fa8a12e0
        bam=48233a28881f887b5847a031c5febbee19fcb3ad
        gab=2789928a40469ae1e4ab3b085d8f0f250d1f6b72
        standard=gnu++11 ;;
    p071|fa36f20|fa36f20cd8720ebb596c155a8ea1bdd716a7e69e)
        rev=fa36f20cd8720ebb596c155a8ea1bdd716a7e69e
        bam=2d7685d2aeedd11c46ad3bd67886d9ed65c30f3e
        gab=3b5eaf4a7c9474adbf17366977741d2c4fafb3f5
        standard=gnu++98 ;;
    *) usage ;;
esac
umask 077
dest=$(realpath -m -- "$2")
[ ! -e "$dest" ] && [ ! -L "$dest" ] || { echo "Destination already exists: $dest" >&2; exit 2; }
for tool in git cmake make g++ sha256sum; do
    command -v "$tool" >/dev/null || { echo "Missing $tool. Install the Linux build prerequisites or skip the original analysis." >&2; exit 3; }
done
stage=$(mktemp -d -- "$(dirname "$dest")/.leehom-build.XXXXXXXX")
trap 'rm -rf -- "$stage"' EXIT
trap 'exit 130' HUP INT TERM
git init -q "$stage/source"
cd "$stage/source"
git remote add origin https://github.com/grenaud/leeHom.git
git fetch --depth 1 origin "$rev"
git checkout --detach -q FETCH_HEAD
[ "$(git rev-parse HEAD)" = "$rev" ]
# Historical .gitmodules can contain legacy network URLs. Use the original developers' HTTPS mirrors.
git -c url.https://github.com/.insteadOf=git://github.com/ submodule update --init --recursive
[ "$(git -C bamtools rev-parse HEAD)" = "$bam" ]
[ "$(git -C libgab rev-parse HEAD)" = "$gab" ]
cmake -S bamtools -B bamtools/build "-DCMAKE_CXX_FLAGS=-std=$standard"
cmake --build bamtools/build -j 2
if [ "$standard" = gnu++98 ]; then
    make -j2 "CXX=g++ -std=$standard"
else
    CXXFLAGS="-std=$standard" make -j2
fi
mkdir "$stage/install"
cp src/leeHom src/leeHomMulti "$stage/install/"
cd "$stage/install"
{
    printf 'revision=%s\n' "$rev"
    for binary in leeHom leeHomMulti; do
        printf '%s.sha256=' "$binary"
        sha256sum "$binary" | cut -d' ' -f1
    done
} > leehom-runtime.properties
# Place only the two executables and receipt in a new user-owned directory.
mkdir -- "$dest"
cp -- leeHom leeHomMulti leehom-runtime.properties "$dest/"
printf 'Installed private leeHom %s. Use --runtime "%s".\n' "$rev" "$dest"
