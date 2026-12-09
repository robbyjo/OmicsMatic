#!/bin/sh
# Install an unmodified upstream release in a new isolated R library on Linux.
set -eu
if [ "$#" -ne 2 ]; then echo "Usage: sh install_runtime.sh 1.0-11|1.0-10 NEW_DIRECTORY" >&2; exit 2; fi
case "$1" in
  1.0-11) commit=46c2b9c9fa82c2507f2b084f0b37d862a0825f4b; digest=8fb3b2c84827e9697abb75e2fc71ffec82031db59514879d35b62257365a10f5 ;;
  1.0-10) commit=1aaa48d26d3b8382b72c856091f7da4292e04c0f; digest=6e73ab0e4bac76dc852429899311b6e74eed0f586a6c8df362c0731a0cd020f1 ;;
  *) echo "Use release 1.0-11 or 1.0-10." >&2; exit 2 ;;
esac
dest=$2
if [ -e "$dest" ] || [ -L "$dest" ]; then echo "Choose a new runtime directory." >&2; exit 2; fi
for program in R Rscript perl curl tar sha256sum make; do
  command -v "$program" >/dev/null || { echo "SKIP3. Install $program and rerun this installer." >&2; exit 3; }
done
Rscript --vanilla -e 'if (!all(vapply(c("coda","getopt"),requireNamespace,logical(1),quietly=TRUE))) quit(status=3)' || {
  echo "SKIP3. Install the R packages coda and getopt into an accessible R library. Also install the R development headers and a C++ compiler." >&2; exit 3;
}
umask 077
parent=$(dirname "$dest")
mkdir -p -- "$parent"
work=$(mktemp -d "$parent/.contammix-install.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT HUP INT TERM
curl --fail --silent --show-error --location --retry 3 "https://codeload.github.com/plfjohnson/contamMix/tar.gz/$commit" --output "$work/src.tgz"
echo "$digest  $work/src.tgz" | sha256sum --check --status
mkdir "$work/src" "$work/runtime" "$work/runtime/library"
tar -xzf "$work/src.tgz" --strip-components=1 -C "$work/src"
R CMD INSTALL --library="$work/runtime/library" "$work/src" || {
  echo "SKIP3. This release requires compatible R headers (tested with R 4.4.3), a working C++ compiler, coda and getopt. Select the matching R and Rscript on PATH and retry." >&2
  exit 3
}
command -v Rscript > "$work/runtime/rscript"
Rscript --vanilla -e 'writeLines(.libPaths())' > "$work/runtime/r-library-paths"
printf '%s\n' "$commit" >"$work/runtime/source-commit"
printf '%s\n' "$1" >"$work/runtime/release"
(cd "$work/runtime" && sha256sum library/contamMix/DESCRIPTION library/contamMix/libs/contamMix.so library/contamMix/R/contamMix.rdb library/contamMix/R/contamMix.rdx library/contamMix/exec/sam2mn.pl library/contamMix/exec/estimate.R > installed-files.sha256)
mv -T --no-clobber -- "$work/runtime" "$dest"
[ ! -e "$work/runtime" ] || { echo "Runtime already created by another installation; inspect it before retrying." >&2; exit 2; }
echo "Installed contamMix tag $1. Set OMICSMATIC_CONTAMMIX_RUNTIME=$dest or use --runtime."
