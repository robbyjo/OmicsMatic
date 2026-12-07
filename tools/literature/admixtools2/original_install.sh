#!/bin/sh
# Install verified public source archives over the existing locked R 4.2.3 base.
set -eu
if [ "$#" -ne 3 ]; then
  echo "Usage: original_install.sh ABS_R_BASE ABS_REFERENCE_DIR NEW_ABS_INSTALL_DIR" >&2
  exit 2
fi
base=$(realpath "$1")
refs=$(realpath "$2")
prefix=$3
case "$prefix" in /*) ;; *) echo "An absolute installation prefix is required" >&2; exit 2 ;; esac
umask 077
test -x "$base/bin/R"
test ! -e "$prefix"
mkdir "$prefix"
mkdir "$prefix/r-library" "$prefix/bin"
export PATH="$base/bin:$PATH" R_LIBS_USER="$prefix/r-library"
export OPENBLAS_NUM_THREADS=1 MAKEFLAGS=-j2
for pkg in bit_4.0.5 prettyunits_1.2.0 clipr_0.8.0 hms_1.1.3 tzdb_0.4.0 cubelyr_1.0.2 data.tree_1.1.0 \
           furrr_0.3.1 quadprog_1.5-8 bit64_4.0.5 progress_1.2.3 lobstr_1.1.2 vroom_1.6.5 readr_2.1.5 \
           admixtools-b9be65b5; do
  "$base/bin/R" CMD INSTALL --no-multiarch --library="$R_LIBS_USER" "$refs/$pkg.tar.gz"
done
# The wrapper locates its own overlay. Symlinks are confined to the new installation.
ln -s "$base" "$prefix/base-R"
cat > "$prefix/bin/Rscript" <<'WRAPPER'
#!/bin/sh
set -eu
prefix=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
export R_LIBS_USER="$prefix/r-library"
export PATH="$prefix/base-R/bin:$PATH"
exec "$prefix/base-R/bin/Rscript" "$@"
WRAPPER
chmod 700 "$prefix/bin/Rscript"
"$prefix/bin/Rscript" --vanilla -e 'library(admixtools); stopifnot(as.character(packageVersion("admixtools"))=="2.0.0", identical(dim(example_f2_blocks),c(7L,7L,708L)))'
