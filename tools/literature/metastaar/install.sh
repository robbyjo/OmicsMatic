#!/usr/bin/env bash
# Install into a user-supplied private library using the host R toolchain.
set -euo pipefail
P=$(realpath -m "${1:?new installation prefix}")
D=$(realpath -m "${2:?new temporary build directory}")
mkdir "$D"
mkdir -p "$P/library"
export R_LIBS_USER="$P/library"
cd "$D"
curl -fsSL https://cran.r-project.org/src/contrib/Archive/GMMAT/GMMAT_1.4.2.tar.gz -o GMMAT.tar.gz
curl -fsSL https://codeload.github.com/xihaoli/STAAR/tar.gz/7363e238dc1a25093eed5e1764997868b29dbd98 -o STAAR.tar.gz
curl -fsSL https://codeload.github.com/xihaoli/MetaSTAAR/tar.gz/d03e9c280744eef5ab2605fcfb7feaecd464b303 -o MetaSTAAR.tar.gz
sha256sum --check <<'SUMS'
be68948d61ddc4f18f46f0beed099fd55bdd54fdac446327d77526636b602b94  GMMAT.tar.gz
cc56992b1f2b7582dea481474d36375eb9c1c76ad1c558ae8feab2fbe627b623  STAAR.tar.gz
5d00cf31ea5cdca999afa092ed47641bb3de402b690c1ab21af2ef591cf387cd  MetaSTAAR.tar.gz
SUMS
mkdir staar src
tar -xf STAAR.tar.gz -C staar --strip-components=1
tar -xf MetaSTAAR.tar.gz -C src --strip-components=1
python3 - <<'PY'
from pathlib import Path
p = Path("staar/src/RcppExports.cpp")
source = p.read_bytes()
old = b"Rf_error(CHAR(rcpp_msgSEXP_gen));"
assert source.count(old) == 21
p.write_bytes(source.replace(old,b'Rf_error("%s", CHAR(rcpp_msgSEXP_gen));'))
PY
for pkg in GMMAT.tar.gz staar src; do R CMD INSTALL -l "$R_LIBS_USER" "$pkg"; done
Rscript --vanilla -e 'library(MetaSTAAR); library(SeqArray); stopifnot(packageVersion("MetaSTAAR")=="0.9.6.3")'
