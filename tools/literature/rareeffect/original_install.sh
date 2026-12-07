#!/usr/bin/env bash
# Restore public, immutable source objects with ORIGINAL-REFERENCES.json first.
set -euo pipefail
umask 077
test "$#" -eq 2 || { echo "usage: original_install.sh EMPTY_BUILD_DIR REFERENCES_DIR" >&2; exit 2; }
refs=$(realpath "$2")
mkdir -p "$1";d=$(realpath "$1");export d
test -z "$(ls -A "$d")" || { echo "Use an empty build directory" >&2; exit 2; }
r="$HOME/.local/opt/omicsmatic/rareeffect/1.5.2"
test ! -e "$r/Rlib/SAIGE" || { echo "A RareEffect runtime already exists; audit it before selecting a fresh installation." >&2; exit 3; }
mkdir -p "$r"/{lib,Rlib,extdata,bin} "$d"/{deps,r-downloads,source}
cd "$d"
echo '5760e6503bad965539a2469722b6be9a38b13ffd969cbfcefbddd52101b7b86e  SAIGE-main.zip' | (cd "$refs" && sha256sum -c -)
unzip -q "$refs/SAIGE-main.zip" -d source
tar -xf "$refs/public-build-sources.tar.gz" -C deps
for tgz in plink savvy shrinkwrap superlu; do tar -xf "deps/$tgz.tgz" -C deps; done
export R_LIBS_USER="$r/Rlib"
# Additional R dependencies in DESCRIPTION must already be available to the installed R.
R CMD INSTALL --library="$r/Rlib" deps/RcppParallel_*.tar.gz deps/docopt_*.tar.gz deps/lintools_*.tar.gz deps/MetaSKAT_*.tar.gz deps/slam_*.tar.gz deps/sparsesvd_*.tar.gz deps/qlcMatrix_*.tar.gz
s=deps/superlu-b814567e6cdeba61edffe45839a4043a46215c7a
cmake -S "$s" -B deps/superlu-build -DCMAKE_INSTALL_PREFIX="$r" -DBUILD_SHARED_LIBS=ON -Denable_tests=OFF -Denable_examples=OFF -DXSDK_ENABLE_Fortran=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build deps/superlu-build --parallel 4;cmake --install deps/superlu-build
src="$d/source/SAIGE-main";w="$d/buildsrc";mkdir -p "$w/.pixi/envs/default/include" "$d/plink-objects"
cp -r "$src"/{DESCRIPTION,NAMESPACE,R,src,man} "$w"
ln -snf "$d/deps/plink-ng-2.0.0-a.6.16" "$w/plink-ng"
ln -snf "$d/deps/savvy-2.1.0/include/savvy" "$w/.pixi/envs/default/include/savvy"
ln -snf "$d/deps/shrinkwrap-1.2.0/include/shrinkwrap" "$w/.pixi/envs/default/include/shrinkwrap"
for f in "$d"/deps/plink-ng-2.0.0-a.6.16/2.0/include/*.cc;do echo "$f";done | xargs -P4 -n1 bash -c 'set -e;g++ -std=c++17 -O2 -fPIC -c "$1" -o "$d/plink-objects/$(basename "$1" .cc).o"' _
g++ -shared -o "$r/lib/libplink2_includes.so" "$d"/plink-objects/*.o -lz -lzstd -lpthread -lm -ldeflate
ln -snf "$r/lib/libplink2_includes.so" "$w/libplink2_includes.so"
cat > "$d/Makevars" <<EOF
CXX14 = g++ -std=gnu++17
CXX14STD = -std=gnu++17
CXX14FLAGS = -O1 -g0 -fPIC
CXX17FLAGS = -O1 -g0 -fPIC
CXXFLAGS = -O1 -g0 -fPIC
LDFLAGS += -L$r/lib -Wl,-rpath,$r/lib
EOF
export R_LIBS_USER="$r/Rlib" LIBRARY_PATH="$r/lib" LD_LIBRARY_PATH="$r/lib" CPATH="$r/include:$r/include/superlu" R_MAKEVARS_USER="$d/Makevars" MAKEFLAGS="-j3"
R CMD INSTALL --no-multiarch --library="$r/Rlib" "$w"
cp "$src"/extdata/{run_RareEffect,calculate_RareEffect_PRS,step1_fitNULLGLMM}.R "$r/extdata/"
mkdir -p "$r/source/R";cp "$src/R/RareEffect.R" "$r/source/R"
cat > "$r/bin/Rscript" <<'RS'
#!/bin/sh
set -eu
p="$HOME/.local/opt/omicsmatic/rareeffect/1.5.2"
export R_LIBS_USER="$p/Rlib${R_LIBS_USER:+:$R_LIBS_USER}"
export LD_LIBRARY_PATH="$p/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
exec /usr/bin/Rscript "$@"
RS
chmod 755 "$r/bin/Rscript"
"$r/bin/Rscript" --vanilla -e 'library(SAIGE);print(packageVersion("SAIGE"));sessionInfo()'
