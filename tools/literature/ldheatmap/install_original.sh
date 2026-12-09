#!/bin/sh
# Install the release and missing pinned dependencies into a fresh private R library.
set -eu
umask 077
if [ "$#" -ne 1 ] || [ -e "$1" ]; then
    echo "Usage: sh install_original.sh NEW_LIBRARY" >&2
    exit 2
fi
for tool in R Rscript curl sha256sum; do
    command -v "$tool" >/dev/null || { echo "SKIP3. Install $tool and a C/C++ compiler, then retry." >&2; exit 3; }
done
Rscript --vanilla -e 'need <- c("Rcpp","BiocGenerics","Matrix","survival","gdata","gtools","MASS","mvtnorm")
    missing <- need[!vapply(need, requireNamespace, logical(1), quietly=TRUE)]
    if (length(missing)) { message("SKIP3. Install these packages in the selected R environment: ",paste(missing,collapse=", ")); quit(status=3) }'
mkdir -m 700 "$1"
library=$(cd "$1" && pwd)
export R_LIBS_USER="$library"
stage=$(mktemp -d)
trap 'rm -f "$stage/combinat.tar.gz" "$stage/genetics.tar.gz" "$stage/snpStats.tar.gz" "$stage/LDheatmap.tar.gz"; rmdir "$stage"' EXIT
while read -r name repo commit checksum version; do
    if [ "$name" != LDheatmap ] && Rscript --vanilla -e 'a <- commandArgs(TRUE); quit(status=if (requireNamespace(a[1],quietly=TRUE) && as.character(packageVersion(a[1]))==a[2]) 0L else 1L)' "$name" "$version"; then
        continue
    fi
    archive="$stage/$name.tar.gz"
    if ! curl -fLsS --retry 3 "https://codeload.github.com/$repo/tar.gz/$commit" -o "$archive"; then
        echo "SKIP3. Download failed for $name. Enable permitted network access or provide the required preinstalled library." >&2
        exit 3
    fi
    printf '%s  %s\n' "$checksum" "$archive" | sha256sum -c -
    R CMD INSTALL --library="$library" "$archive" || { echo "SKIP3. Install R headers and C/C++ build tools, inspect the R error above and retry with a fresh library." >&2; exit 3; }
done <<'PACKAGES'
combinat cran/combinat cf25b00e2a3c79acf406e06efe44321c5e7f75bb 7f5da8721843d0895f3fe464ffadcda28cc7a616f8e489baa03ff86d57129967 0.0.9
genetics cran/genetics b96215a2ce0d9bac40f63d5747fb5f0efca2ce80 d5489c42a20199a238cf3539ee0889565b6ba8143dc4926d52a3d108986255a3 1.3.8.1.3
snpStats bioc/snpStats 4e783a87db7242d292d2381cc8670d5802139710 b26bb5fc19a3604dfc20c0b41dcefba7a30d9ad0fb60b951412160e7825d2b06 1.64.0
LDheatmap cran/LDheatmap d65416cb9839252cd8bdcc72e47d465d7736e755 0f1bf2d1ceaf58db357ba24738e5ed65319c3dcac036154865b96a36a3d0e427 1.0.6
PACKAGES
Rscript --vanilla -e 'stopifnot(as.character(packageVersion("LDheatmap"))=="1.0.6"); cat("LDheatmap library ready\n")'
