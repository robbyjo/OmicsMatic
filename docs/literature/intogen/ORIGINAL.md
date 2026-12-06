# IntOGen v2023 original software controls

The direct and packaged dNdScv runs tested every output row for the upstream Broad prostate example. It contains 112 public exome samples and 5,764 mutation rows on hg19. The three decompressed output files agreed byte for byte, including 20,091 gene selection tests and 5,746 annotated mutations. The package's own matching hg19 reference made this a test of the released dNdScv task. The default full v2023 pipeline builds an hg38 coding reference and first filters and lifts variants. The comparison also retained the upstream warning about checking recurrent sites across samples for independence. [Original prostate example](https://github.com/bbglab/intogen-plus/tree/ac28bb1326985aa49103914ef3c6b8474e063d89/test/pipeline/input/cbioportal_prad_broad) · [Original build recipe](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/build/datasets/dndscv.mk) · [Prostate comparison](ORIGINAL-PROSTATE.json)

## Runtime and original inputs

The source revision is the maintainer's v2023 tag, ac28bb1326985aa49103914ef3c6b8474e063d89. It contains requirements dated later than the May 2023 result deposit. A matching archive of the authors' precise execution environment for the 2023 catalog is unavailable. The workflow license is GPLv3. The source tree includes Apache-2.0 notices for the combination and core packages. The dNdScv distribution specifies GPL-3. [Pinned source](https://github.com/bbglab/intogen-plus/tree/ac28bb1326985aa49103914ef3c6b8474e063d89) · [Original runtime](ORIGINAL-RUNTIME.json)

Set WORK to a new private directory and PREFIX to a writable installation prefix. On the qualification host, PY39 was Python 3.9.19. Use the exact byte sizes and SHA-256 values in the runtime record before expanding either source archive. The individual test mutations and derived prostate results are retained in private analysis storage.

~~~bash
mkdir -p "$WORK" "$PREFIX"
cd "$WORK"
rev=ac28bb1326985aa49103914ef3c6b8474e063d89
curl -fL "https://codeload.github.com/bbglab/intogen-plus/tar.gz/$rev" -o intogen-v2023.tar.gz
curl -fL "https://media.githubusercontent.com/media/bbglab/intogen-plus/$rev/build/containers/dndscv/dndscv.tar.gz" -o dndscv.tar.gz
echo '10bc5f50ac7f6460f6b1b12467deb199be40522c16267ad2d8e51cd80ca0b7ee  intogen-v2023.tar.gz' | sha256sum --check
echo 'c00bfd80ace2a1d5e38afa4031131ea44eecce9bb83f5502f0085dd2fe560db1  dndscv.tar.gz' | sha256sum --check
tar -xf intogen-v2023.tar.gz
source_root="$WORK/intogen-plus-$rev"
"$PY39" -m venv "$PREFIX/combination"
py="$PREFIX/combination/bin/python"
"$py" -m pip install setuptools==58.2.0 Cython==0.29.36 wheel==0.48.0 pip==24.0
"$py" -m pip install -r "$source_root/combination/requirements.txt"
"$py" -m pip install --no-build-isolation --no-deps "$source_root/combination"
"$PY39" -m venv "$WORK/openvar"
"$WORK/openvar/bin/python" -m pip install open-variant==0.7.6 click==8.1.8 PyYAML==6.0.3 tqdm==4.70.1
~~~

Install the R/Bioconductor dependencies listed in ORIGINAL-RUNTIME.json into a compatible R installation. The test used R 4.6.2 and installed dNdScv 0.0.1.0 into a private library. On Ubuntu Noble the two additional R dependencies were installed without system changes by extracting r-cran-seqinr 4.2-36-1 and r-cran-segmented 2.0-3-1. The other R dependencies were already available. The reference receipt includes the two exact original GCS generation URIs and full SHA-256 of each object. Restore the reference CDS under the filename the original wrapper reads. The original dNdScv R package supplies the matching covariate data.

~~~bash
mkdir -p "$PREFIX/r-library" "$WORK/ubuntu" "$WORK/datasets/dndscv"
(cd "$WORK/ubuntu" && apt-get download r-cran-seqinr=4.2-36-1 r-cran-segmented=2.0-3-1)
for deb in "$WORK"/ubuntu/*.deb; do dpkg-deb -x "$deb" "$WORK/rdeps"; done
cp -a "$WORK/rdeps/usr/lib/R/site-library/seqinr" "$WORK/rdeps/usr/lib/R/site-library/segmented" "$PREFIX/r-library/"
R_LIBS_USER="$PREFIX/r-library" R CMD INSTALL -l "$PREFIX/r-library" "$WORK/dndscv.tar.gz"
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/intogen/dndscv/0.0.1.0/hg19/refcds_hg19.rda#1796568650586405' "$WORK/datasets/dndscv/RefCDS.rda"
~~~

## Reproduce the comparisons

Set TOOL to the checkout's tools/literature/intogen directory and JAR to the OmicsMatic package under test. The original and packaged runs expect new output paths.

~~~bash
python3 "$TOOL/original_prostate.py" direct --source "$source_root" --openvar "$WORK/openvar/bin/openvar" --datasets "$WORK/datasets" --r-library "$PREFIX/r-library" --out "$WORK/prostate-direct"
java -jar "$JAR" intogen dndscv-original --mutations "$WORK/prostate-direct/CBIOP_WXS_PRAD_BROAD.parsed.tsv.gz" --datasets "$WORK/datasets" --r-library "$PREFIX/r-library" --out "$WORK/prostate-packaged"
empty_status=0
java -jar "$JAR" intogen dndscv-original --mutations "$WORK/prostate-direct/empty.tsv.gz" --datasets "$WORK/datasets" --r-library "$PREFIX/r-library" --out "$WORK/prostate-empty" > "$WORK/empty.log" 2>&1 || empty_status=$?
python3 "$TOOL/original_prostate.py" compare --direct "$WORK/prostate-direct" --package "$WORK/prostate-packaged" --empty-process "$WORK/empty.log" --empty-exit "$empty_status" --jar "$JAR" --receipt "$WORK/ORIGINAL-PROSTATE.json"
export INTOGEN_PYTHON="$py" OPENBLAS_NUM_THREADS=1 PYTHONHASHSEED=0 OMP_NUM_THREADS=1
python3 "$TOOL/original_combination.py" fixture "$WORK/control"
python3 "$TOOL/original_combination.py" direct "$WORK/control" "$py" "$WORK/comb-direct"
python3 "$TOOL/original_combination.py" packaged "$WORK/control" "$JAR" "$WORK/comb-packaged"
"$py" "$TOOL/original_combination.py" compare "$WORK/comb-direct" "$WORK/comb-packaged" "$JAR" "$WORK/ORIGINAL-COMBINATION.json"
"$py" "$TOOL/original_native.py" --jar "$JAR" --python "$py" --control "$WORK/control" --combination "$WORK/comb-direct" --prostate "$WORK/prostate-direct/input/dnds.tsv.gz" --work "$WORK/native" --receipt "$WORK/ORIGINAL-NATIVE.json"
~~~

The seven-method control includes 100 artificial feature identifiers, seven complete input tables and 15 artificial positive labels. The genuine original optimizer assigned four weights of 0.25 and three zeros. Every row and field in six text tables and both original Python ranking mappings matched the package. The independent weighted Stouffer comparison had a maximum absolute difference of 2.22 × 10⁻¹⁶. The real-cohort ballot controls independently compared all 20,091 observed gene p/q rows and all 40 or 100 nominated genes and Schulze/Borda ranks. Those two controls supplied the single observed dNdScv method, marked the other six methods empty, and made no claim about COSMIC membership. The public P042 data lack the underlying seven gene-level input tables required for a historical run. [Combination results](ORIGINAL-COMBINATION.json) · [Native results](ORIGINAL-NATIVE.json) · [Paper-specific evidence](PAPERS.md)

The stock graph starts on Nextflow 21.04.1 and calls Singularity. On the qualification host ParseInput exited 127 with no Singularity executable. A separate diagnostic changed only the container setting and made the original OpenVariant and get_field.sh commands available on PATH. The unmodified graph completed six tasks including the cohort summary (112 samples, 5,764 rows). ProcessVariants failed. The engine still returned zero because this source process ignores failures. A production run requires the active image set, built offline reference datasets and any required third-party access. Inspect failed trace rows and require populated driver results before interpreting the run. The package preflight listed all 12 missing active images and exited 3. The checked distribution also declares a Mutrate image in its configuration, while its corresponding process is commented out. [Original usage](https://intogen.readthedocs.io/en/v2023/usage.html) · [Source graph](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/intogen.nf) · [Original runtime and traces](ORIGINAL-RUNTIME.json)
