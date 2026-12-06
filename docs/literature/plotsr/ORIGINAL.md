# Original plotsr 1.0.0 comparisons

The release contains a four-genome *Arabidopsis thaliana* example. Col-0, Ler, Cvi and Eri have five chromosome-length records each. The three adjacent comparisons supply complete SyRI output tables. The BEDPE file covers Col-0 versus Ler. Three marker records and three tracks exercise gene annotations, 1001 Genomes SNPs and centromeres. [Original release](https://github.com/schneebergerlab/plotsr/tree/ce7641710f2f76ee6c09e1502a796a17b583f06f/example)

## Recover the original data and renderer

Use an empty Linux working directory. Set `PROJECT` to the OmicsMatic checkout and `JAR` to the runnable OmicsMatic JAR. The tested environment is Linux x86-64, with 74 Conda packages. The deployed interpreter, scientific-source hashes and exact dependency versions are in `RUNTIME.json`.

```bash
set -eu
W=$(pwd)
SCRIPTS=$PROJECT/tools/literature/plotsr
DOCS=$PROJECT/docs/literature/plotsr
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/plotsr/v1.0.0/plotsr-ce7641710f2f76ee6c09e1502a796a17b583f06f.tar.gz#1796548151025430' upstream.tar.gz
printf '%s  upstream.tar.gz\n' c702f979157a2f5e15eb36764b936fcbd3a936c7f1d7e527466f603a4af4ca0d | sha256sum -c -
tar -xzf upstream.tar.gz
SRC=$W/plotsr-ce7641710f2f76ee6c09e1502a796a17b583f06f
RT=$W/runtime
micromamba create -y -p "$RT" -f "$DOCS/conda-linux-64.txt"
"$RT/bin/python" -m pip install --no-deps --no-build-isolation "$SRC"
"$RT/bin/python" "$SCRIPTS/original_runtime.py" --source "$SRC" --lock restored-conda.txt --out restored-runtime.json
cp -r "$SRC/example" assets
for file in assets/*.gz; do gzip -cd "$file" >"${file%.gz}"; done
```

`REFERENCES.json` records the full 75,478,217-byte readback and SHA-256 for each of the 17 released example assets.

## Scientific and figure comparisons

The two original manifest files explicitly require Arial in six places. Upstream checks the system font family and raises an error if that font is absent. The Linux controls used a separately named copy with those six display settings changed to DejaVu Sans. The deposited input coordinates, marker positions, track data and all other settings were retained. Run from a working directory with sufficient space for the two expanded track files (363,694,650 bytes together).

```bash
cp -r assets assets-open-font
for f in markers.bed tracks.txt; do sed -i 's/Arial/DejaVu Sans/g' "assets-open-font/$f"; done
"$RT/bin/python" "$SCRIPTS/original_blocks.py" --assets assets-open-font --out direct-blocks
"$RT/bin/python" "$SCRIPTS/original_compare_blocks.py" --assets assets-open-font --original direct-blocks --out native --jar "$JAR"
python3 "$SCRIPTS/original_figures.py" --assets assets-open-font --out original-figures --python "$RT/bin/python"
python3 "$SCRIPTS/original_figures.py" --assets assets-open-font --out packaged-figures --python "$RT/bin/python" --jar "$JAR"
"$RT/bin/python" -m pip install --no-cache-dir --target "$W/pdf-verifier" PyMuPDF==1.24.14
PYTHONPATH="$W/pdf-verifier" "$RT/bin/python" "$SCRIPTS/original_compare_figures.py" --assets assets-open-font --direct original-figures --packaged packaged-figures --jar "$JAR" --out figures.json
python3 "$SCRIPTS/original_diagnostics.py" --assets assets --out diagnostics --python "$RT/bin/python" --jar "$JAR"
```

The 16 selection controls compare every ordered block, homolog group, chromosome length and class count. They cover SyRI, BEDPE, chromosome order, interval propagation, filtering and inter-chromosomal plotting. At the original drawing boundary, the verifier reads the Matplotlib chromosome lines and each Bézier patch. Across 15 successful original layouts, all 22,149 ribbon paths had the expected coordinates after projecting the original chromosome axes onto the Java figure. With `-R` upstream selected 231 merged blocks, then raised an exception while parsing a missing style value. The native table comparison covers those 231 rows. [Block and geometry results](ORIGINAL-BLOCKS.json)

The rendering checks cover R1–R10 from the unmodified example shell script, the README PNG and a regional PNG/SVG pair. They compare the complete decoded image at native PNG resolution or render a full PDF/SVG page at 144 dpi. Timing fields report the wall time for one run at the concurrent workload used during validation. [Figure results](ORIGINAL-FIGURES.json)

**Warnings.** An invalid chromosome order can make original plotsr exit zero and produce no figure. OmicsMatic reports exit 2 and preserves the upstream diagnosis. A missing interpreter reports exit 3. An out-of-range marker, overlapping GFF transcripts or an empty track can produce a usable plot with a diagnostic. Read `WARNINGS.md` and `render.log` before interpreting a sparse track. [Actual original and packaged diagnostics](ORIGINAL-DIAGNOSTICS.json)

## Literal Arial regional example on Windows

The Windows run used the public upstream source, local system Arial, CPython 3.9.13, NumPy 1.23.5, pandas 1.5.3, Pillow 9.5.0 and Matplotlib 3.3.4. The historical PNG identifies Matplotlib 3.3.4 in its metadata. Reproduction requires a legitimately installed Arial family on the Windows host. The packaged renderer accepts a Python interpreter with the pinned upstream `plotsr` package on its normal module path.

From the expanded original `example` directory, these are the direct and packaged commands. Each names the same three unmodified SyRI tables and literal marker and track manifests.

```powershell
$flags = @('--sr','col_lersyri.filtered.out','--sr','ler_cvisyri.filtered.out','--sr','cvi_erisyri.filtered.out','--genomes','genomes.txt','--tracks','tracks.txt','-S','0.5','-W','7','-H','10','-f','8','--cfg','base.cfg','--reg','col-0:Chr3:6600000-10000000','--markers','markers.bed')
& $python ../bin/plotsr @flags -b agg -o original-region.png
java -jar $jar plotsr render --python $python --format png --out packaged-region @flags
```

Direct original and packaged output were both 2,125 × 2,609, with all 5,544,125 RGB pixels identical. The archive's illustrative PNG measures 2,595 × 1,726. Its complete producing command was unavailable. The two renderers reproduce the same pixels for the published regional command and inputs. [Literal Windows comparison](ORIGINAL-WINDOWS-PACKAGED.json)
