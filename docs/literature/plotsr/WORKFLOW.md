# Plotting synteny and structural rearrangements with plotsr

P066 plotted SyRI rearrangements among 22 primary autosomal scaffolds in Nearctic *Myotis*. P109 used SyRI 1.6.3 and plotsr 1.0.0 for grape haplotype alignments. All three OmicsMatic commands start from structural annotations and genome sizes or assemblies. Supply pair files in adjacent-genome order. For genomes A, B and C, the first file compares A to B and the second compares B to C. Preserve the reference and query chromosome identifiers in each file. [P066 methods](https://doi.org/10.1038/s41586-026-10932-7) · [P109 methods](https://doi.org/10.1038/s41588-024-01967-5) · [Original plotsr 1.0.0](https://github.com/schneebergerlab/plotsr/tree/ce7641710f2f76ee6c09e1502a796a17b583f06f)

## Prepare the genome and annotation files

The genome list contains a file path, a unique plotted genome name and optional semicolon-separated tags. Separate the columns with literal tabs. Specify `ft:cl` for a two-column chromosome ID/length table or `ft:fa` for FASTA. FASTA is the original default. Chromosome-length files avoid loading complete assemblies solely to obtain their lengths. Size tables must cover the coordinates used by the structural annotations. [Genome list example](https://github.com/schneebergerlab/plotsr/blob/ce7641710f2f76ee6c09e1502a796a17b583f06f/example/genomes.txt)

```tsv
lengths/A.tsv	A	ft:cl;lw:1.5
lengths/B.tsv	B	ft:cl;lw:1.5
lengths/C.tsv	C	ft:cl;lw:1.5
```

Use `--sr` once per SyRI comparison, or `--bp` once per plotsr-compatible BEDPE comparison. The BEDPE input carries the structural class as column seven. Follow the release’s example for the endpoints, orientation, tags and accepted spelling of each class. The renderer and native commands each consume a single annotation format per run. [Paired SyRI and BEDPE examples](https://github.com/schneebergerlab/plotsr/tree/ce7641710f2f76ee6c09e1502a796a17b583f06f/example) · [Original format readers](https://github.com/schneebergerlab/plotsr/blob/ce7641710f2f76ee6c09e1502a796a17b583f06f/plotsr/scripts/func.py)

The CLI resolves top-level paths from the current working directory. Relative paths *inside* genome and track lists use `--input-root DIR` when supplied. Otherwise the current working directory takes precedence, as in the original CLI, and files can also reside relative to their list. Use `--input-root` if both locations contain files with the same name. Spaces in paths work when each top-level command argument is quoted. The adapter writes private copies of the two lists with resolved file paths and preserves all remaining columns and tags.

## Inspect and draw in Java

Set `OMICS_JAR` to the OmicsMatic executable JAR. These commands use Java and require no external plotsr environment.

```bash
java -jar "$OMICS_JAR" plotsr inspect --genomes genomes.tsv \
  --sr A_vs_B.syri.out --sr B_vs_C.syri.out --chr Chr1 -s 10000 --out inspected

java -jar "$OMICS_JAR" plotsr draw --genomes genomes.tsv \
  --sr A_vs_B.syri.out --sr B_vs_C.syri.out --chr Chr1 -s 10000 -S 0.5 --out drawn
```

Both commands write `blocks.tsv`, `homologs.tsv`, `counts.tsv` and a manifest. `draw` also writes `plot.svg`, with chromosome axes and rearrangement ribbons. Use `--chrord FILE` for reference chromosome order or repeat `--chr ID` to select chromosomes in order. `--reg GENOME:CHR:START-END` selects a region. `--rtr` includes rearrangements inside the corresponding homologous regions. `--itx` selects the original interchromosomal mode. The class filters are `--nosyn`, `--noinv`, `--notr` and `--nodup`. `-R` joins uninterrupted neighboring synteny blocks. For the native SVG, `-v` rotates the chromosome layout and `-S` adjusts spacing. The native SVG uses its own typography for labels, ticks and legends. Use the original renderer for tracks, markers and the original figure styling.

## Render with the original Python software

Install the upstream source at commit `ce7641710f2f76ee6c09e1502a796a17b583f06f` and its dependencies in a Python environment. The adapter checks the installed 1.0.0 source files and records the Python, NumPy, pandas and Matplotlib versions. Identify the interpreter with `--python` or `PLOTSR_PYTHON`. One installation route is the Bioconda release. [Original installation and dependencies](https://github.com/schneebergerlab/plotsr/tree/ce7641710f2f76ee6c09e1502a796a17b583f06f) · [MIT license](https://github.com/schneebergerlab/plotsr/blob/ce7641710f2f76ee6c09e1502a796a17b583f06f/LICENSE)

```bash
conda create --prefix "$PWD/plotsr-env" -c conda-forge -c bioconda plotsr=1.0.0
export PLOTSR_PYTHON="$PWD/plotsr-env/bin/python"
"$PLOTSR_PYTHON" -c 'import plotsr; print(plotsr.__version__)'
```

The original four-genome example below assumes the release’s `example` directory is the working directory. Decompress the GFF and variant BED track files there first, preserving the supplied compressed originals. The markers and tracks are optional. [Full original genome, rotation and region commands](https://github.com/schneebergerlab/plotsr/blob/ce7641710f2f76ee6c09e1502a796a17b583f06f/example/plotsr.sh)

```bash
gzip -dc TAIR10_GFF3_genes.gff.gz > TAIR10_GFF3_genes.gff
gzip -dc 1001genomes.snps.sorted.bed.gz > 1001genomes.snps.sorted.bed

java -jar "$OMICS_JAR" plotsr render --genomes genomes.txt \
  --sr col_lersyri.filtered.out --sr ler_cvisyri.filtered.out --sr cvi_erisyri.filtered.out \
  --reg col-0:Chr3:6600000-10000000 --tracks tracks.txt --markers markers.bed --cfg base.cfg \
  -S 0.5 -W 7 -H 10 -f 8 -d 300 --format png --out arabidopsis-region
```

The original renderer also accepts `--chrname FILE` for a reference-chromosome display-name table. Use `-H` and `-W` for figure height and width in inches, `-f` for font size and `-d` for DPI. It runs headlessly and writes `plot.pdf` by default. `--format png|svg|pdf` changes the output type. `--filename "Region 1.svg"` selects a basename inside the new output directory. When both are supplied their extensions must agree. Use installed matching fonts and the same Matplotlib version when comparing layout, text or raster pixels with historical figures. The original release rejects an explicitly named marker or track font that the environment does not have. Install that font, or record an intentional font change in a private copy of the manifest. Even with Arial and Matplotlib 3.3.4, the original R5 recipe did not recreate the dimensions of the PNG shipped with the release. [Independent original comparison](ORIGINAL-WINDOWS.json)

## Warnings and recovery

On the original four-genome example with `-R`, plotsr 1.0.0 built the selected coordinate table and then raised an error while drawing the merged blocks. The Java tables agree with the captured original rows. The available original figure comparisons cover the other layouts. For a drawing with merged ribbons use `plotsr draw -R` and inspect the associated coordinates. [Original block and geometry comparisons](ORIGINAL-BLOCKS.json)

- **SKIP3** indicates a missing input, nested genome/track file, interpreter or supported original runtime. Read `WARNINGS.md`, provide the named file or compatible Python environment, and retry with a new output directory.
- **FAIL2** indicates an invalid option, inconsistent genome list, failed original analysis, incomplete figure or input that changed during the run. Check the pair order, chromosome names, genome build and coordinates. The original can exit zero after logging a scientific error. The adapter requires a completed figure of the requested type before it publishes success.
- A completed render can carry warnings, including ignored settings or font substitutions. Inspect `WARNINGS.md` if present and both `plotsr.log` and `render.log`. The original drawing is saved only after the adapter rechecks all consumed inputs. `runtime.json` records the verified original source and dependencies. Use fresh output directories for retries.
- **A joined-ribbon render can fail in plotsr 1.0.0.** On the authors’ four-genome example, `-R` produced 231 merged blocks and the original drawing routine then raised an error while reading their missing style annotation. Use `plotsr inspect -R` to export those merged coordinates or `plotsr draw -R` to draw them in Java. Omit `-R` when an original-rendered figure with individual blocks is required.
- **The original example explicitly requests Arial.** For its literal marker and track labels, choose a machine where Matplotlib can see that font. On a host where it is unavailable, supply an installed font in separate copies of the marker and track lists and record the change. The Windows comparison using Arial and Matplotlib 3.3.4 produced a different image size from the pre-rendered PNG bundled with the release. [Windows original comparison](ORIGINAL-WINDOWS.json)
