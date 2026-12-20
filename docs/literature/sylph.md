# sylph abundance estimates in P054

The [Danish atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823411/) used sylph 0.6.1 to compare short-read sample sketches with a catalog of assembled genomes. There are two entry points. Use `profile` for the original program's genome-level estimates. Use `clusters` to repeat the study's summation on its released relative-abundance matrix.

**Keep the denominators separate.** Taxonomic abundance uses estimated coverage. Sequence abundance also weights each estimate by genome size. Both are percentages within the matched catalog under the default profile settings. A zero-match sample has no genome estimates. Inspect `samples.tsv`, `WARNINGS.md` and `analysis-status.json` before interpreting results.

## Run the original profiler

Use Java 17 or later, Linux and an existing trusted [sylph 0.6.1](https://github.com/bluenote-1577/sylph/releases/tag/v0.6.1) executable. Set `JAR` to the executable OmicsMatic JAR and `SYLPH` to the executable file. If installation is permitted, the [Bioconda package](https://anaconda.org/bioconda/sylph) can be installed in a private environment.

```sh
conda create -n sylph061 -c conda-forge -c bioconda sylph=0.6.1=h4ac6f70_0
conda activate sylph061
SYLPH=$(command -v sylph)
"$SYLPH" --version
```

Supply trusted, precomputed 0.6.1 sketches with their original settings. Use one database and a tab-separated sample sheet named `samples.tsv`. The first column is the exact embedded name, or the stored filename when no name was set. The second is an absolute sketch path or a path relative to the sheet. Names and sketch paths must be unique. No automatic download occurs.

```tsv
sample_file	sketch
sample A	one.sylsp
sample B	two.sylsp
absent	empty.sylsp
```

```sh
java -jar "$JAR" sylph profile --sylph "$SYLPH" --database catalog.syldb \
  --samples samples.tsv --threads 1 --timeout 86400 --out results
```

The adapter runs `profile` once with the default abundance settings, one thread by default, and a timeout in seconds. It checks the sample identities in the [0.6.1 numeric sketch format](https://github.com/bluenote-1577/sylph/blob/2c75d893361de1deb38fddcf7c3f59f2a396c64c/src/types.rs), checks completion and count messages for each sketch, and validates all 15 output columns. Keep one genome per file in the database. Individual-record databases with repeated genome filenames cannot be represented by the two output keys. If a parallel run produces repeated or misplaced headers, retry with `--threads 1`. Each percentage column must total 100 within the tolerance for four-place rounding. The adapter preserves the original table in `profile.tsv`, the sparse percentage columns in `abundance.tsv` and the upstream diagnostics in `sylph.log`. It never fills missing estimates with zeros.

## Sum published genome abundances by cluster

Use the two tables under `Nitrifiers/data` in the authors' [Zenodo archive](https://zenodo.org/records/17162544). This Java calculation requires no local sylph executable. Its input is the merged taxonomy matrix produced after taxonomic annotation. It cannot take `profile.tsv` directly.

```sh
java -Xmx1500m -jar "$JAR" sylph clusters \
  --matrix MFD_SRnodrep_tax_relative_abundance.tsv \
  --groups mags_shallow_all.tsv --out cluster-results
```

The [study script through s2](https://github.com/KalinkaKnudsen/mfd_nitrifiers/blob/441af48a0dc34ae00b35ef1324f5b96ebad42e18/R_scripts/03_genome_quantification.R#L20-L44) keeps positive strain rows, joins genomes to dRep assignments, and groups by secondary cluster and sample. The command uses the study's exact sample path prefix and suffix, eight taxonomic ranks ending in `t__BIN.fa`, and the `bin`, `primary_cluster` and `secondary_cluster` fields. Parent rows are excluded to prevent double counting. Genome percentages can have up to four decimal places. Integer accumulation preserves that precision. The limit is 80 million cluster-by-sample cells.

`clusters.tsv` contains one row per positive cluster and sample, sorted by cluster and sample identifier. The percentages retain the original denominator. `summary.tsv` reports matrix and mapping counts. Do not sum these values again after joining cluster totals back to individual genomes.

## Diagnostics

* **SKIP3** indicates missing input or an unavailable original executable. If installation is unavailable, skip profiling. Otherwise restore the sketches, install the indicated release in an allowed location, and supply the executable path.
* **FAIL2** means the analysis failed. Check the reported identifier, version-specific file layout, cluster mapping, timeout or runtime message. Choose a fresh output directory for every retry.
* **NO_RESULT** with exit code zero indicates no reported matches or positive cells. Check the sample and database pairing or the input matrix. A partial set of matches can also leave individual samples without results.

## Verification

The [source pins](sylph/sources.json) identify the original binary, code, study archive and table checksums. The [runtime comparison](sylph/verify.py) uses deterministic numeric sketches with known relative weights. The [study check](sylph/study.py) compares the published matrix and assignments independently in Python and NumPy. These tests address different steps. Reconstructing the original atlas sketches, taxonomic annotation and geographic subsampling remain outside their scope.

### Reproduce the checks

Use Python 3.11 or newer, with NumPy for the study check. The original program check uses the Linux x86-64 Bioconda build identified above. Choose new receipt paths. The study check needs about 1.5 GB of temporary disk space to read two members from the compressed archive and write the comparison table.

```sh
python -I -B docs/literature/sylph/verify.py --java /path/to/java \
  --jar "$JAR" --sylph "$SYLPH" --out profile-check.json
python -I -B docs/literature/sylph/study.py --java /path/to/java \
  --jar "$JAR" --archive Nitrifiers.tar.gz --out study-check.json
```

The original executable and adapter gave identical profile bytes for a mixed test and for an empty result. In the mixture, coverage weights of 60 and 40 with a twofold difference in genome size gave 60.0000% and 40.0000% taxonomic abundance, versus 42.8571% and 57.1429% sequence abundance. The check also covers an absent executable, mislabeled and truncated samples and a bad database.

The released table from Knudsen and colleagues ([Zenodo record 17162544](https://zenodo.org/records/17162544), CC BY 4.0) has 10,507 sample columns, 19,246 genome rows and 6,088 higher-rank rows. Seven of 19,253 mapped genomes have no row. All observed genome IDs joined successfully. The authors' regular-expression substitutions and the Java literal filename rules agreed on these identifiers. The 1,721,362 positive genome cells yielded 1,223,242 positive cluster cells across 5,518 clusters. Every positive entry agreed with the independent calculation to within 1.5 × 10⁻¹⁴ percentage points. Sample totals ranged from 99.9984% to 100.0021% at the deposited precision. This comparison concerns the released table and does not establish coverage of other atlas samples.
