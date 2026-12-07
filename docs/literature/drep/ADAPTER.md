# Running original dRep 2.6.2

Use `compare-original` to calculate Mash and secondary comparisons and assign genome clusters. Use `dereplicate-original` to filter genome assemblies, cluster them, score the admitted genomes and save one representative FASTA per secondary cluster. Both commands run Matt Olm and colleagues’ released Python code. The environmental validation uses previously published cyanobacterial assemblies. [dRep paper](https://doi.org/10.1038/ismej.2017.126) · [2.6.2 source distribution](https://pypi.org/project/drep/2.6.2/#files)

## Inputs and commands

Write one plain FASTA path per line in `genomes.list`. Relative paths resolve against the list. dRep uses the basename as the genome identifier, so it must be unique. Use letters, digits, dots, underscores, plus signs or hyphens in basenames. ANImf uses `_vs_` as its pair separator. Directory names may contain spaces. When necessary the adapter stages an unchanged FASTA under its original basename and records its original path and SHA-256. Expand compressed FASTAs before running this historical release.

```sh
java -jar omicsmatic.jar drep compare-original \
  --genomes genomes.list --runtime-dir /opt/drep-2.6.2 \
  --algorithm ANImf --primary-ani 0.90 --secondary-ani 0.95 \
  --minimum-coverage 0.10 --processors 2 --out environmental-comparison

java -jar omicsmatic.jar drep dereplicate-original \
  --genomes genomes.list --runtime-dir /opt/drep-2.6.2 \
  --algorithm fastANI --secondary-ani 0.95 --genome-info quality.csv \
  --min-length 50000 --completeness 75 --contamination 25 --out representatives
```

The original defaults are ANImf, Mash primary ANI 0.90, secondary ANI **0.99**, minimum coverage 0.10, average linkage and six processors. The published example above selects 0.95 secondary ANI explicitly. Original clustering sets ANI to zero for coverage **less than or equal to** the supplied threshold before averaging reciprocal ANI values. ANImf supports `--coverage-method larger|total`. The larger setting takes the larger of the two fractions covered by the shared alignment. Total uses twice the aligned length divided by the sum of the two genome lengths. dRep’s fastANI route uses the directional fraction of matching query fragments emitted by fastANI. Its repaired pair table can carry zero ANI and zero coverage for missing matches. Groups with different primary clusters have no secondary comparison. [Original clustering source](https://github.com/MrOlm/drep/blob/71c9ca297f365129f3607797e25644414a742d0d/drep/d_cluster.py)

The minimum genome length defaults to 50,000 bases. Supplied quality tables use `genome,completeness,contamination` columns, with quality in percentage points and the genome identifier matching its FASTA basename. The source also accepts a tab-delimited table and optional `strain_heterogeneity`, `length` and `N50` columns. A full-path genome column can be normalized by original dRep. With no supplied quality table, original dRep runs Prodigal and CheckM using its installed reference data. `--checkm-method lineage_wf|taxonomy_wf` selects the original method. Supplying `--ignore-genome-quality true` requests the original length/N50-only route. It retains length filtering and omits completeness, contamination and strain heterogeneity from ranking. Defaults for `--completeness-weight`, `--contamination-weight`, `--strain-weight`, `--n50-weight` and `--size-weight` are 1, 5, 1, 0.5 and 0 respectively. `--linkage` selects the SciPy linkage used in the original workflow. [Original scoring source](https://github.com/MrOlm/drep/blob/71c9ca297f365129f3607797e25644414a742d0d/drep/d_choose.py)

## Runtime

Point `--runtime-dir` or `DREP_RUNTIME` at the POSIX environment prefix containing `bin/python` and the pip-installed original `bin/dRep`. The default deployment is `~/.local/opt/omicsmatic/drep/2.6.2`. The worker verifies the entry script body after its installer-generated shebang and all 13 shipped Python-module/version files against the 2.6.2 PyPI archive. Its SHA-256 is `8f5f65f4d20a84bdd79a869a181575a867c18847d4348e86d7845677d7faf6b1`. The package carries the MIT license. The validated environment uses Python 3.9, Mash 2.3, MUMmer 3.23 and fastANI 1.33. The restore helper installs the locked environment and verifies the original package. [Restore instructions](ORIGINAL.md) · [Exact environment](ORIGINAL-ENVIRONMENT.json) · [Release and checksums](https://pypi.org/project/drep/2.6.2/#files)

The command searches the selected environment’s `bin` first, followed by absolute directories on `PATH`. Both algorithms need Mash. ANImf also needs `nucmer` and `delta-filter`. The fastANI choice needs `fastANI`. Install Prodigal, CheckM and its reference database for automatic quality estimation. The original implementation constructs a few internal shell commands with unquoted paths. Place the runtime and Java’s temporary directory at shell-safe POSIX paths. For instance, set `-Djava.io.tmpdir=/tmp` before `-jar`. The published output directory can contain spaces. Matplotlib runs headless. `--timeout-seconds N` bounds the original analysis. Each invocation uses a new private dRep work directory and requires a new result directory.

## Scientific outputs and diagnostics

| Location | Contents |
| --- | --- |
| `data_tables/Bdb.csv` and `Cdb.csv` | Retained input genomes and their primary and secondary assignments |
| `data_tables/Mdb.csv` and `Ndb.csv` | Ordered Mash comparisons and ordered secondary-method comparisons within primary clusters |
| `data_tables/genomeInformation.csv` and `Sdb.csv` | Quality/assembly information supplied to original selection and its scores for dereplication |
| `data_tables/Wdb.csv`, `Widb.csv` and `dereplicated_genomes/` | One selected genome per secondary cluster, detailed winner information and original FASTA bytes |
| `figures/`, `warnings.txt`, `runtime.log` | Original figures, original cluster/winner warning text and console output |
| `analysis-status.json`, `manifest.yaml`, optional `WARNINGS.md` | Status, input and product identities, runtime details and warnings |

The adapter checks genome identities and the complete ordered pair roster expected for each method, checks ANImf’s filtered NUCMER headers, and verifies dereplication winner cluster identities, scores and FASTA hashes. It preserves original CSV columns, including the historical spelling `querry`. Output tables may contain paths from the original run. For inputs staged from a directory with whitespace, the unmodified Bdb.csv may reference a retired scratch directory. Recover the source FASTA from `manifest.yaml` at `analysis.input_genomes[genome].path`, verify `sha256`, and use `upstream_path` to identify the staged name. A warning about a failed plot is retained alongside the usable statistical results.

An exit of 0 means the requested analysis passed its output checks. Read warnings when `analysis-status.json` reports `completed-with-warnings`. Exit 3 identifies an unavailable input, selected engine or incompatible source installation. Restore the file or pinned runtime identified by the diagnostic. Exit 2 covers invalid options, duplicate names, original workflow failure, timeout or incomplete scientific outputs. Use the console log to distinguish quality-table mismatches, insufficient admitted genomes and upstream numerical errors. Diagnostics from failed runs omit partial scientific products.
