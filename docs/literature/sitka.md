# Sitka copy-number trees

[R007 in Nature Genetics](https://www.nature.com/articles/s41588-024-01988-0) used changes in copy number to group aneuploid breast epithelial cells. The [released figure scripts](https://github.com/marcjwilliams1/normal_brca_scdna/tree/0a73a8f0a763667bdeeb1621e5305120fb1ab643/scripts) read processed trees. For the study figures, use the published trees or run `process` on the archived estimates. For a new model fit, use `infer` and keep the results separate.

**The three archived trees reproduce after processing. Fresh fits differ from the archived estimates.** The study gives no precise Sitka revision or random state. Check the comparison below before interpreting branch lengths or cell groups.

## Inputs and commands

Run OmicsMatic with its usual Java runtime. Give every run a new output directory. Conversion and tree processing are native Java operations.

```sh
java -jar omicsmatic.jar sitka convert --input counts.csv --out converted
java -jar omicsmatic.jar sitka process --input B2-16_sitka_input.csv \
  --tree B2-16-sitka.newick --out archived
java -jar omicsmatic.jar sitka infer --input B2-16_sitka_input.csv \
  --profile study --java /private/jdk8/bin/java \
  --lib /private/sitkatree/sitka/build/install/nowellpack/lib --out fresh
```

* **Conversion.** Use a CSV header like `bin,A,B` with a row such as `1_1_500000,2,3`. Use nonnegative integer counts, chromosomes 1–22, X or Y and consistent 500,000-base bins. The converter sorts the bins by chromosome and start. It compares starts exactly 500,000 bases apart on one chromosome, assigning 1 to a change and 0 to an equal count at the earlier bin. Boundaries and gaps are skipped. It rejects short steps and overlapping intervals. Check bin widths yourself. The output is `binary.csv`.
* **Binary matrix.** Both `process` and `infer` take CSV with exactly three columns `cells,loci,tipInclusionProbabilities`. Provide one 0 or 1 for every combination, with at least two cells and one locus. Use letters, digits, underscores, dots and hyphens in IDs. Keep any `cell_` and `locus_` prefixes consistent. The study matrices already have this format.
* **Tree processing.** Supply an unweighted raw Newick tree with an unnamed root, `cell_` tips and `locus_` nodes. All input IDs must occur once. The processor prunes subtrees without cell tips, preserves single-child marker nodes, strips the prefixes and assigns unit length to every edge including the cell tips. Read `processed.newick` as a count of edges along each path. These lengths do not measure elapsed time.

## Private inference runtime

Build [Sitka at 14ef16c](https://github.com/UBC-Stat-ML/sitkatree/tree/14ef16cb4fb695ef22fc98482c654c5ce555e539) in an isolated environment. We tested Temurin 8u514 and Gradle 4.2.1. With that JDK and Gradle on the build shell's path, run `gradle --no-daemon --max-workers=2 installDist` in the repository's `sitka` directory. Supply the Java 8 executable and complete `build/install/nowellpack/lib` directory. Keep the build and its dependencies private. The adapter checks the embedded model source and records runtime hashes. Verify your checkout and Java version separately.

Choose the profile explicitly.

* `study` passes the supplied matrix directly to Sitka's noisy binary model, using a single worker. The tested build defaults to parallel tempering with 8 chains, 1,000 scans and seed 1. This profile describes how the released inputs enter the model. It does not establish which settings produced the published trees.
* `tutorial` first runs StraightenJitter with neighborhood size 2 and Filter with lower fraction 0.05. It uses 10 chains, 10,000 scans, forward initialization, one pass per scan and global false-positive and false-negative bounds of 0.1 and 0.5. Preprocessing can change the retained loci.

Optional overrides include `--scans`, `--chains`, `--seed`, `--heap-mb` (default 1400) and `--timeout-seconds` (default 86400 per stage). Keep `fit/samples/phylo.csv`, `average/average.csv`, `estimate/tree.newick` and `processed.newick` with the run manifest. Review `fit.log` and `fit/monitoring`, assess mixing and compare independent seeds before using a single estimated tree. See the [Sitka method](https://doi.org/10.24072/pcjournal.292).

**SKIP3** means a required file or runtime is missing. Restore it where allowed or skip that analysis. **FAIL2** means an input, tree, model or runtime check failed. Review the diagnostic and logs, fix the cause and rerun with a new output directory. Use results only after exit 0.

## Comparison with the release and the upstream program

The [study archive](https://doi.org/10.5281/zenodo.13907883) contains `data_directory/trees` in `data_directory.zip`. Copy the three `_sitka_input.csv`, three `-sitka.newick` and three `-sitka-processed.newick` files for the cases below into `SOURCE/study`. Place the pinned upstream `example/cntob.R` under `SOURCE/sitkatree/example`. The [verifier](sitka/verify.py) checks their hashes. Use Python 3.11 or later with R, dplyr, tidyr, reshape2, data.table, optparse and ape.

```sh
python -I -B docs/literature/sitka/verify.py --java /path/to/java \
  --java8 /private/jdk8/bin/java --lib /private/sitkatree/sitka/build/install/nowellpack/lib \
  --rscript /path/to/Rscript --source SOURCE --jar omicsmatic.jar --out comparison.json
```

The converter matched 132 binary entries from the original R code on a synthetic fixture. A reduced tutorial run (20 scans and 2 chains) matched direct preprocessing, sampling, averaging and estimation. For all three released matrices, the packaged adapter matched direct upstream runs for the complete sample file (1,001 rows including the initial state), averaged matrix and raw estimate. The archived raw trees processed to the published trees line for line.

The table compares **fresh versus archived** processed trees using R ape. Each case had the same cell IDs. A clade is a distinct group of two or more cells below a node, excluding the whole tree. Marker agreement counts shared locus labels with identical descendant cells. Distances count edges between pairs of cells.

| Case | Cells × loci | Clades in common / archived / fresh | Markers retained, archived / fresh | Matching descendants / shared markers | Equal distances / pairs | Largest distance difference |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| B1-49 | 5 × 66 | 1 / 2 / 1 | 47 / 43 | 43 / 43 | 2 / 10 | 4 |
| B2-16 | 15 × 108 | 11 / 11 / 11 | 62 / 62 | 62 / 62 | 105 / 105 | 0 |
| B2-18 | 4 × 196 | 2 / 2 / 2 | 150 / 89 | 88 / 89 | 1 / 6 | 61 |

All three fresh raw Newick files differed from the archived files. B2-16 agreed on every reported structural measure. In B2-18 the groups agreed even though marker retention changed substantially. For B1-49 the fresh result also lost one nontrivial group. These checks cover the supplied binary matrices, inference and processing. Copy-number calling and the biological interpretation of the study remain outside the comparison.
