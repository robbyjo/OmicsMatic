# Original metilene differential methylation analysis

Three commands call metilene 0.2-8. In corpus paper P174 the authors report metilene differential methylation analysis, a minimum of ten CpGs, an effect threshold and adjusted significance filters. The paper and deposited preprocessing environment leave the executable version and correction method unspecified. The 2018 release supplies a reproducible paper-era implementation. [P174](https://doi.org/10.1016/j.ajhg.2025.12.004) · [metilene methods](https://doi.org/10.1101/gr.196394.115) · [Provider releases](https://legacy.bioinf.uni-leipzig.de/Software/metilene/Downloads/)

## Install and run

The authors distributed source, Linux executables, a manual and Perl wrappers under GPLv2. Verify the 0.2-8 archive SHA-256 `d0bef6ebae4905290fae4c0794c1bffe46acd3fb9f228cb5e9c1fae268baed91`. The released `metilene_linux64` executable has SHA-256 `41d56a10b8c6330df1cf56ad19a9e8e70be98d5b70c7305a6a504fc21892c026`. Pass its path with `--executable`. The adapter also checks `$HOME/.local/opt/omicsmatic/metilene/0.2-8/bin/metilene` and `PATH`. [Release archive](https://depot.galaxyproject.org/software/metilene/metilene_0.2.8_src_all.tar.gz) · [Installation script](../../../tools/literature/metilene/original_setup.py) · [Runtime checksums](ORIGINAL-RUNTIME.json)

```bash
java -jar omicsmatic.jar metilene original-discover --matrix ratios.tsv --group-a tumor --group-b normal --adjust bonferroni --out discovery
java -jar omicsmatic.jar metilene original-regions --matrix ratios.tsv --group-a tumor --group-b normal --regions intervals.bed --adjust bh --out windows
java -jar omicsmatic.jar metilene original-cpg --matrix ratios.tsv --group-a tumor --group-b normal --min-a 2 --min-b 2 --seed 42 --out cpgs
```

Supply a tab-delimited matrix with contig, one-based CpG position and one fraction in [0,1] per sample. Group prefixes match sample headers case-sensitively. Keep CpGs unique and sorted within each contig. BED intervals use zero-based starts and exclusive ends, sorted in matrix contig order. A well-formed BED can include contigs absent from a sparse matrix. The adapter forwards every interval and warns with the count of absent contigs and intervals. The original scans sites sequentially. Run overlapping interval sets separately when each requires full coverage.

`--min-cpgs`, `--min-diff`, `--max-distance`, `--max-segment`, `--valley`, `--threads`, `--min-a`, `--min-b`, `--seed`, and `--adjust bonferroni|bh` forward source parameters. Defaults include a 300-bp maximum gap, 10 CpGs, an absolute difference of 0.1, one worker, a valley threshold of 0.7 and seed 26061981. Each arm normally needs ceiling(0.8 × sample count) observed values. The original can impute eligible missing cells. Use explicit per-arm minimums and a consistent seed for comparisons. If a fraction contains an exponent, such as `1e-2`, the original C parser classifies it as missing. Enter `0.01` to include that observation. [Source manual](https://legacy.bioinf.uni-leipzig.de/Software/metilene/Manual/)

## Results and warnings

`original.tsv` preserves the ten source fields. `results.tsv` adds labels for contig, BED start and end, adjusted p-value, mean A minus mean B, CpG count, Mann–Whitney p-value, two-dimensional KS p-value, and the two group means. Single-CpG mode emits a dot for the two-dimensional KS test. Adjustment uses the two-dimensional KS test for regions and the Mann–Whitney test for CpGs. The source log and manifest report the family size, which can exceed the number of rows after filtering.

**De novo calls depend on the executable build.** The authors' binary called 314 regions across 5,166 tests on 24,000 measured colon CpGs. Bioconda's 0.2.8 build called 185 regions across 2,655 tests on the same matrix and defaults. Both executables report version 0.2-8. All three targeted-region and single-CpG cross-build controls matched byte for byte. Use the authors' released Linux binary to reproduce this de novo benchmark. [Direct comparison](ORIGINAL-DIRECT.json)

**Check coverage before interpreting targeted regions.** When an interval on a represented chromosome contains no input CpG, metilene can assign it a neighboring site. An absent chromosome can even yield a zero-CpG row with raw p-value sentinels of 2 and nonfinite group means. The adapter preserves all original rows and their correction family in `original.tsv`. `region-eligibility.tsv` identifies every original row and records the reason when an interval has no measured CpG, has a zero source CpG count, or contains nonfinite statistics. `results.tsv` includes only eligible region rows. [Observed source behavior](ORIGINAL-PARSER.json)

**Use decimal integers for coordinates and explicit missing values.** A BED value such as `1.8e+07` was interpreted as `1` by the original executable. In a matrix with blank fields, the original tokenizer can silently shift observations into other sample columns. The packaged command rejects these inputs. Write `18000000` for the BED coordinate and `NA`, a dot or a dash for a missing methylation measurement. The invalidated original regional outputs remain labeled in private retention. [Parser and coordinate controls](ORIGINAL-PARSER.json)

A missing binary or incompatible version returns status 3 with installation instructions. Invalid input, partial execution or timeout returns status 2. A completed run with zero results emits a warning, labeled header-only output and the original test count. Review sample prefixes, fractions, coverage, BED boundaries and the reporting threshold.

## Verification and recovery

The six-sample human benchmark uses integer methylated and coverage counts in the Bioconductor colon WGBS experiment. There are three tumors and three matched normal tissues from Hansen and colleagues' study. metilene performs its usual group comparison, with no patient-pair model term. Of 958,541 original CpGs, 578,097 lie on chr22. The three panels cover the first 24,000 complete sites, a nested 1,500-site panel, and the first 8,000 sites with two or more observations per group. The last includes 3,043 missing cells. Predefined 2-kb windows depend only on coordinates. [Human study](https://doi.org/10.1038/ng.865) · [Release data](https://github.com/bioc/bsseqData/tree/303d335ce00cc0662dbe4ccdea57840723123e48) · [Panel extraction](../../../tools/literature/metilene/original_count_matrix.R)

Twelve profiles exercise all three modes, both adjustments, missing data, effect and segmentation thresholds, reversed biological groups and two workers. The direct and packaged comparison checks all fields, row multiplicities and source family sizes. Independent calculations check tumor mean, normal mean and their difference against all 11,150 single-CpG output rows in the large complete panel. [Direct execution](../../../tools/literature/metilene/original_direct.py) · [Packaged comparison](ORIGINAL-COMPARISON.json) · [Exact-generation software restore](ORIGINAL-REFERENCES.json) · [Private scientific readback](ORIGINAL-RETENTION.json)

The separate Galaxy chr19 regression panel supplies eight public fixture tracks and previously released expected tables. Its two wrapper revisions request metilene 0.2.6 and 0.2.9. The authors’ 0.2-8 binary reproduced all 102 rows and all ten printed fields for each of the newer Bonferroni and BH tables. All 102 older coordinates and numeric rows agree at their original reporting precision. [Fixture reproduction](../../../tools/literature/metilene/original_galaxy.py) · [Comparison](ORIGINAL-GALAXY.json)

To regenerate the controls, set `jar` to the full CLI JAR and `jar_sha256` to its verified SHA-256. Use a Linux host with Python 3.11+, R with SummarizedExperiment and GenomicRanges, Perl, and bedtools for the Galaxy control.

```bash
work=$(mktemp -d)
prefix="$HOME/.local/opt/omicsmatic/metilene/0.2-8"
python3 tools/literature/metilene/original_setup.py "$work" --prefix "$prefix" --prepare-human
python3 tools/literature/metilene/original_direct.py "$work" "$prefix"
python3 tools/literature/metilene/original_compare.py "$work" "$jar" "$prefix/bin/metilene" "$work/packaged" "$jar_sha256"
python3 tools/literature/metilene/original_galaxy.py "$work" "$prefix" --jar "$jar" --jar-sha "$jar_sha256"
```
