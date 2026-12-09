# Upstream VIPER activity scoring

OmicsMatic can run three documented operations from the historical GPL Bioconductor **viper 1.6.1** package. `ttest-original` compares two groups of expression profiles using `rowTtest`. `area-original` runs `aREA` on supplied signatures. `viper-original` runs `viper` with one named regulatory network. The pancreatic cancer paper identifies the VIPER package but provides no R package version in its main text. Release 1.6.1 is a version-pinned scientific comparator. [Historical package description](https://github.com/bioc/viper/blob/c7b6b9ce68691f934fcfcef1a33fba4253263cc8/DESCRIPTION) · [Pancreatic cancer study](https://doi.org/10.1038/s41588-026-02714-8)

## Install the GPL release

On a host with R, build tools, and Biobase, e1071, KernSmooth, boot, MASS and nlme, run the project installer with a new destination. It verifies the archived source digests and installs unmodified viper 1.6.1, mixtools 1.0.4 and segmented 1.6-4. Its version and exported-function checks run before the library is made available. [Pinned installer](../../../tools/literature/viper-activity/install_original.py)

```sh
python3 tools/literature/viper-activity/install_original.py /path/to/new-viper-library
omicsmatic viper-activity area-original --expression expression.tsv --regulon edges.tsv \
    --minsize 20 --library /path/to/new-viper-library --out area-result
omicsmatic viper-activity viper-original --expression expression.tsv --regulon edges.tsv \
    --method scale --minsize 25 --library /path/to/new-viper-library --out viper-result
omicsmatic viper-activity ttest-original --expression expression.tsv --groups groups.tsv \
    --group1 CB --group2 CC --library /path/to/new-viper-library --out contrast-result
```

Gene expression and signature TSV files begin with `gene` and have one column per sample. Use unique gene and sample IDs. Explicit `NA` and `NaN` cells are accepted. For t tests the `sample, group` TSV must assign every sample one group and each selected group must contain at least two samples. The direction is group 1 minus group 2. Other group labels remain available for other comparisons. The output `signature.tsv` contains the gene, test statistic and two-sided P value.

The regulon TSV contains `network, regulator, target, tfmode, likelihood`. Use one record per unique network, regulator and target. Supply a signed mode between −1 and 1 and a nonnegative relative likelihood. Both scoring commands produce `activity.tsv` with regulator rows and sample columns. The aREA command also writes its unnormalized scores in `enrichment.tsv`. For single-network VIPER, `--method none` uses the supplied signatures directly. Set `--method scale|rank|mad|ttest` to run the corresponding upstream sample transformation. `--minsize` controls minimum regulon coverage. `--eset-filter` and `--adaptive-size` apply to VIPER. The explicit options make results independent of differences in default signature preparation across releases.

## Multi-network R runtime

**Release 1.6.1 has no metaVIPER API.** `meta-original` requires a user-authorized later installation with the `mvws` parameter. By default it checks for version 1.46.0, which has a separate Columbia evaluation license. Each user must obtain the appropriate license and private runtime. Specify another exact installed version with `--release`. The GPL installer above installs only the historical 1.6.1 release. [Later package license](https://github.com/bioc/viper/blob/b003118dedeac4f7f51e554b3a2df3f87390160e/LICENSE) · [MetaVIPER method](https://doi.org/10.1038/s41467-018-03843-3)

```sh
omicsmatic viper-activity meta-original --expression expression.tsv --regulon networks.tsv \
    --method none --mvws 1 --release 1.46.0 --library /path/to/authorized-library --out meta-result
```

A missing R executable, incompatible R package version or unavailable multi-network API yields **SKIP3**. Install the indicated prerequisite and rerun in a fresh output directory. Invalid input or upstream function errors yield **FAIL2**. Read the detailed error in `WARNINGS.md`, check your table headers, group coverage and target overlap, and retry. Scores such as `NA`, `NaN` or infinite t statistics are retained when the upstream function returns them. Review the corresponding genes before interpreting enrichment.

## B-cell comparison

The independent GPL bcellViper data release contains 6,249 expression rows across 211 samples and a 621-regulator network with 172,240 signed edges. We selected 15 normal profiles annotated as centroblasts, centrocytes or naive B cells (five per group). All 621 published likelihood vectors are positional relative to their named target vectors. The preparation script checks the matching lengths. It calls the original R functions directly on the released R objects and records full precision results. [Human data release](https://github.com/bioc/bcellViper/tree/a214acd4c55a063351c2b1b232101ac494339714) · [Generation and restoration](ORIGINAL-REFERENCES.json)

Nine configurations compare 34,968 numeric entries. They include the two-group CB versus CC t tests for all 6,249 genes, enrichment and normalized scores for the full network and a 32-regulator subset, all five sample transformations, and an adaptive-size run on the unfiltered expression background. Across these configurations the packaged R adapter reproduced every direct value; the largest Java difference was 1.32 × 10⁻¹³. [Numerical evidence](ORIGINAL-COMPARISON.json)

```sh
scripts=tools/literature/viper-activity
python3 "$scripts/original_references.py" restore bcellViper.rda docs/literature/viper-activity/ORIGINAL-REFERENCES.json
Rscript --vanilla "$scripts/original_bcell.R" bcellViper.rda normal-panels /path/to/gpl-library
python3 "$scripts/original_compare.py" --engine original --library /path/to/gpl-library \
    --data normal-panels --jar /path/to/omicsmatic.jar --work r-comparisons --out r-results.json
python3 "$scripts/original_compare.py" --engine native --library /path/to/gpl-library \
    --data normal-panels --jar /path/to/omicsmatic.jar --work java-comparisons --out java-results.json
```

## Independent MIT Python comparison

The separate Python implementation provides a public multi-network comparator. We ran its unmodified `pyviper.viper` entry point from Git tag **1.0.10**, commit `f86bb900489daf18b749588f897ce70f2acc595b`. The tag's setup metadata says 1.0.9 and its module reports 1.0.8. Reproduce the Git pin. The fetcher verifies each Python module against the tagged Git tree. [Tagged Python implementation](https://github.com/alevax/pyviper/tree/f86bb900489daf18b749588f897ce70f2acc595b) · [MIT license at that commit](https://github.com/alevax/pyviper/blob/f86bb900489daf18b749588f897ce70f2acc595b/LICENSE)

Two views of the released B-cell network test differing regulator coverage. The first contains 24 regulators. The second contains 24 and keeps edges with likelihood at least 0.2. The views share 16 regulators, and eight occur only in each view. Across 15 human expression profiles, Java and Python agreed on all 1,440 scores at powers 1, 2 and 4 to a maximum absolute difference of 2.13 × 10⁻¹⁴. These two views are a control for integration. Their shared source and network subsets are specified in the comparison code.

**Zero combined weight requires interpretation.** In a nine-gene control, all nine pooled values for the regulator with zero activity across networks were zero in pyVIPER and `NaN` with a warning in Java. The other 27 control scores agreed within 1.8 × 10⁻¹⁵. The historical Python result can also reorder sample columns. Match result rows and columns by ID. This release accepts integer powers; its vector input selects sample-specific network assignments. It does not implement the later R sigmoid parameter pair. These checks apply to the separate Python implementation. [Six configuration results](PYTHON-COMPARISON.json)

To repeat the measured calls, use a fresh Python environment. The evidence record identifies the dependency versions, including NumPy 1.26.4, pandas 2.3.3 and SciPy 1.15.3. Set BLAS and OpenMP to one thread for this comparison. The upstream package's other bundled collections are unnecessary for the supplied B-cell inputs.

```sh
scripts=tools/literature/viper-activity
python3 "$scripts/original_python_release.py" py-release
python3 -m venv py-env
py-env/bin/pip install numpy==1.26.4 pandas==2.3.3 scipy==1.15.3 scanpy==1.11.5 anndata==0.11.4 \
    loompy==3.0.8 joblib==1.6.0 statsmodels==0.15.0 tqdm==4.70.1
PYTHONPATH="$PWD/py-release" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    py-env/bin/python "$scripts/original_python_compare.py" --bcell normal-panels --sources py-release \
    --jar /path/to/omicsmatic.jar --output py-checks --report py-comparison.json
```
