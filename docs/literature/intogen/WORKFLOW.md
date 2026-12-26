# IntOGen tumor driver-gene analysis

[Fit weights and rank genes from seven result tables](FIT.md) with `intogen fit`. The Java grid runs locally. The optional refinement needs the original v2023 combination environment.

Use `intogen lookup` to query published cohort driver calls. Use the scientific commands below to analyze a cohort or combine results from seven driver-discovery methods. The breast-cancer study P042 reports running v2023. The colorectal study P169 queried the 1 February 2020 driver resource. Selecting the right data release and deciding whether to fit a new cohort or query released results changes the scientific question. [Original v2023 software](https://github.com/bbglab/intogen-plus/tree/ac28bb1326985aa49103914ef3c6b8474e063d89) · [Breast-cancer study](https://doi.org/10.1038/s41586-025-09812-3) · [Colorectal study](https://doi.org/10.1038/s41588-024-01900-w)

## Query previously published calls

Supply the driver and cohort archives from the same release. The 2020 cancer-type code `COREAD` selects seven colorectal cohorts. `TCGA_WXS_COADREAD` is the ID of just one. Later releases use `COADREAD` as the disease code. A query gene can be absent from every selected cohort. `WARNINGS.md` documents irregular source fields and empty selections. [Release lookup and tier commands](NATIVE.md) · [Official downloads](https://www.intogen.org/download)

```sh
java -jar omicsmatic.jar intogen lookup --release 2020 \
  --drivers IntOGen-Drivers-20200201.zip --cohorts IntOGen-Cohorts-20200201.zip \
  --cancer-type COREAD --genes candidates.tsv --gene-column genename --out colorectal
```

## Run the released seven-method workflow

```sh
java -jar omicsmatic.jar intogen export-source --out intogen-source
java -jar omicsmatic.jar intogen run-original --input /data/mycohort \
  --datasets /opt/intogen/datasets --containers /opt/intogen/containers \
  --nextflow /opt/nextflow21/nextflow --profile local --seed 17 --out cohort-run
```

The workflow uses the original Nextflow DSL1 graph and its Singularity images. The input is an OpenVariant cohort directory with its mutation file and metadata, or an input supported by the released parser. The original graph splits input paths on whitespace. Keep names whitespace-free. Supply the assembly-matched reference resources and an environment authorized to use any restricted reference data, including the Cancer Gene Census. Use `--annotations FILE` for an alternative original annotations file. Use `--singularity FILE` to select an installed Singularity executable on a Linux host. The released graph uses 12 active images. Building all prerequisites also requires registered COSMIC access and upstream manual resource downloads. [Build prerequisites](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/build/README.rst) · [Upstream installation and input specification](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/docs/source/usage.rst)

On success, open `results/cohorts.tsv`, `mutations.tsv`, `drivers.tsv`, `unique_drivers.tsv` and `unfiltered_drivers.tsv` under the results directory. The adapter checks the Nextflow task trace and these final tables. A Nextflow process may ignore a task failure and exit zero while omitting the driver results. Inspect `nextflow-trace.tsv`, `nextflow.log`, and the engine stdout/stderr if that occurs. [Pinned Nextflow source](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/intogen.nf)

## Run dNdScv on a prepared cohort

```sh
java -jar omicsmatic.jar intogen dndscv-original --mutations cohort.tsv.gz \
  --datasets /opt/intogen/datasets --rscript /usr/bin/Rscript \
  --r-library /opt/intogen/r-library --out cohort-dndscv
```

Supply the original `sampleID, chr, pos, ref, mut` fields or the original formatter's `SAMPLE, CHROMOSOME, POSITION, REF, ALT` fields as tab-separated columns. The second layout is for variants that already passed the applicable cohort filters. Match the genomic coordinates to `datasets/dndscv/RefCDS.rda`. A run uses the released R wrapper and dndscv 0.0.1.0 and returns the original selection, annotated mutation and gene mutation tables. If the original R program writes only headers after a model error, OmicsMatic reports a failed analysis. Review `dndscv.stderr` and verify assembly and mutation input before retrying. [Original R stage](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/build/containers/dndscv/dndscv.R)

## Combine seven method outputs

Use the original v2023 program with a Python environment containing its combination package and compiled Schulze extension. `export-source` includes `v2023/combination/`, its requirements and its license. The bridge verifies the original Python scientific sources and records the compiled extension's checksum and dependency versions. The original combination needs the census and negative reference set under `--datasets`.

```sh
java -jar omicsmatic.jar intogen combine-original --datasets /opt/intogen/datasets \
  --python /opt/intogen/bin/python --oncodrivefml fml.tsv.gz --oncodriveclustl clustl.tsv.gz \
  --dndscv dndscv.tsv.gz --smregions smregions.tsv.gz --cbase cbase.tsv.gz \
  --mutpanning panning.tsv.gz --hotmaps hotmaps.tsv.gz --rng-seed 17 --out combined
```

Keep the eight original `cohort.*` products together. The optimizer's weights are in `cohort.step2`, gene-level evidence in `cohort.stouffer.out.gz`, and tier reports in `cohort.01.out.gz` and `cohort.05.out.gz`. Seed and retain the environment if comparing reruns. Optimization and imputation can vary. The Nextflow `--seed` setting applies to selected discovery methods. The standalone adapter's `--rng-seed` also sets Python and NumPy random state. [Original combination program](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/combination/intogen_combination/main.py)

## Results verified against the authors’ programs

On the authors’ public prostate exome example (112 donors, 5,764 input mutations, matched hg19 reference), the adapter reproduced all three original dNdScv tables byte for byte after decompression. The outputs include 20,091 gene-level selection results and 5,746 annotated mutation rows. The original warned about identical mutations across samples. Check sample independence before interpreting recurrence. [Prostate benchmark](ORIGINAL-PROSTATE.json)

A separate, explicitly artificial 100-gene dataset exercises all seven method inputs. The adapter reproduced all eight original combination products at the scientific table or mapping level. Native weighted Stouffer, Schulze ranking, ballot depth and tier comparisons are recorded independently. Neither the artificial control nor the prostate exome reconstructs the breast cancer patients’ historical seven-method inputs. [Original comparisons](ORIGINAL-COMBINATION.json) · [Native comparisons](ORIGINAL-NATIVE.json) · [Paper-specific findings and release discrepancies](PAPERS.md)

## Inspect ballots, weights and significance

Use `intogen ballots-original` with the same seven method arguments and Python executable, `--top N` and a fresh `--out`. This invokes the released strict parser and writes portable `ballots.tsv` and `pvalues.tsv`. The official full program fixes this ballot depth at 40. P042 reports 100. `ballots-original --top 100` reproduces that individual parsing choice. The paper's exact optimizer configuration and seven original raw method tables are needed to reproduce its historical combined calls.

```sh
java -jar omicsmatic.jar intogen schulze --ballots ballots/ballots.tsv \
  --weights combined/cohort.step2 --cgc cancer_gene_census_parsed.tsv --out ranked
java -jar omicsmatic.jar intogen stouffer --pvalues combined/cohort.step1b \
  --weights combined/cohort.step2 --fml fml.tsv.gz \
  --cgc cancer_gene_census_parsed.tsv --out weighted
java -jar omicsmatic.jar intogen tiers --combined combined/cohort.stouffer.out.gz \
  --threshold 0.05 --out tiers05
```

The native election reports weighted Schulze ranks and the original unweighted Borda comparison for the supplied ballots. The source uses a fixed 40 in the Borda calculation even when the supplied ballot depth differs. The native Stouffer calculation discards unusable method values, floors retained P values at 10⁻¹⁶ and uses absolute optimized weights. `QVALUE_before_fml` uses all genes with finite combined P values. `QVALUE_stouffer_w` uses rows with an observed OncodriveFML Q value after the original left join. `QVALUE_CGC_stouffer_w` uses genes in the supplied census. Omitting `--cgc` leaves the census-specific fields empty with a warning. Literal integer-only FML Q values can cause the original pandas operation to truncate adjusted values. OmicsMatic preserves this and reports it. [Weighted combination source](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/combination/intogen_combination/stouffer_script.py) · [Voting implementation](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/combination/intogen_combination/schulze_election.py)

**Exit 3 means an input, reference or runtime was unavailable.** Supply the item named in `WARNINGS.md` and retry in a new output directory. **Exit 2 means invalid input or a failed analysis.** Check the original runtime logs and assembly, method columns and version. Completed runs expose applicable scientific warnings in the output directory and on stderr. Protect cohort-level intermediates, provenance and original logs under the access controls for the cohort.
