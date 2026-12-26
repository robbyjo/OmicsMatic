# Test coding mutation clusters with OncodriveCLUSTL

Run `intogen clustl` to test whether substitutions cluster along the concatenated coding sequence of a gene. The Java command works offline. It uses the triplet branch of the [IntOGen v2023 workflow](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/intogen.nf#L230-L282). [P042](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851938/) used IntOGen v2023 for driver discovery and names seven contributing methods. Its exact OncodriveCLUSTL installation, seed and intermediate data are unknown.

**Review WARNINGS.md and eligibility.tsv before fitting.** If no elements were tested, check chromosome names, coverage, intervals and signature mass. Do not pass an empty analysis to the consensus. **SKIP3** means a required file is unavailable. Provide it and use a fresh output directory. **FAIL2** means the analysis failed. Check the diagnostic, REF agreement, triplet weights and reference boundaries before retrying. Failed or skipped analyses publish no result tables.

```sh
java -jar omicsmatic-0.4.1.jar intogen clustl \
  --mutations cohort.tsv --regions regions.tsv --reference hg38.fa \
  --signature signature.json --seed 17 --out clusters
```

## Prepare matched inputs

* Use tab-separated plain or gzip files with headers. Mutations require `CHROMOSOME POSITION REF ALT SAMPLE`. Supply uppercase ACGT substitutions. The reader preserves input order, recurrent observations and repeated samples. Check the reported omission counts.
* Regions require `CHROMOSOME START END ELEMENT SYMBOL`. Positions are one-based and inclusive. Supply one stable ID per gene symbol and disjoint coding segments per ID. Optional `STRAND` is + by default. Both strands concatenate in ascending genomic order. The reader omits single-base intervals and MT. Chromosome labels in the two tables must match exactly.
* Use a matching plain hg38 FASTA with at least 16 bases beyond both ends of each tested segment. An existing adjacent `.fai` is checked. Eligible genes undergo an extra REF consistency check. Supply a flat JSON object of finite nonnegative substitution weights such as `{"ACA>G":0.5,"ACA>T":1}`. Use genomic orientation, with three reference bases and a different central alternate. Missing keys and N contexts have zero weight. A padded exon without mass masks the gene. A zero-mass draw window within an otherwise supported region fails the run.
* Record a decimal seed from 0 through 4294967295. Keep the same inputs, order, reference and signature when comparing runs. The command hashes scientific inputs and detects changes during execution.

## Interpret the results

Use `elements_results.txt` directly as `--oncodriveclustl` in [intogen fit](FIT.md) for the same cohort with the other six tables and a suitable census. The consensus uses the analytical probabilities. The cluster table `clusters_results.tsv` gives locations, widths on the concatenated sequence, sample counts and probabilities. The two coordinate ranges on a junction describe the endpoint exons. CGC is unavailable in the original hg38 profile.

The minimum is two substitutions per element and per cluster. The smoother and merging window are both 11 bases. Each of 1,000 simulations samples within the original exon using a shifted 31-base window, shortened for small exons. The seed stream restarts for each simulation partition and is shared across each group of 100 eligible elements. The empirical formula adds one to the number of scores at least as large as observed and divides by 1,000. It can return 1.001. The Java implementation preserves this behavior and warns when it occurs.

The analytical fit selects one of ten Gaussian bandwidths with five contiguous folds of 1,000 shuffled scores. The selected factor scales the sample standard deviation for tail integration. Near-tied bandwidth scores, constant data and machine-tail probabilities are sensitive to numerical rounding. Irrecoverably singular fits fail. Each of the three probability columns gets a separate Benjamini–Hochberg adjustment over elements with finite analytical probabilities. Blanks mean untested. The eligibility file distinguishes insufficient mutations, absent clusters and zero signature mass. The skin-cancer five-base branch, signature estimation, plots and general simulation modes are outside this command.

## Reproduce the control

The [dedicated v2023 methods guide](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/docs/source/methods_driver_discovery.rst#L76) identifies [1.1.3](https://pypi.org/project/oncodriveclustl/1.1.3/). The [container recipe](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/build/containers/oncodriveclustl/Singularity) uses a floating install. The [comparison record](ONCODRIVECLUSTL.json) contains the release and dependency hashes, original generated tables and per-column errors. Its two seeds exercise recurrence, junctions, clipped windows, 102 mutations requiring partitioning and three untested genes. These are software checks with generated sequences and substitute inputs for the other consensus methods. Reproduction of the study remains unverified.

From the project root with Python 3.11 or newer, run the offline comparison in a new directory.

```sh
python -B tools/literature/intogen/verify_oncodriveclustl.py \
  --jar build/cli/omicsmatic-0.4.1.jar --work check-clustl \
  --recorded docs/literature/intogen/ONCODRIVECLUSTL.json
```

To regenerate both original tables on Linux, use an isolated Python 3.12 environment with the listed dependencies and the unmodified 1.1.3 package. Replace the recorded argument with `--source-archive /path/to/oncodriveclustl-1.1.3.tar.gz`. The verifier checks the release archive and installed files, supplies its own generated chromosome and runs with one worker. It does not install software or download reference data.
