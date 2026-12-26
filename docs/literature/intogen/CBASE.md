# CBaSE positive selection for IntOGen v2023

[P042](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851938/) identifies cBaSE as one of seven methods in the IntOGen v2023 consensus. This command runs the [modified v1.0 script](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/build/containers/cbase/cbase.py) for trinucleotide contexts and positive selection. Java prepares and checks the inputs, invokes the script, checks its results and exports the table used by [intogen fit](FIT.md).

**Check WARNINGS.md, cbase.stderr and simulations.tsv before interpreting results.** Supply all six matching auxiliary files, an eligible runtime and a fresh output path. **SKIP3** indicates an unavailable input, interpreter or dependency. Install missing dependencies only where permitted. **FAIL2** indicates invalid data, an execution error, timeout or inconsistent results. Investigate the diagnostic and rerun in a new directory. Neither status publishes a selection table. Do not treat untested genes as negative results.

## Run the analysis

Use a parsed IntOGen VEP table and matching plain hg38 FASTA with a recognized suffix such as .fa or .fasta. This step runs entirely in Java.

```sh
java -jar omicsmatic-0.4.1.jar intogen cbase-prepare \
  --vep parsed.tsv.gz --reference hg38.fa --out prepared
```

The [v2023 formatter](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/core/intogen_core/formatters/cbase.py) uses the exact `Consequence`, `SYMBOL`, chromosome in `Location` and fields 3–5 of `#Uploaded_variation` (REF, ALT and one-based position, five fields separated by double underscores). Unmapped effects, non-ACGT alleles and N contexts are omitted with counts. The Java reader also requires matched REF, differing ALT and one unambiguous symbol. Preserve the order of the cohort.

Use an isolated interpreter with NumPy, SciPy, statsmodels and mpmath. Pass its actual executable path. The example uses Python 3.12. For one invocation replace `--mutations prepared/cohort.tsv` with `--vep parsed.tsv.gz --reference hg38.fa`.

```sh
java -jar omicsmatic-0.4.1.jar intogen cbase-original \
  --mutations prepared/cohort.tsv --datasets /path/to/cbase \
  --python /path/to/environment/bin/python --seed 17 --out selection
```

* The plain four-column TSV requires the exact header `Gene`, `mut_eff`, `mut_nuc`, `context`. Effects are missense, nonsense, coding-synon, intron, utr-3, utr-5 or IGR. Supply uppercase alternative bases. Context is the zero-based genomic triplet code in lexicographic ACGT order. The script converts it to its internal context ordering.
* Point `--datasets` to the CBaSE folder or its parent. The [v2023 reference recipe](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/build/datasets/cbase/download.sh) uses the v1.1 auxiliary data. The required names are `quintuplets.txt`, `COSMIC_genes_v80.txt`, `Wang_cell_essential_genes.txt`, `zero_genes.txt`, `trinucleotide_occurrences_exons.txt` and `codons_by_gene.txt.gz`. Obtain authorized copies. The JAR supplies the script only. The manifest records the reference hashes.
* Set `--seed` from 0 to 4294967295. It seeds both Python and NumPy before execution. Optional `--timeout-seconds N` limits the upstream process. The default is unlimited. Preserve file order, versions and seed.

## Inspect model selection

Every imported substitution counts toward the burden, including noncoding rows. The [source thresholds](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/build/containers/cbase/cbase.py#L917-L924) select the following models.

| Imported rows | Model | Random optimizer starts |
|---|---|---:|
| Below 12,000 | 2, inverse gamma | 50 |
| 12,000 through 65,000 inclusive | 4, exponential and inverse gamma mixture | 50 |
| Above 65,000 | 6, gamma and inverse gamma mixture | 100 |

The upstream script can retry with model 1 on an exception. The adapter flags this fallback, numerical warnings, unexpected stdout and any shortfall from 100 simulated results per fitted gene. Compare `cbase-model.txt`, `param_estimates_N.txt`, `output_data_preparation.txt`, `runtime.tsv` and `simulations.tsv`. The script reports its best objective without a convergence flag. Counts are checked against the cohort and preparation file. The adapter checks probabilities and Benjamini–Hochberg adjustment within the rounding of the printed columns. It preserves upstream probability and count text.

Use `selection/cbase.tsv.gz` with `--cbase` in `intogen fit` alongside the six matching method tables and a permitted census. The [workflow](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/intogen.nf) removes only the first model line and retains the table header. Check reference eligibility and all warnings first.

## Reproduce the checks

The [comparison record](CBASE.json) identifies the pinned script, Python distributions and parameters. The source declares public domain and is stored byte-for-byte after gzip decompression in `src/main/resources/org/jlinalg/omics/intogen/cbase.py.gz`. SHA-256 is `4d7488f44390a89834187131a6d1b55a9bd9685304f8c161ef98df93bbc5a2fa`. Python 2.7 executes the original source. Python 3 compatibility mode adjusts four print statements and gzip text reading in memory. It is explicitly identified in the output. These environments differ from the [historical Debian container](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/build/containers/cbase/Singularity). The paper's exact runtime, mutation set, references and seed remain unverified.

The generated control uses 64 contexts and three alternatives each, nine modeled genes, an excluded OR gene and an excluded zero-list gene. Intronic padding exercises the two mixture branches without changing the modeled counts. The legacy and modern fits produce slightly different parameters. Both numerical environments reported an invalid value during the model 4 search. Each selected a finite fit and retained all 900 simulated rows. Retain it when assessing the comparison. These generated files are for software testing only.

Run the offline verifier from the project root with Python 3.11 or later and a new work directory. The tested modern interpreter used Python 3.12, NumPy 1.26.4, SciPy 1.14.1, statsmodels 0.14.4, pandas 2.2.3 and mpmath 1.3.0.

```sh
python -B tools/literature/intogen/verify_cbase.py --jar build/cli/omicsmatic-0.4.1.jar \
  --python /path/to/environment/bin/python --work check-cbase \
  --recorded docs/literature/intogen/CBASE.json
```

To recompute the reference with an isolated, existing Python 2.7 installation, substitute `--original-python /path/to/python2.7` for the recorded argument. The verifier extracts and hashes the bundled source and runs it separately on generated data. Python 2 is a legacy dependency for reference comparison. No scientific reference data, runtime binaries or study results are redistributed.
