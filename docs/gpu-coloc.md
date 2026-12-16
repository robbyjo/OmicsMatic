# Colocalization of two sets of signals

Use `gpu-coloc` on one genomic region prepared on a common build. The name identifies the [reference method](https://github.com/mjesse-github/gpu-coloc/tree/8d23d6aed05de7596ae992ceb0be8b7682f95665). Java runs on the CPU and requires no GPU or Python runtime.

## Compare an eQTL with a quantitative trait

Supply one record per signal and variant. Save these tab-separated tables as `eqtl.tsv` and `trait.tsv`.

```text
signal	variant	lbf
expression1	chr1_100_A_C	14
expression1	chr1_150_C_T	3
```

```text
signal	variant	beta	se
trait1	chr1_100_A_C	0.35	0.05
trait1	chr1_150_C_T	0.02	0.05
```

```sh
java -jar omicsmatic-0.4.1.jar gpu-coloc --left eqtl.tsv --right trait.tsv --right-type quant --right-sdy 1 --out comparison
```

* Supply **natural log Bayes factors** with `lbf`, the default for each side. P values and posterior inclusion probabilities cannot be used as log BFs.
* Choose `--left-type` and `--right-type` independently. For `quant`, give effects and positive standard errors in the same units. The prior effect SD is 0.15 times the phenotype SD, which defaults to one. For `cc`, give log odds ratios and their standard errors. The prior effect SD is 0.2.
* Use exact build-, position- and allele-specific variant labels. Omit absent cells, padding and null columns. Assign distinct signal names across the two datasets. Prepare the loci and fine-mapped signals first. The command does not lift coordinates, estimate LD, fit SuSiE or schedule chromosome-wide batches.

## Interpret the results

`pairs.tsv` records pairs in input order. The overlap columns measure the fraction of each signal's Bayes factor mass carried by variants present in both signals. Both fractions must reach `--overlap` (default 0.5). Pairs sharing no variants or using identical signal names are excluded. Lead variants maximize the log BF, breaking ties by input order. Each side forms one block. The calculation uses the intersection of the two blocks' variant columns, with absent cells contributing zero mass. Changing block membership can affect H1–H3.

| Posterior | Hypothesis |
| --- | --- |
| H0 | Neither trait is associated |
| H1 and H2 | Only the first or only the second trait is associated, respectively |
| H3 | The traits have distinct causal variants |
| H4 | The traits share a causal variant |

`results.tsv` contains only retained pairs. Default priors are 0.0001 for each trait and 0.000005 for a shared association. The [metabolic study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13391353/) used **PP.H4 > 0.9**. Its separate credible-set CLPP threshold of 0.04 applies to a different calculation. For the upstream example's inclusive threshold and shared prior use `--h4-rule ge --h4 0.8 --p12 1e-6`.

Java accumulates both orders of distinct variant pairs in log space. The upstream float32 subtraction can yield undefined values when one signal dominates. Java can return a finite result in those cases. A single shared variant gives little evidence for distinguishing hypotheses. Inspect coverage and prior sensitivity. Colocalization alone cannot establish causality.

**SKIP3** means a file is missing. Restore the inputs. **FAIL2** means the data or settings need correction. Check duplicate variant keys, finite values, positive standard errors and valid thresholds. Read `WARNINGS.md` when written and retry in a fresh directory. For an empty result check `pairs.tsv` for coverage, self-pairs and threshold exclusions.

## Reproduce the comparison

The [pinned files](../tools/literature/cis_associations/gpu-coloc.json) come from the authors' chromosome X HDL and eQTL example. Use a trusted checkout at that commit with Python 3.13, PyTorch 2.6.0 CPU, NumPy 2.2.3, pandas 2.2.3, pyarrow 19.0.0 and tqdm 4.67.1.

```sh
python -B tools/literature/cis_associations/verify_gpu_coloc.py /path/to/gpu-coloc build/cli/omicsmatic-0.4.1.jar
```

The verifier runs the authors' signal preparation scripts, overlap filter and posterior calculation. It passes original GWAS effects and standard errors to Java. The scripts issue a pandas slice-assignment warning during GWAS preparation. The [comparison](literature/cis-associations/gpu-coloc-comparison.json) checks the resulting signal pairs and probabilities. The full biobank screen and GPU performance remain untested.
