# MR-link-2 for one cis region

`mr-link-2 fit` runs the unmodified [MR-link-2 v1.0.0 standalone program](https://github.com/adriaan-vd-graaf/mrlink2/blob/d3cd39da7be54fe660cf975d5927ada991640a2e/mr_link_2_standalone.py)
on two regional summary tables and a PLINK 1 linkage disequilibrium (LD)
reference. The Java adapter checks the inputs, prepares the tables, invokes
Python and validates the likelihood fit.

[Study R042](https://pmc.ncbi.nlm.nih.gov/articles/PMC13391353/) used MR-link-2
and MR-PCA as sensitivity analyses for cis Mendelian randomization. This command
implements the MR-link-2 sensitivity step for a lead selected by the analyst.
It requires exposure P < 5 × 10⁻⁸ at the lead, uses a ±250 kb window, keeps
complete markers with reference minor allele frequency (MAF) > 0.005 and
requests 99% LD variance. The authors used UK10K. Use a lawfully available
panel that matches the study population, strand and genome build. The report
does not establish the exact upstream commit they ran.

**Scope.** The command takes one prespecified region. It skips upstream
genome-wide discovery and PLINK clumping, so a PLINK executable is unnecessary.
It respects the supplied lead and does not check that this is the strongest signal.
The 5 × 10⁻⁸ cutoff applies to lead selection only. The full regional summary
statistics enter the likelihood. The pinned program separately uses 5 × 10⁻⁶
for initial variance guesses. The study's primary cis analysis, MR-PCA and
multiple-testing correction are separate procedures.

## Prepare the runtime

Install the tested dependencies in a private Python 3.12 environment. Keep
the script unmodified. These example commands use a POSIX shell.

```sh
python3.12 -m venv .mr-link-2
.mr-link-2/bin/python -m pip install numpy==1.26.4 scipy==1.14.1 pandas==2.2.3 \
  duckdb==1.2.2 pyarrow==19.0.1 bitarray==3.1.1
curl -fL https://raw.githubusercontent.com/adriaan-vd-graaf/mrlink2/d3cd39da7be54fe660cf975d5927ada991640a2e/mr_link_2_standalone.py \
  -o .mr-link-2/mr_link_2_standalone.py
sha256sum .mr-link-2/mr_link_2_standalone.py
```

Expected SHA-256 is
`afa079939f3fddd578e18dcfd418ba5f174ce71433917f8c127541f84e04e638`.
The adapter checks the bytes before launch. Use the interpreter from that
environment. Python isolated mode ignores the user site and `PYTHONPATH`.

## Prepare input and run

Use tab-separated text (optionally `.gz`) with headers. Both tables need
the following fields, in any order.

| Field | Meaning |
| --- | --- |
| `rsid` | Unique rsID, for example `rs10032` |
| `chromosome`, `base_pair_location` | Integer autosome and unique 1-based position in the requested window |
| `effect_allele`, `other_allele` | Distinct uppercase A, C, G or T. Remove A/T and C/G pairs |
| `beta`, `standard_error` | Signed effect relative to the effect allele and positive SE |
| `p_value`, `n` | Probability in [0,1] and integer sample count ≥ 2 |

First align both tables to one build and intersect the rsIDs. Include the lead
and at most 5,250 rows per table. Within each trait all sample sizes must be
at least 95% of its regional maximum. Restrict to common passing markers
before running. Avoid windows overlapping chromosome 6 positions 25–37 Mb.

Provide an ordered PLINK prefix with a SNP-major BED, numeric chromosomes
in a six-column BIM, and unique family and sample pairs in a six-column FAM.
Supply the prefix without the `.bed` extension. Identifiers, positions and
allele pairs must agree for all summary variants. The adapter records
allele swaps against BIM A1, leaving sign changes and z-score normalization
to upstream. It does not infer strand complements or perform coordinate conversion.

```sh
java -jar omicsmatic.jar mr-link-2 fit \
  --exposure exposure.tsv --outcome outcome.tsv --reference-bed ref \
  --chromosome 1 --center 1000000 --python .mr-link-2/bin/python \
  --script .mr-link-2/mr_link_2_standalone.py --out mr-fit --timeout 900
```

## Interpret the result

- **Exit 0** produces one validated `results.tsv` row. The upstream
  `alpha`, `se(alpha)` and `p(alpha)` describe the MR estimate, with
  `sigma_x` and `sigma_y` reporting the upstream variance estimates.
  See the [method paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12229666/)
  for assumptions and interpretation. A fitted association alone cannot establish causality.
- **Warnings on success** report how many markers passed. Review
  `panel.tsv` for missingness, MAF and swaps. The `passes_before_ld` flag
  precedes pruning at absolute correlation ≥ 0.99. Upstream reports a final
  count and does not identify the retained subset in its result. A lead
  passing initial checks may be pruned. Inspect `upstream.log` for model
  diagnostics and `manifest.yaml` for input hashes, options and counts.
  `x.tsv` and `y.tsv` are the actual staged inputs.
- **SKIP3** means a prerequisite is missing. Restore the indicated file or
  install the dependencies above in the selected Python environment.
- **FAIL2** means the data, source version, upstream execution or result failed
  checks. Read `WARNINGS.md` and `analysis-status.json` when present.
  Check alleles, build, LD and sample size. For a timeout, increase
  `--timeout` in seconds. Upstream can exit zero without a usable fit.
  Missing results, nonfinite estimates and failed optimizer flags are errors.
  After a skip or failure, retry with a new output directory. Neither path
  publishes an estimate.

## Reproduce the comparison

```sh
.mr-link-2/bin/python docs/literature/mr-link-2/check.py omicsmatic.jar \
  .mr-link-2/mr_link_2_standalone.py new-check-directory
```

The [test](literature/mr-link-2/check.py) generates 400 simulated reference
samples and 64 autosomal markers. Missing calls, a fixed allele and a redundant
marker leave 61 for inference. It compares every output field except elapsed
time against direct Python execution, verifies invariance to reversal of
the outcome allele and beta, and tests a missing runtime and an allele
mismatch. The Linux pilot returned alpha 0.3310524091 and SE 0.0899459403.
These values are synthetic. The comparison uses no study participants,
UK10K data or original R042 trait combinations.
