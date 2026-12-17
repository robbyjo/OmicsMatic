# Mutation Significance Cutoff for R030

[Hemerich et al. (2024)](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179420/)
prioritized genes using FUMA variants, CADD 1.3 and the HGMD 95% MSC
setting. This Java command applies that rule to **already annotated human
coding variants**. [Itan et al., Fig. 1C](https://pmc.ncbi.nlm.nih.gov/articles/PMC4980758/)
include equality in the passing group. A gene qualifies when any of its
supplied variants reaches its gene-specific threshold.

This is one gene prioritization criterion for research. It does not establish
clinical significance or reproduce the paper's full multi-method ranking.

## Run

Replace `omicsmatic.jar` with your packaged JAR and use a new output directory.

```sh
java -jar omicsmatic.jar mutation-cutoff apply --variants coding.tsv --thresholds cutoffs.tsv --out result
```

Supply UTF-8 tab-separated tables. All names and symbols are case sensitive.

* `coding.tsv` needs `gene`, `chrom`, `pos`, `ref`, `alt` and `cadd_phred`.
  Use one normalized biallelic GRCh37 variant per gene per row. Coordinates
  are one-based. Chromosomes 1 through 22, X and Y accept an optional
  `chr` prefix. Use distinct uppercase A/C/G/T alleles with VCF padding for
  indels. Supply a nonnegative CADD 1.3 PHRED score or `NA` or `.` for an
  unavailable measurement. Check the reference alleles, genomic bounds,
  coding annotations, version and score scale before running. The command
  strips the chromosome prefix and preserves the supplied position and alleles.
  A variant may appear for multiple genes. Repeated entries for the same
  gene and variant are rejected.
* `cutoffs.tsv` needs one row per gene with columns `gene` and `msc`.
  Use the final PHRED-scale threshold. An optional `evidence` column
  identifies the reference source. Alternatively export sheet `Supp2` from
  the authors' [Supplementary Table 2](https://static-content.springer.com/esm/art%3A10.1038%2Fnmeth.3739/MediaObjects/41592_2016_BFnmeth3739_MOESM292_ESM.xlsx)
  to TSV with its original ten columns in order and full numeric precision.
  The command uses `Gene`, `MSC` and `Evidence`. The final MSC may differ
  from `95CI_lower` for genes with population-based estimates.
* In either table the optional fields `assembly`, `cadd_version`,
  `database` and `ci` must match `GRCh37` (or `hg19`), `1.3`, `HGMD`
  and `95`, respectively. Without these fields the command relies on your
  choice of input data. CADD 1.7 and HGMD 99% tables answer different questions.

The [original methods](https://static-content.springer.com/esm/art%3A10.1038%2Fnmeth.3739/MediaObjects/41592_2016_BFnmeth3739_MOESM290_ESM.pdf)
describe intervals on raw scores, conversion to PHRED and a separate
calibration using population data for genes with too few reference mutations.
The command requires the resulting cutoffs. It does not train them on the
variants under study, run FUMA, annotate variants, query HGMD or compute
CADD. No licensed reference data ship with the command.

## Check the outputs

* `variants.tsv` preserves input order. Exact decimal comparisons give
  `meets_cutoff` for scores at or above MSC and `below_cutoff` otherwise.
  Check `missing_score`, `missing_threshold` and `missing_both` rows for
  missing measurements and exact gene-symbol mismatches.
* `genes.tsv` reports total, assessed, unassessed and passing variant
  counts in first-seen gene order. Any passing variant yields `prioritized`.
  Without a pass, missing information yields `unresolved`. Only fully
  assessed genes with no passes are `below_cutoff`.
* **Review warnings before interpreting results.** Missing measurements
  or genes trigger warnings, including an explicit warning if no comparison
  was possible. Restore matching scores or check symbols and reference
  coverage. The analysis never supplies a fixed fallback threshold.
* **SKIP3** means a file was unavailable. Restore the named input.
  **FAIL2** indicates an invalid setting or input. Check the reported
  field, coordinate, profile and duplicates. Read the terminal diagnostic,
  `analysis-status.json` and any `WARNINGS.md`. Failed and skipped runs
  publish no result tables. Retry in a fresh directory.

## Verify the published rule

The Python verifier checks the original method documents against the
SHA-256 values in [verify.py](mutation-cutoff/verify.py). Place the
[method article](https://pmc-oa-opendata.s3.amazonaws.com/PMC4980758.1/PMC4980758.1.xml)
in `sources/msc-aws.xml`, the linked original methods PDF in
`sources/method.pdf` and the [R030 article](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11179420/fullTextXML)
in `sources/r030.xml`. Use new work and receipt paths.

```sh
python docs/literature/mutation-cutoff/verify.py --source sources --java java --jar omicsmatic.jar --work check-msc --receipt check-msc.json
```

The comparison uses exact rational arithmetic on 144 synthetic variant
rows in 50 genes, both threshold formats, missing inputs and a duplicate
threshold. The verifier records source, executable and output hashes.
Validation covers the published comparison rule and the documented
missing-data policy. The authors' server and study cohort were not run.
