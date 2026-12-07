# Native GSA-MiXeR calculations

All three commands run in Java. Each creates a new output directory containing a manifest with the input SHA-256 hashes. The original model was released as GSA-MiXeR v2.1.1 at `ab28c098d5394b1c95c0f3494915da4e825e0d3e`. [Original scientific computation](https://github.com/precimed/gsa-mixer/blob/ab28c098d5394b1c95c0f3494915da4e825e0d3e/precimed/mixer/cli.py#L1377-L1440) · [Original result formatter](https://github.com/precimed/gsa-mixer/blob/ab28c098d5394b1c95c0f3494915da4e825e0d3e/scripts/process_gsa_mixer_output.py)

## Calculate partitioned heritability from a fitted GWAS

```sh
java -jar omicsmatic.jar gsa-mixer partition \
    --full-snps full.snps.csv --baseline-snps baseline.snps.csv \
    --bim combined.bim --sets gene-sets.tsv --extend-bp 10000 \
    --exclude-ranges MHC --out partition
```

Use the original full fitting command with `--make-snps-file true` to produce the full-model SNP table. The baseline run also produces a SNP table. Both contain `chrnumvec`, `h2vec` and `mafvec`. Supply the matching six-column PLINK BIM in the original SNP order. For several chromosomes, concatenate their BIM files in the same order as the fit. The command checks row counts, chromosome and matching allele frequencies, and checks SNP identifiers when they occur in a model table. Original per-SNP exports omit identifiers, so the matching release and BIM order matter.

The set annotation uses the original tab-delimited `GO`, `GENE`, `CHR`, `FROM` and `TO` fields. The default window extends both ends of each interval by 10,000 bp and includes both endpoints. A variant contributes once to each matching set, even where two genes in it overlap. The source counts annotation rows with a gene identifier for `NGENES`. Its `base` category comprises SNPs outside every supplied interval. The output column named `snps` is the sum of heterozygosity weights, 2p(1−p). Use the same exclusions as the original fit. Accepted notation includes `MHC`, `APOE`, and comma-separated inclusive ranges such as `chr21:20-21MB,chr22:19100-19900KB`. Omitting the option uses all positions. As in v2.1.1, the exclusion masks the full-model h² and its draws. Baseline h² comes from the supplied baseline export.

For each set, Java sums full and baseline h², divides each sum by its corresponding reference-set h², then divides the full fraction by the baseline fraction to obtain fold enrichment. The reference defaults to `coding_genes`. The documented original fallback is `base` when the requested reference is absent. Float32 accumulation within each chromosome and subsequent combination across chromosomes follow the original sparse calculation.

Supply `--draws draws.tsv.gz` to calculate uncertainty. Its first column or named column `SNP` identifies each BIM entry. Each additional column holds one original posterior draw of per-SNP h². Sum each draw within the set, calculate the population standard deviation across those set totals, then normalize by the original point-estimate denominators. `partition.tsv` contains the point estimates, fractions and SE columns. A missing draw matrix leaves SEs undefined and produces a warning. The original likelihood engine computes gene-level likelihood differences and effective model degrees of freedom for its ΔAIC. Retain its `.go_test_enrich.csv` for these values. [Original likelihood and degrees-of-freedom calculation](https://github.com/precimed/gsa-mixer/blob/ab28c098d5394b1c95c0f3494915da4e825e0d3e/precimed/mixer/cli.py#L1686-L1722)

## Recreate the original three result tables

```sh
java -jar omicsmatic.jar gsa-mixer report \
    --enrichment full.go_test_enrich.csv --magma-sets results.gsa.out \
    --magma-genes results.genes.out --pruned prunedoverlap0p8.txt --out report
```

The output includes `SupplementaryTables.xlsx` and three tab-delimited sheets with the original display precision. ST5 contains GO/SynGO sets passing MAGMA P < 0.05 divided by the number of distinct tested set names, ordered by decreasing GSA-MiXeR enrichment. ST7 contains sets with positive ΔAIC and the same enrichment ordering. ST9 ranks genes with positive ΔAIC by decreasing ΔAIC. ST5 and ST7 require at least five annotated genes. The original derives ΔAIC as 2 × (log-likelihood difference − model degrees of freedom). A set’s leave-one-gene-out columns identify the gene whose removal yielded the lowest available enrichment. The gene list includes all labels from the set’s leave-one-out rows, including rows with undefined estimates.

**Pruning behavior.** The tagged formatter passes a pandas DataFrame to its membership test. This uses the file’s column names as exclusion labels. The default `--prune-mode original` reproduces that behavior and emits a warning when a pruning file is supplied. To exclude all identifiers actually listed in a one-column pruning file, use `--prune-mode listed`. A missing optional pruning list applies no exclusions. Both `h2_std/enrich_std` (archived release outputs) and `se_h2/se_enrich` (the regenerated engine outputs) are recognized.

## Audit exploratory and MAGMA selections

```sh
java -jar omicsmatic.jar gsa-mixer select --enrichment family-results.tsv --out selections
```

Use one row per trait, tested collection and set. Acceptable columns are `trait`, `collection`, `set`, `ngenes`, `enrich`, `mixer_aic`, `magma_p` and `tested_sets`. Missing AIC or P entries may be blank. Supply the original multiple-testing denominator in `tested_sets` for each trait and collection, or provide `--magma-tests N` for a common known denominator. For one complete MAGMA analysis, `--magma-sets` takes its original whitespace-delimited file, joins P by `FULL_NAME`, and counts distinct tested names. A published list of significant results cannot establish the denominator. Raw enrichment tables with `GO`, `enrich` and `loglike_aic` select canonical GO/SynGO set names by default. For custom collections, pass the exact identifiers in `--set-list SET_IDS.txt`. The long-input `set` column explicitly identifies set-level results.

| Output | Rule |
|---|---|
| `decisions.tsv` | Every included row and each assessable decision |
| `positive-aic.tsv` | ΔAIC > 0, the upstream exploratory reporting criterion |
| `exploratory.tsv` | ΔAIC > 0 and fold enrichment > 1, the P131 Methods criterion |
| `magma-prefilter.tsv` | MAGMA P < 0.05 / number of tested sets |
| `magma-enriched.tsv` | MAGMA prefilter and fold enrichment > 1 |
| `intersection.tsv` | Both the P131 exploratory and MAGMA prefilter criteria |

Each table orders results by trait, collection and decreasing enrichment. Blank decisions identify inputs unavailable for the calculation. MAGMA supplies the multiple-testing P values. GSA-MiXeR’s ΔAIC and enrichment quantify model support and effect size. [P131 Methods](https://doi.org/10.1038/s41588-026-02735-3)

**Warnings and recovery.** Exit 3 means a required input file is missing. Restore the path named in the error. Exit 2 means the command encountered an invalid option, table or inconsistent model input. For a partition error, first check matching BIM order, MAF, SNP counts and coordinate release. For selection, check the trait-specific tested set family and supply the original P values and denominator if available. Retain undefined entries and inspect the output directory’s `WARNINGS.md` before interpreting partial results. Rerun corrected inputs in a fresh output directory.
