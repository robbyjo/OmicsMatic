# Filter founder frequencies before LD pruning

Use `plink-tools --task prune` on a reviewed autosomal BED/BIM/FAM set. The native Java command needs no PLINK installation. It applies the sample and variant selections first, then the frequency filter, then forms LD windows over surviving markers in BIM order. It never modifies the genotypes. See [input requirements and pruning rules](plink-native-pruning.md).

**Choose the reference people before calculating frequencies.** Supply one FID and IID pair per line without a header in `--keep`. Only people with both recorded parent IDs equal to zero enter the calculation. Verify ancestry, relatedness, assembly, missingness and other study QC separately. With no roster the command uses every recorded founder. An optional `--extract` file takes one marker ID per line.

## Choose a frequency rule

| Option | Meaning |
|---|---|
| `--maf 0.01` | Apply PLINK's inclusive lower bound to biallelic founder hard calls. Equality normally passes. |
| `--maf-gt 0.005` | Require the integer minor allele count to be strictly greater than the exact decimal cutoff times the number of called alleles. Native only. |
| Neither | All selected autosomal markers enter the existing pruning procedure. No frequency audit is requested. |

Use at most one option. The interval for `--maf` is 0 to 0.5 inclusive, with a positive minimum for PLINK 1. The strict cutoff must be below 0.5. Each marker uses its own nonmissing founders for frequency. LD uses people called at both markers. Removing markers before pruning can change the number of markers within a count window or open a gap between physical windows.

## Run the paper settings

For [R047](https://pmc.ncbi.nlm.nih.gov/articles/PMC12443626/), supply one population at a time. The [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) gives a 1% minimum and 1,000 kb windows with r² cutoff 0.1 for REGENIE Step 1. [PLINK 2](https://www.cog-genomics.org/plink/2.0/ld#indep) uses a one-variant step here. The [software inventory](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM2_ESM.pdf) lists the March 18, 2024 build without tying the pruning command to a specific executable or traversal. Compare orders in separate directories.

```sh
java -jar omicsmatic.jar plink-tools --task prune --engine native --bfile panel --keep population.keep --maf 0.01 --window-unit kb --window-size 1000 --r2 0.1 --pair-order backward --out backward --no-log --no-config
java -jar omicsmatic.jar plink-tools --task prune --engine native --bfile panel --keep population.keep --maf 0.01 --window-unit kb --window-size 1000 --r2 0.1 --pair-order legacy --out legacy --no-log --no-config
```

For [R009](https://pmc.ncbi.nlm.nih.gov/articles/PMC12513836/), supply the recorded 50,000-person WGS draw used to build the BOLT-LMM null model. The reported command uses inclusive `--maf 0.01` while the prose says above 1%. To evaluate the wording separately, repeat with `--maf-gt 0.01` in a new directory. The Java command requires you to supply the roster to reproduce that draw.

```sh
java -jar omicsmatic.jar plink-tools --task prune --engine native --bfile subset --keep subset.keep --extract selected.txt --maf 0.01 --window-unit kb --window-size 1000 --r2 0.1 --pair-order backward --out null-model --no-log --no-config
```

For [P116](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695626/), the reported MAF is strictly above 0.5%. The window and step are **variant counts**. Use the eligible unrelated individuals and reviewed panel. Version and order require confirmation. The example assumes backward traversal. Relatedness screening, principal components and projection remain separate operations.

```sh
java -jar omicsmatic.jar plink-tools --task prune --engine native --bfile large --maf-gt 0.005 --window-unit variants --window-size 60000 --step-size 6000 --r2 0.4 --pair-order backward --out pc-markers --no-log --no-config
```

## Review the files before extracting markers

- `maf.tsv` lists each selected SNP, called founders, minor allele count, observed MAF, the floating-point frequency used by the inclusive filter and the decision. The strict test uses exact counts and leaves the floating-point filter field empty as `NA`.
- `prune.in` and `prune.out` partition only markers that passed the frequency filter. Frequency exclusions appear in neither list. Native `decisions.tsv` describes the LD stage, including constant and isolated markers.
- Read `WARNINGS.md`. **Unobserved markers have no measured frequency.** PLINK uses 0.5 for filtering when all calls are missing. Such rows keep `NA` for measured MAF and are flagged `PASS_UNOBSERVED`. An isolated unobserved row may survive native pruning. Review it before extraction. The strict rule excludes unobserved markers.
- At very rare thresholds, floating-point arithmetic can affect equality. The native inclusive path uses the [PLINK 2 reference-allele calculation and tolerance](https://github.com/chrchang/plink-ng/blob/3848a39e09dea3fa408c43b1769e5b3bdc398324/2.0/plink2_filter.cc). With 1,000 called founders and cutoff 0.0005, one A1 copy and one A2 copy can give different decisions. Check the measured count and BIM orientation.
- For original software, use `--engine plink1` or `--engine plink2` with the existing sample table, private runtime and explicit policies in `plink-tools --task prune --help`. Both pass `--maf` to PLINK and check the output against the expected post-filter set. Minimum-call and missingness rules still apply to the entire submitted set. Remaining markers require variable dosages. Check `variant-reference.tsv` and `variant-decisions.tsv` for `PREEXCLUDED_MAF`. Keep sample ledgers private.

On exit 3 restore the missing input or approved runtime. If installation is unavailable, skip original execution. On exit 2 check the options, reference roster and diagnostic files. If the filter removes all markers, verify sample selection and thresholds before retrying. Always use a fresh directory.

## What was verified

The [aggregate comparison](plink-maf-prune/RESULTS.json) uses a separate public NYGC reference panel with 4,668 markers. The panel covers selected regions on chromosomes 6, 8 and 10. **These checks do not reproduce the study cohorts.** The published study counts require the original authorized inputs, cohort definitions, QC and chromosome policies.

| Public group | Founders | Frequency exclusions | Kept backward | Kept legacy |
|---|---:|---:|---:|---:|
| AMR | 490 | 20 | 80 | 89 |
| EAS | 585 | 49 | 77 | 96 |
| EUR | 633 | 10 | 99 | 109 |

Both ordered lists were compared against direct PLINK 2 runs. The [March 2024 source](https://github.com/chrchang/plink-ng/tree/3848a39e09dea3fa408c43b1769e5b3bdc398324/2.0) was built on Linux with one job, system Zstandard and LAPACK disabled. Its default agreed with backward traversal in all three groups. Additional checks used a simulated 50,000-founder selection, 62,025 simulated markers spanning the P116 window, exact thresholds and missing values. The original adapters were checked on the [committed PLINK control](../../src/test/resources/org/jlinalg/genetics/plink-pruning/).

To repeat the comparison, restore the [verified public panel](meta-ld/REFERENCES.json) into `data`. Keep `panel.bed`, `panel.bim`, `panel.fam` and `groups.tsv` together. Use Python 3.11 or later, both original executables and the verified private PLINK installation. Run from the repository root. The verifier checks hashes and decodes the selected founder calls independently. It uses an independently computed marker list to test the strict threshold.

```sh
python tools/literature/plink_maf_prune/verify.py --jar omicsmatic.jar --source data --plink1 /path/to/plink --plink2 /path/to/plink2 --home /path/to/verified-home --out comparison
```
