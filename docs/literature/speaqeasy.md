# SPEAQeasy sample concordance

The [R015 schizophrenia TWAS](https://pmc.ncbi.nlm.nih.gov/articles/PMC13364706/) checked LIBD RNA and genotype concordance using the [SPEAQeasy sample-swap example](https://research.libd.org/SPEAQeasy-example/swap_speaqeasy.html). This Java command implements the three genotype correlation screens in the [pinned R source](https://github.com/LieberInstitute/SPEAQeasy-example/blob/3ac28e5285b528e2b5f7ca376bad15b9bd88c84c/swap_speaqeasy.Rmd). It consumes existing genotype calls. It does not run alignment, variant calling, imputation, phenotype editing or TWAS.

**Review flags and the number of paired markers before making any identity decision.** A correlation alone cannot resolve a swap. Keep genotype files, sample maps and results in an approved private location. The command never relabels samples.

## Run

```text
java -jar omicsmatic-<version>.jar speaqeasy concordance --rna rna.vcf.gz --dna dna.vcf.gz --samples samples.tsv --out concordance
```

Supply two curated human genotype panels in VCF or gzipped VCF, with the same genome build and allele orientation. Limit inputs to the fingerprint markers of interest. The command holds both panels in memory and writes every ordered sample pair. GT must be the first FORMAT field. Filtering, when required, precedes this command.

Supply a tab-separated sample map. Each assay and sample combination must occur once, with a known donor. Include exactly the samples in both files. Multiple samples can share a donor.

```text
assay	sample	donor
RNA	library_01_run1	person1
RNA	library_02_run1	person2
DNA	arrayA	person1
DNA	arrayB	person2
```

* The default `--rna-ids exact` uses the complete VCF sample name. The vignette uses the first two underscore-delimited fields of each RNA name. Choose `--rna-ids example` to apply that convention, using e.g. `library_01` in the map. Collisions are rejected.
* RNA calls `0/0`, `0/1` and `1/1` map to 0, 1 and 2. DNA calls `0|0`, either phased heterozygote and `1|1` map to 0, 1 and 2. Missing calls are excluded by pair. The vignette's conversion is phase- and order-sensitive. Other genotype encodings, including RNA `1/0` and calls carrying allele index 2, are treated as missing and counted in a warning. Check call conventions before interpreting the result.
* Each marker must have a unique VCF ID. If the ID is a dot, the command constructs `chrom:pos_ref/alt`. A shared key must have identical chromosome, position, REF and ALT. No allele flips or strand conversions occur.
* The vignette intersects marker names independently and assumes the same order in both panels. By default `--align ordered` rejects a difference in shared order. After checking IDs and alleles, choose `--align by-id` to reorder explicitly for the cross-assay comparison.

## Interpret the outputs

`correlations.tsv` contains DNA by DNA and RNA by RNA comparisons over each full panel, then DNA by RNA comparisons over shared markers. Each matrix is written in column-major order. Both orientations and the diagonal are kept within assay. With unequal sample counts the cross-assay matrix uses each axis's own length, extending the vignette's equal-size example.

For each pair, `markers` counts input markers and `paired` counts sites called in both samples. The executable vignette uses the default **Pearson** correlation on pairwise-complete dosages. The Java output gives both the full correlation and the three-significant-digit value used for alerting.

| Decision | Meaning |
| --- | --- |
| failed_match | Same recorded donor and rounded correlation below 0.8 |
| unexpected_match | Different recorded donors and rounded correlation above 0.8 |
| boundary | Rounded correlation exactly 0.8, neither strict comparison applies |
| undefined | Fewer than two paired calls or zero variance, retained as NA |
| not_flagged | Other finite comparison |

`flags.tsv` includes the first two categories. Inspect `correlations.tsv` for boundary cases and undefined values even when the flags table is empty. Two informative sites can yield perfect correlation by construction. The thresholds come from the example, and R015 does not specify an independent minimum paired-site requirement.

**Check WARNINGS.md and analysis-status.json.** SKIP3 means a required file is absent. Restore the indicated file or skip the analysis. FAIL2 means correct the reported input or execution problem, including duplicate IDs, mismatched alleles or unsorted shared keys, then retry in a fresh directory.

## Verification

Run [verify.py](speaqeasy/verify.py) using Python 3.11+ with `--jar FILE --java EXE --rscript EXE --source DIR --work NEW --receipt NEW.json`. Save the [original vignette](https://raw.githubusercontent.com/LieberInstitute/SPEAQeasy-example/3ac28e5285b528e2b5f7ca376bad15b9bd88c84c/swap_speaqeasy.Rmd) under DIR as `swap_speaqeasy.Rmd`. The verifier checks its SHA-256 and runs the selected numerical R chunks. Local helpers supply synthetic GT matrices in place of file import, sample-name splitting for the fixture and display stubs. R is only needed for verification.

The comparison uses 42 synthetic samples per assay and 656 shared markers. All 5,292 correlation entries agreed within 10⁻¹², including the positions of 249 undefined values. Seven R values with magnitude below 10⁻¹⁵ were exactly zero in Java owing to cancellation in the integer cross products. The receipt records this difference. All 18 alerts agreed, including their order. The verifier also checks the reordered panel and skip and failure exits. These checks do not establish concordance for the restricted LIBD samples.
