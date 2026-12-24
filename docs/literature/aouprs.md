# Calculate raw polygenic scores with AoUPRS conventions

`prs-validation aouprs` reads a local VCF and prepared GRCh38 weights. It calculates one score or all six [P191](prs-calibration/P191.md) scores in one pass. The Java scorer implements the [AoUPRS 0.2.6](https://pypi.org/project/AoUPRS/0.2.6/) single-shot calculation for diploid calls. The paper did not specify its AoUPRS version. Production scoring requires no Python, Hail, Spark or cloud login.

**Check the input representation first.** Using the wrong mode changes how missing calls and multiple alternate alleles contribute. Select unrelated participants and apply QC before export. Every matched VCF record contributes regardless of FILTER. Keep identifiers and output files private. The scores are weighted sums, not absolute risks.

## Try the workflow

Build the CLI with `gradlew.bat executableJar` on Windows or `./gradlew executableJar` on Linux. From the repository root, use fresh folders. Only the example generator needs Python.

```sh
python tools/literature/aouprs/fixture.py example-aou
java -jar build/cli/omicsmatic-0.4.1.jar prs-validation aouprs --vcf example-aou/calls.vcf --mode mt --assembly GRCh38 --weights example-aou/asthma_weights.csv --trait asthma --out one-raw --no-log --no-config
java -jar build/cli/omicsmatic-0.4.1.jar prs-validation aouprs --vcf example-aou/calls.vcf --mode mt --assembly GRCh38 --weights-dir example-aou --out six-raw --no-log --no-config
```

**Inspect `six-raw/WARNINGS.md`, `coverage.tsv` and `loci.tsv` before calibration.** This example intentionally includes mismatched and multiallelic sites, one absent locus and a position with two genotype rows. Check the allele and variant counts for real data. Resolve questionable calls and regenerate the scores before proceeding.

```sh
java -jar build/cli/omicsmatic-0.4.1.jar prs-validation calibrate --input example-aou/roster.tsv --score-dir six-raw --out calibrated-aou --no-log --no-config
```

That last command runs [PC-dependent calibration and decile summaries](prs-calibration.md). It takes the exported sums directly. Check the sample inclusion rules and the source of the fifteen PCs separately.

## Choose the correct mode

Use `--assembly GRCh38` and one explicit `--mode`. The VCF may be plain, gzip or BGZF. Use one-based positions with chr1 through chr22, chrX, chrY or chrM, and unique nonmissing sample keys. The scorer accepts phased and unphased diploid hard calls. Split missing calls, haploid calls and out-of-range indices at weighted loci fail. Verify the actual build. An assembly label alone cannot verify the coordinates.

| Mode | Calls in the VCF | Missing call with a matched effect allele | Multiallelic dosage |
| --- | --- | --- | --- |
| `mt` | Dense MatrixTable GT export | Omit the contribution and count | GT category |
| `vds-gt` | VDS variant rows with GT | Assume homozygous reference and count | GT category |
| `vds-local` | VDS variant rows with LGT and LA, or GT already projected to the global allele order | Assume homozygous reference and count | Exact copies of the effect allele |

For the sparse modes use only the Hail `variant_data` rows with absent entries represented as missing calls. No reference block lookup occurs. A missing call caused by sequencing failure can be mistaken for homozygous reference. Avoid densifying the data or adding reference-only loci. Java reads the exported rows, not Hail directories.

- For `LGT:LA`, map the two local indices through the sample's comma-separated list of global allele indices. LA must start at zero. With alleles A,C,G and LA 0,2, a local 1/1 represents G/G. If using projected GT, supply it without LGT.
- With the GT category rule, any heterozygote receives one copy if the effect occurs among the row alleles. Homozygous alternate receives two when the effect occurs anywhere in ALT. At A,C,G with effect C, GT 2/2 therefore gets two copies in both GT modes and zero in local mode. `category_differences` reports the number of differences from exact allele counting.
- Join by contig and position. There is no strand flip, normalization, ID match or second-allele filter. An absent effect allele contributes a defined zero. Likewise, zero weights still count. Multiple genotype rows at a single position reuse the weight. Review every repeated or unmatched position.

## Prepare the weights

Use a comma-separated table with a header. Required columns are `variant_id,weight,contig,position,effect_allele,noneffect_allele`. Supply a finite effect weight and two distinct alleles, exactly as oriented on the target assembly. Extra columns are ignored. A trait may have only one weight at any position because the upstream annotation key is the locus. The same position may appear in multiple traits.

For six scores use `--weights-dir` with `<trait>_weights.csv` for asthma, ckd, coronary_heart_disease, hypercholesterolemia, breast_cancer and prostate_cancer. The VCF is streamed and all weights are indexed in memory. For large inputs use a larger Java heap or score traits separately. Preserve the same cohort and variant filters.

**Do not directly load the eMERGE text files as prepared weights.** [Biji et al.](https://doi.org/10.1016/j.ajhg.2026.05.014) used Hail 0.2.130 to convert coordinates from GRCh37. The source files have repeated column names. At the [reviewed revision](https://github.com/broadinstitute/eMERGE-implemented-PRS-models-Lennon-et-al/tree/1bb585bee233dff0382d1ff33475937db20285a6/prs_files), the two columns named A1 differ on 5,376 of 9,009 hypercholesterolemia rows. Confirm the allele associated with the published coefficient. Neither the identifier nor the repeated header resolves it. The breast and prostate tables also include 48 and 22 non-single-base pairs respectively. Check mapping, strand, target alleles, unmapped variants and any collisions after lift-over. The scorer applies only additive weights. It performs no APOL1 adjustment or other downstream risk modification.

## Results and limits

- `<trait>_scores.csv` preserves sample keys and writes `s,sum_weights,N_variants`. The sums use the Hail CSV convention of five significant digits. `full-precision.tsv` preserves each Java double before export rounding. The count measures defined weighted entries, including defined zeros. A zero with count zero needs review.
- `coverage.tsv` distinguishes weight loci, joined records, missing calls, allele mismatches and genotype category differences. Match `weight_record` in `loci.tsv` to its one-based CSV data row. The manifest records SHA-256 digests.
- Exit 3 means a prerequisite file is missing. Restore it and retry. Exit 2 indicates an input, option or numerical error. Resolve duplicate weight positions, assembly conflicts, invalid calls or lack of overlap before retrying in a fresh directory. Failed analyses publish no score tables.
- This implementation does not reproduce upstream chunk partitioning, checkpoint reuse, cloud storage or pandas chunk merges. Multiple partitions may change floating-point summation order. No All of Us participant data were used.

## Reproduce the comparison

[Checks and source digests](aouprs/RESULTS.json) cover 512 simulated participants, six traits and three representations. The harness compares full-precision scores, exported numbers and counts, matched rows and the five downstream calibration tables. A second local-mode run checks LGT with LA against global GT.

Run the reference in a private Linux environment with Python 3.12, Java 11 and local Spark. It creates test data, Hail tables, logs and score CSVs. Choose new paths on local disk. The two verification scripts require no study credentials.

```sh
python -m pip install AoUPRS==0.2.6 hail==0.2.139 pyspark==3.5.3 pandas==2.2.3 numpy==2.2.6
python tools/literature/aouprs/reference.py upstream
python tools/literature/aouprs/verify.py --reference upstream --jar build/cli/omicsmatic-0.4.1.jar --out check-aou
```

To repeat the separate public header and allele audit, run `python tools/literature/aouprs/weight_audit.py weight-audit.json`. It reads the six pinned files in memory and saves counts and hashes. It does not choose effect alleles.
