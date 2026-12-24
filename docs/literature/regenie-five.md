# Use fixed five-predictor masks in REGENIE burden tests

Use the same reviewed directory for [quantitative variance and joint tests](regenie-five-joint.md). Specify the variance bin separately from the burden bins.

**Check the stratum, assembly and BIM allele order first.** A mistake here changes the alleles under test. The native quantitative and binary burden methods can read a completed [five-vote analysis](missense-five.md) directly. This preserves the original strict or inclusive frequency thresholds and the original singleton decisions when the samples with complete phenotypes differ from the annotation stratum.

## Prepare and test

Start with reviewed autosomal coding annotations. The example assumes GRCh38 and uses the last BIM allele as reference. Match the input allele frequency and alternate count to the intended stratum. Use a separate new output directory for each command.

```sh
java -jar omicsmatic.jar missense-votes five --input calls.tsv --build GRCh38 --profile p152-methods --calls dbnsfp --polyphen d --out votes
java -jar omicsmatic.jar regenie-tools --method burden-java --five-votes votes --genome-build b38 --genotypes cohort --phenotypes traits.txt --phenotype-columns Y --loco quantitative.loco --allele-order last --mask-rule max --min-mac 5 --out quantitative
java -jar omicsmatic.jar regenie-tools --method bt-burden-java --five-votes votes --five-masks plof,five,plof_five --five-bins LE_0.01,SINGLETON --genome-build b38 --genotypes cohort --phenotypes binary.txt --phenotype-columns Y --binary-coding 0/1 --loco binary.loco --allele-order last --mask-rule max --min-mac 5 --out binary
```

Supply the appropriate JAR path, PLINK BED/BIM/FAM prefix, covariates and matched leave-one-chromosome-out (LOCO) predictions for the chosen trait. Use logit offsets for a binary phenotype. The examples illustrate the interface. The MAC threshold of 5 and the D-only PolyPhen rule are choices to review. The [quantitative](regenie-burden.md) and [binary](regenie-bt-burden.md) guides also cover sealed models, corrections, genetic coding and dosage collapse. The original REGENIE executable is needed only to repeat the upstream comparison below.

| Option | What to supply |
|---|---|
| `--five-votes` | The complete output directory of `missense-votes five`. Keep its manifest, status, warnings and three tables together. |
| `--genome-build` | `b37` for GRCh37 or `b38` for GRCh38. The BIM itself has no assembly tag. |
| `--allele-order` | `last` counts BIM column 5 as ALT and uses column 6 as REF. `first` reverses those roles. |
| `--five-masks` | Optional comma-separated subset of `plof,five,any,all,plof_five,plof_any,plof_all`. Defaults to all seven. |
| `--five-bins` | Optional exact names from the source `counts.tsv`, such as `LT_0.01`, `LE_0.005` or `SINGLETON`. Defaults to all bins in that profile. |
| `--mask-rule` | Use `max` for the checked comparison. The usual burden coding rules apply to `sum` and `comphet`. |

Keep `--annotations`, `--set-list`, `--masks`, `--aaf-bins` and `--site-maf-lt` out of this mode. The selected membership is fixed. Use the standard burden interface when analysis-sample frequencies should determine membership. The two modes can differ, especially for alternate counts of one. See the [upstream frequency options](https://rgcgithub.github.io/regenie/options/#aaf-cutoffs).

## Review what entered each test

1. The importer checks hashes and replays all vote bounds, classes, frequency comparisons, seven membership columns and per-gene totals. It requires a successful voting run. Its checks cannot establish the accuracy of upstream predictions or the declared build.
2. Only selected, positive memberships require genotypes. Each selected allele must resolve to exactly one BIM row by autosome, one-based position, REF and ALT. Split multiallelic sites and normalize genomic alleles beforehand. The join never flips, complements or combines different ALT alleles. A single BIM ID can contribute to different genes.
3. Inspect `five-join.tsv` for source and BIM lines, gene, transcript, alleles, variant ID, class and number of requested memberships. The reported set position is the lowest genomic position selected for the gene. Review `sites.tsv` for complete-sample allele counts and frequencies. All-missing or monomorphic sites do not contribute. The source frequency and counts remain in the voting directory.
4. Inspect `membership.tsv` for the actual contributors with origin `fixed`. A test ID such as `G1.plof_five.LE_0.005` identifies the gene, group and source bin. Read `excluded.tsv` for failed or empty masks and `results.tsv` for testable scores. The gene universe consists of genes with at least one selected positive membership. Review the multiple-testing family separately.

**Exit 3 means the analysis was skipped.** Restore missing local files or rerun a skipped vote analysis. **Exit 2 means the run failed.** Check WARNINGS.md. Resolve the reported ambiguous allele, input conflict or unresolved membership before running again in a new directory. If only a prespecified, resolved subset is needed, request those masks and bins explicitly. An unknown outside the requested groups cannot change their membership. No association tables are published on either failure.

## What was verified

The [comparison results](regenie-five/RESULTS.json) cover P127 REGENIE and meta-analysis bins, P152 Methods and Results bins, both allele orders and quantitative and binary outcomes. The comparator uses 500 simulated samples. It independently builds a separate variant set for each intended gene, mask and bin, then runs [REGENIE 4.1.3](https://github.com/rgcgithub/regenie/tree/v4.1.3) with maximum dosage and an upper AAF bound of 1. It compares the upstream `.all` results with the fixed Java masks. It checks the upstream SNP lists and verifies exported BED dosages against independently calculated per-sample maxima. It also checks the effect allele frequency from those dosages against Java.

Across eight comparisons, 523 scores matched within the upstream printing tolerance, 1,112 variant memberships agreed in order, and 261,500 upstream dosages matched exactly. The comparator separately checks the identities and dosages of 28 extra observed-singleton masks. These additional outputs reflect the simulated analysis sample. The fixed mode uses the supplied stratum's singletons.

No study genotypes were used. The comparison used autosomal BED hard calls, additive maximum dosage, no covariates and zero offsets. It does not verify the original historical software versions, the entire [P127 REMETA workflow](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695653/) or the [P152 joint gene tests](https://github.com/rgcgithub/ukb_genetic_association_yield/tree/v1.0). Read the [profile discrepancies](missense-five.md) before interpreting either study.

Run the offline comparison with Python 3.11 or later, Java 17 or later and a working REGENIE 4.1.3 installation. Supply an unused output path. The comparison preserves its simulated inputs, outputs and diagnostic logs there for review.

```sh
python -B tools/literature/regenie_five/verify.py --jar omicsmatic.jar --regenie /path/to/regenie --out check
```
