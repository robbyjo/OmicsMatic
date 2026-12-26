# Merge two PLINK BED panels or compare overlapping calls

Use `plink-tools --task merge` with two SNP-major BED/BIM/FAM trios. The Java implementation needs no PLINK installation. Keep input and output files private.

**Check assembly, strand and sample identity first.** Both panels must be on the same declared assembly. The program can check coordinates for matching IDs. It cannot establish which assembly or strand the data actually use. Resolve ambiguous A/T and C/G sites externally before combining panels of uncertain orientation. Distinct people who share both identifiers will be treated as one person.

## Review disagreements before merging

Use new output directories. Supply prefixes without file extensions.

```sh
java -jar omicsmatic.jar plink-tools --task merge --bfile study --bmerge reference --genome-build GRCh38 --merge-mode 7 --out discordance --no-log --no-config
java -jar omicsmatic.jar plink-tools --task merge --bfile study --bmerge reference --genome-build GRCh38 --merge-mode 1 --markers shared --out combined --no-log --no-config
```

Check `merge.tsv` for the number of people, sites and nonmissing calls shared by the two inputs. An empty `differences.tsv` with no comparable genotypes says nothing about agreement. Modes 6 and 7 list each mismatch by SNP, FID and IID, with the incoming call in NEW and the first call in OLD. Missing genotypes are `0/0`. Calls use the first panel's allele order.

**Upstream discrepancy.** In synthetic tests with PLINK 1.9.0 and 1.9.2 on Windows, three of four original `--indiv-sort 0` comparison reports assigned some calls to different sample IDs from the known input. Both `--indiv-sort ascii` and `--indiv-sort natural` agreed with the independent input check. Cross-check by SNP, FID and IID. Inspect [the recorded exceptions](plink-merge/VALIDATION.json) before trusting labels in these reports. This observation was confined to report modes on the tested builds. All 15 merged panels per build agreed.

| Mode | Treatment when both panels contain the marker and person |
| --- | --- |
| 1, default | Use the available call if the other is missing. Two different observed calls become missing. |
| 2 | Fill missing calls in the first panel from the second. |
| 3 | Use the second call if observed, otherwise retain the first. |
| 4 | Keep the first call, including missing. |
| 5 | Keep the second call, including missing. |
| 6 | Report every unequal pair, including a missing call on one side. |
| 7 | Report only disagreements between observed calls. |

## Inspect the result

* Modes 1–5 write `merged.bed`, `merged.bim` and `merged.fam`. Use `--bfile combined/merged` downstream. A person or site present in only one panel keeps its existing calls in every write mode. Cells absent from both inputs are missing.
* `--markers union` is the default. `--markers shared` retains sites in both panels and keeps the full sample union. Omit this option in report modes. To filter individuals separately, use [subset](plink-subset.md).
* Samples match by the exact FID/IID pair. Rows from the first panel keep their order. New people follow in second-panel order. The first FAM record wins on a match. Check `different_fam_records` and reconcile parent IDs, sex and phenotype before analysis.
* Use numeric autosomes 1–22 and positive base-pair positions. Each input needs unique marker IDs and two distinct resolved allele codes. The parser rejects missing allele codes, slash-delimited alleles and incompatible marker definitions. A shared ID must match chromosome and position. Reversed allele pairs automatically reverse homozygote codes. Genetic distances follow the first BIM. The program never complements bases.
* `markers.tsv` records both input row numbers, alignment, missingness and conflict counts. Output order is chromosome then position. Distinct IDs at the same position stay separate, with input order breaking ties. Review the tie count. A blank output missing count means no genotype row was written.
* The program indexes marker and sample metadata in memory and reads packed calls one marker at a time. For large panels, size the JVM heap before running or split by chromosome. Input hashes are recorded. Do not change input files during processing.

**SKIP3** means restore missing inputs and rerun in a new directory. **FAIL2** means inspect `WARNINGS.md`, check duplicate IDs, allele and coordinate mismatches, BED layout and assembly, then correct the input before retrying. A failed merge publishes no partial panel.

## Evidence and scope

[P073](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631754/#Par36) used BCFtools 1.9 for the merge and PLINK for PCA. See the [native VCF merge](bcftools-native-merge.md) and [genetic PCA](plink-genetic-pca.md) guides. [P092](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649587/#Par65) calculated PLINK LD in a study and European reference panel with a strict r² > 0.8 criterion. Its description does not identify the merger. The BED workflow supports these kinds of combined-panel analyses. Neither paper establishes which [PLINK merge mode](https://www.cog-genomics.org/plink/1.9/data#merge) to select.

The [synthetic verifier](../../tools/literature/verify_plink_bmerge.py) checks every pair of BED call codes, allele swaps, reordered samples, partially overlapping panels and disjoint cohorts. The [public control](../../tools/literature/verify_plink_merge_chr22.py) uses the pinned QTLtools chromosome 22 example. Two sets of 179 people rejoin to 358 people and 85,485 sites. The check compares every packed byte, including padding, and the BIM and FAM fields. For the first 128 informative nonpalindromic SNPs with complete calls and MAF ≥ 0.05, it checks all 8,128 LD pairs and five PCA axes before and after merging. Integer arithmetic independently checks the strict LD cutoff. Eigenvector residuals and orthonormality are also checked. These controls use no private study cohorts.

Run from the repository root with Python 3.11+, the two [pinned PLINK builds](../../tools/literature/plink-runtime-lock.json) and the [public control source](plink-subset/RESULTS.json). Use dedicated private scratch paths. Retain the aggregate comparison JSON and remove temporary genotype files when finished.

```sh
python tools/literature/verify_plink_bmerge.py --java JAVA --jar JAR --plink PLINK19 --out synthetic
python tools/literature/verify_plink_merge_chr22.py --java JAVA --jar JAR --plink1 PLINK19 --plink2 PLINK2 --vcf genotypes.chr22.vcf.gz --out public-check
```
