# Exome genotype QC for P154

Use `bcftools-study --method exome-qc` to inspect and filter human exome genotypes across ordered VCF shards. This native Java operation uses the BCFtools 1.10.2 conventions described below. It needs no BCFtools installation. It does not train DeepRVAT or rerun the association study.

**Choose the QC policy explicitly.** [The paper](https://www.nature.com/articles/s41588-024-01919-z) and [the v1.0.0 QC rules](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/pipelines/preprocessing/qc.snakefile) differ. A sample with exactly 10% missing calls can change eligibility. The published code also uses a different indel balance threshold. The [v1.0.2 release](https://github.com/PMBio/deeprvat/releases/tag/v1.0.2) identifies a subsequent change for BCFtools 1.16 and later.

## Run

Use a new destination. Replace the JAR and file paths with your own. Set `--withdrawals none` only if you have already established the eligibility of the full input cohort. Otherwise supply a file of excluded sample IDs, one exact ID per line. Names in this file must be distinct and present in the input. Withdrawals are removed **before any counts in either policy**. Do not share sample files, paths, manifests or audit tables publicly.

```sh
java -jar omicsmatic.jar bcftools-study --method exome-qc --version 1.10.2 \
  --policy p154-paper --balance alt-total --build GRCh38 \
  --inputs shards.txt --withdrawals withdrawn.txt --out paper-qc

java -jar omicsmatic.jar bcftools-study --method exome-qc --version 1.10.2 \
  --policy deeprvat-1.0.0 --build GRCh38 \
  --input normalized.vcf.gz --withdrawals none --out release-qc
```

Use `--input` for one file or `--inputs` for a text list with one path per line relative to that list. Supply all shards together. Never apply the sample cutoff independently to chromosome chunks. The first pass combines missingness across shards. The second writes the final decisions and genotypes. The reader retains one record at a time, with per-sample counts and a set of duplicate variant keys.

* Declare `GRCh37` or `GRCh38`. Supply consistent sample order and one naming scheme for numeric autosomes 1 through 22, with or without `chr`. Sort numerically by chromosome and position across shard boundaries.
* Input is VCF 4 text, plain, gzip or BGZF. Start from normalized biallelic SNPs and simple anchored indels, uppercase A/C/G/T, FILTER PASS or dot. GT must come first. Include FORMAT/DP and FORMAT/AD with ref and alt depths. Partial genotypes are treated as incomplete and written as missing. Missing counts and depths are distinct from zero.
* Follow the [original preprocessing steps](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/pipelines/preprocessing/preprocess.snakefile#L61-L95) when preparing release inputs. The authors select ALT-bearing records before splitting multiallelics. This command starts at the normalized records. It neither realigns alleles nor applies the earlier selection to already split rows. Verify your build and reference alleles before running.
* For multiallelics, use the matching reference FASTA and the [normalization workflow](../bcftools-studies.md). Check that FORMAT fields were split correctly. If the required upstream release or reference is unavailable, skip the dependent analysis. The [GT-only cohort merge](bcftools-native-merge.md) discards DP and AD, so its output cannot supply this command.

## What each policy does

| Stage | `p154-paper` | `deeprvat-1.0.0` |
|---|---|---|
| Read depth | Mask all calls below 7 for SNPs or 10 for indels. Missing DP also masks a called GT. | Flag only nonreference genotypes with reported DP below 7 or 10, respectively. Missing DP does not satisfy the upstream less-than expression. Compute site and sample QC before applying masks. |
| Balance | Require a surviving alternate homozygote or at least one heterozygote above 15% for SNPs or 10% for indels. Specify the denominator. | With no heterozygotes the balance check passes. Otherwise require at least one heterozygote with ALT AD / REF AD above 15% for SNPs or 20% for indels. An alternate homozygote does not rescue a failing heterozygote group. |
| Site QC | After depth masking require missing fraction below 10% and exact HWE P above 10⁻¹⁵. | Compute both thresholds on original normalized GTs independently of the depth and balance checks. |
| Individual QC | Exclude missingness above 10% among sites passing initial site QC. | Exclude missingness at or above 10% across normalized records, using the [released sample calculation](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/deeprvat/preprocessing/preprocess.py#L190-L226). |
| Coverage | Require original DP of at least 10 in at least 90% of retained samples, regardless of call state. | Report this coverage diagnostic without filtering. This final test is absent from the [released QC exclusion list](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/pipelines/preprocess_with_qc.snakefile#L12-L45). |
| Duplicate keys | Stop and ask for resolved input. | Flag all occurrences of a repeated chromosome, position, REF and ALT key. |

The paper policy is an interpretation. The paper does not uniquely specify all denominators or handling of missing read depth. Choose `--balance alt-total` for ALT AD / (REF AD + ALT AD) or `--balance alt-ref` for ALT AD / REF AD. Neither uses FORMAT/DP as the denominator. Positive ALT over zero REF passes the ratio test. Missing allele depths and zero over zero cannot establish balance. Missing calls are never converted to reference genotypes.

The HWE calculation uses complete diploid counts and the two-sided conditional probability from [fill-tags 1.10.2](https://github.com/samtools/bcftools/blob/1.10.2/plugins/fill-tags.c#L453-L516). It compares normalized masses without a tolerance and rounds the stored result to a float. Monomorphic records yield 1. The QC workflow independently rejects sites without complete calls. The release policy uses [BCFtools float comparisons](https://github.com/samtools/bcftools/blob/1.10.2/filter.c) for ratios. Its site missingness follows the encoded GT zero test, so a phased missing second allele in `0|.` does not count toward F_MISSING. The [sample statistics](https://github.com/samtools/bcftools/blob/1.10.2/plugins/smpl-stats.c#L351-L423) count partial GTs as missing and include a site in the denominator only if somebody was called. Completely empty sites may therefore inflate reported sample missingness. Check the counters before using a filtered matrix.

## Review before analysis

* `samples.tsv` gives the numerator and denominator, fraction and decision for each eligible sample. `sites.tsv.gz` gives all site-level reasons, balance, genotype counts, HWE and final coverage. Coverage is the only site filter evaluated on the retained sample roster. HWE is not retested.
* `excluded-calls.tsv.gz` lists depth masks independently of other exclusions. `variants.vcf.gz` with `.tbi` contains retained records with GT, original DP and AD, and recomputed AC and AN. QUAL, original INFO and other FORMAT fields are omitted. Keep the original file for any analyses requiring those fields. The output is a VCF projection of QC decisions. The authors used sparse HDF5 for downstream analysis.
* Inspect `WARNINGS.md`, `variant-count.txt` and `manifest.yaml`. No usable sites gives a header-only VCF, an explicit warning and `result_admitted: false`. Do not use this as evidence of variant absence. If the command exits 2, correct the invalid options, inputs or destination before retrying.

## Independent verification

[Comparison record](bcftools-studies/EXOME-QC.json) · [Reproduction script](../../tools/literature/bcftools_studies/exome_qc.py)

The script extracts the original expressions from the checksummed publication release. It compares synthetic site exclusions, individual missingness, depth masks and HWE values with the original BCFtools and HTSlib 1.10.2 programs. It checks the paper interpretation independently using integer combinatorial HWE probabilities. A single [public DeepVariant WES file](https://storage.googleapis.com/deepvariant/case-study-outputs/1.4.0/WES/deepvariant.output.vcf.gz?generation=1681847440005298) exercises real GT, DP and AD fields. It cannot validate cohort missingness or reproduce the UK Biobank results.

```sh
python tools/literature/bcftools_studies/exome_qc.py --bcftools /path/to/bcftools \
  --plugins /path/to/plugins --qc /path/to/qc.snakefile --control reference.json
python tools/literature/bcftools_studies/exome_qc.py --jar omicsmatic.jar \
  --control reference.json --wes wes.vcf.gz --out comparison.json
```
