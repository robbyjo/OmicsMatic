# Convert a VCF between reference assemblies with Picard

Use `alignment-tools --method liftover-vcf` to convert local VCF or compressed VCF records with the original Picard 3.1.1 LiftoverVcf program. Supply a chain directed from the input assembly toward the target, the target FASTA, and its matching sequence dictionary. For example, `GRCh38.fa` requires `GRCh38.dict` beside it. Contig names must agree with the chain. The manifest records the checksums of the VCF, chain, FASTA, dictionary, optional FASTA index, and Picard JAR.

Where downloads are permitted, install the pinned historical release. Existing Picard alignment commands continue to use 3.5.0.

```sh
python tools/literature/install_picard.py --version 3.1.1 --allow-download
java -jar omicsmatic-0.4.1.jar alignment-tools --method liftover-vcf \
  --input variants.hg19.vcf.gz --chain hg19ToHg38.over.chain.gz \
  --reference GRCh38.fa --picard build/omics-picard-3.1.1/picard.jar \
  --same-contig-only true --out variants.hg38
```

**Choose the filter that matches the study.** The ancient-genome study converted hg19 to GRCh38 and discarded records that changed chromosome. `--same-contig-only true` compares the source and target contig names exactly, using the original-position annotation. The FUMA study went in the other direction, annotated rsIDs with VEP 112, and discarded variants without an rsID or a successful lift. Use `--require-rsid true` on its annotated input. A semicolon-delimited ID field passes when at least one element is an rs identifier. Supply both switches only when both rules apply. [Ancient-genome study](https://doi.org/10.1038/s41586-025-09811-4) · [FUMA study](https://doi.org/10.1038/s41588-026-02713-9)

| Output | Contents |
| --- | --- |
| `lifted.vcf` | All successful Picard conversions, sorted in target order. The default includes the target VCF index. |
| `rejected.vcf` | Picard rejections with source coordinates and filter reasons. |
| `study.vcf` and `study-excluded.vcf` | When a study filter is requested, a complete partition of the lifted records in target coordinates. |
| `results.tsv` and `session.yaml` | Input, accepted and rejected counts, rejection reasons, optional study-filter counts and upstream commands. The command verifies sample order in both Picard VCFs. A record may fail both study filters and appears once in the excluded VCF. |

**Warnings and required actions**

- **Skipped, exit 3.** A missing or unrecognized Picard JAR or an unusable Java runtime produces `WARNINGS.md`. Supply the pinned 3.1.1 JAR and Java 17 or later. If installation is forbidden, skip liftover until the runtime is available.
- **Failed, exit 2.** Check the source assembly, chain direction, target FASTA and dictionary. Inspect `external.log` if Picard started. Correct the cause and rerun in a new output directory. The command moves partial scientific outputs into `partial/`.
- **Completed with warnings.** Read `WARNINGS.md`, `rejected.vcf`, and any study exclusions before using the output. Picard can validly reject every input. Check the accepted count in `results.tsv`.
- On Windows the original JAR reported an unavailable optional GKL compression DLL. The complete VCF comparisons still passed. Inspect the upstream log if the same warning appears.
- **Allele swaps.** `--recover-swapped true` enables Picard’s biallelic SNP recovery. Inspect records flagged `SwappedAlleles` and harmonize study-specific effect sizes, effect alleles and annotations before association analysis. The release updates selected VCF fields. The default leaves swap recovery off.
- `--original-position true` retains source coordinates. `--original-alleles true` requests the original-alleles annotation under Picard’s rules. The minimum matched fraction defaults to 1. With `--create-index false` the wrapper omits the sorted target index from the final results.

**Validation.** In ten comparisons the accepted and rejected VCF headers and records matched direct Picard. Three also matched the accepted and rejected records published in the upstream tests. Cases covered forward and reverse chains, indels, multiallelic records, swapped alleles, missing mappings, and an entirely rejected input. Independent checks reproduced the published dbSNP positions and alleles of rs4680, rs73885319 and multiallelic rs60910145 on chromosome 22 in both assembly directions. Separate controls checked both study filters and their intersection. The original study cohorts and causal associations were outside these comparisons. [Release tests](https://github.com/broadinstitute/picard/blob/7c65e3c25ffb82673d4b1e702fd2d27ae940e48d/src/test/java/picard/util/LiftoverVcfTest.java) · [Qualification](literature/picard-liftover/QUALIFICATION.json) · [35 paper roles](literature/picard-liftover/SOURCE-ROLES.json) · [Upstream fixture recovery](literature/picard-liftover/REFERENCE-GCS.json) · [Chromosome 22 reference recovery](literature/picard-liftover/CHR22-GCS.json)
