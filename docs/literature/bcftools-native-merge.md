# Native human VCF merging and genotype summaries

Use this workflow to make a GT-only matrix for ancestry analysis, annotate its alleles with rs IDs, or count variants in an existing cohort. It reads the inputs one coordinate at a time. It needs Java and no BCFtools installation. The existing [upstream engine](../bcftools-studies.md) remains the default for merge.

**Check before running**

* Confirm the same assembly, contig names, strand and normalized REF/ALT representation in all inputs. Declare `GRCh37` or `GRCh38`. Recognizable conflicting reference declarations and unequal contig lengths fail. Missing header evidence cannot establish the build. This command performs no coordinate conversion, strand flips, reference FASTA validation or ancestry inference.
* The native projection **drops all original INFO and non-GT FORMAT fields**, including dosage, depth, genotype quality and likelihoods. Apply quality filters first. Choose upstream for full VCF annotations, BCF input, structural variants, complex alleles, incompatible REF lengths or repeated cohort coordinates. If that runtime is unavailable, skip that analysis and follow the installation directions in the [runtime guide](../bcftools-studies.md).
* Keep inputs, sample-level results and manifests private. Use a new output directory. Exit 2 indicates an invalid input or run failure. Correct the issue and retry. Exit 3 from the upstream engine indicates a missing dependency. Completion with an empty intersection requires review before further analysis.

## Run

Put one cohort path per line in `paths.txt`. Relative paths resolve against the list. For example, from the repository root on a POSIX shell use the committed small examples.

```sh
printf '%s\n' examples/rare-meta/cohort-a.vcf examples/rare-meta/cohort-b.vcf > paths.txt
java -jar omicsmatic.jar bcftools-study --method merge --engine native \
  --version 1.9 --inputs paths.txt --sites union --build GRCh38 --out merged
java -jar omicsmatic.jar bcftools-study --method merge --engine native \
  --version 1.9 --inputs paths.txt --sites exact-shared --build GRCh38 --out shared
java -jar omicsmatic.jar bcftools-study --method summarize --version 1.9 \
  --input merged/variants.vcf.gz --build GRCh38 --out counts
```

Use the path to your executable JAR. The build in this small example is illustrative. To annotate, supply both `--dbsnp sites.vcf.gz` and `--dbsnp-release 142` on either native command. Use the release that actually supplied the file. The program records your declaration and file hash. It cannot infer or verify that release from rs IDs.

### Input contract

Use plain or gzip/BGZF VCF 4 text with ordered `##contig` declarations and strictly increasing positions within each cohort contig. Declare contigs in compatible order. Sample IDs must be unique within and across files. GT must be first. Haploid, diploid, phased and partial calls are supported. Positions must fit TBI. Supply PASS or unassessed (dot) sites with literal uppercase A/C/G/T SNVs or simple, anchored insertions and deletions. Cohorts can have different sets of contigs. Multiple records for one coordinate in a cohort are rejected. No input index is needed.

* **Union** keeps every coordinate. A missing cohort is represented by missing alleles using the largest ploidy present at the site. Equal REF is required at a shared coordinate. A mixture of SNVs and indels requires identical allele sets for the present cohorts. The engine assigns alternate indexes in first-observed order and recodes GT, retaining allele order and phase separators. It takes the highest reported QUAL, combines distinct IDs, and retains PASS if present, dot otherwise.
* **Exact shared** requires every cohort to have the same contig, position, REF and set of ALT alleles. ALT permutations are remapped. A common position or partial allele overlap is insufficient. This is a site intersection. Missing individuals within retained records stay missing.
* **Annotation** requires a sorted sites-only VCF with rs IDs and eight columns. It can contain multiple rows at a coordinate. A repeated REF/ALT key is ambiguous and fails. Each exact CHROM, POS, REF, ALT match yields one INFO/DBSNP entry in merged ALT order. Multiple IDs on one database record are pipe-separated. Unmatched entries are dots. A missing ID does not establish novelty. This is an explicit allele-level annotation policy. [BCFtools annotate](https://samtools.github.io/bcftools/bcftools.html#annotate) also supports other matching and replacement policies.

### Reading the outputs

`variants.vcf.gz` and its `.tbi` support indexed access. INFO/AC and AN are recalculated from the observed alleles, including observed parts of partial GTs. The manifest records inputs, output hashes, exclusions, remapped records and annotation coverage. Read `WARNINGS.md` and `variant-count.txt` before using the VCF.

| File | How to interpret it |
|---|---|
| `heterozygosity.tsv` | For each sample divide heterozygous calls by complete diploid calls. A call of 1/2 is heterozygous. With zero complete diploids the ratio is NA. Haploid, partial and fully missing calls have separate counts. |
| `variant-counts.tsv` | Count a site once if any observed allele is nonreference. Classify only observed ALTs as SNV, indel or mixed. Separate sites with observed reference only from sites with no calls. Partial and missing flags may overlap. |

## Links to the paper methods

[P024](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600946/) and [P073](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631754/) merged genotypes with 1000 Genomes using BCFtools 1.9 before PLINK PCA. [P229](https://pmc.ncbi.nlm.nih.gov/articles/PMC13078719/) used position and allele matching. Its distinct global ancestry analysis also excluded missing genotypes. Apply that restriction separately where required.

[P045](https://pmc.ncbi.nlm.nih.gov/articles/PMC12872451/) used dbSNP 142 before coordinate conversion and reported heterozygosity per person. The authors do not establish a specific output tag or partial-call rule. The allele-resolved tag and diploid denominator above are explicit implementation choices. [P180](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739871/) counted positions with nonreference alleles. The sample set determines those counts. These commands do not reproduce the original participant cohorts.

## Verification

The [comparison record](bcftools-studies/NATIVE-MERGE.json) covers GT, membership, allele order, IDs, QUAL and FILTER against BCFtools and HTSlib 1.9. A separate Python check recalculates AC, AN, annotation slots and sample and site summaries. It also splits the original four-sample public chromosome 22 control from the [earlier verification](bcftools-studies/QUALIFICATION.json), compares every expected call with both site modes and checks absent-cohort placeholders. The small dbSNP control uses synthetic rs IDs. Real dbSNP 142 data were not used.

To repeat on separate systems, transfer the synthetic control JSON privately from the upstream system. Use the pinned chromosome 22 file from the [reference record](bcftools-studies/REFERENCE-GCS.json). Use new output paths.

```sh
python tools/literature/bcftools_studies/native_merge.py --bcftools /path/to/1.9/bin/bcftools --control control.json
python tools/literature/bcftools_studies/native_merge.py --control control.json --jar omicsmatic.jar \
  --panel phase3.chr22.vcf.gz --out comparison.json
```
