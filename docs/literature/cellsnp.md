# Common human SNP counts by cell barcode

`cellsnp count` is a native Java implementation of the supplied-site counting
step in [cellsnp-lite 1.2.2](https://github.com/single-cell-genetics/cellsnp-lite/releases/tag/v1.2.2)
mode 1a. HTSJDK reads coordinate-sorted human BAM or SAM. The command makes a
single pass through the alignment and the supplied SNP panel. It requires no
BAM index, reference genome download, Python or external cellSNP installation.

## Study and inputs

[R004, Marečková et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11387200/)
describe barcode pileup in “Donor demultiplexing and doublet identification”.
Their reference 90 identifies [Huang and Huang's cellsnp-lite](https://doi.org/10.1093/bioinformatics/btab358).
The authors used Cell Ranger BAMs and a 1000 Genomes hg38 common-variant list
with population minor allele frequency greater than 0.0005. The paper does
not specify all filtering options. The settings below follow the upstream
version's defaults unless explicitly changed.

```sh
java -jar omicsmatic.jar cellsnp count --bam human.hg38.bam \
  --sites human.hg38.common.vcf.gz --barcodes barcodes.tsv \
  --umi-tag UR --min-count 20 --out allele-counts
```

- **Prepare the population panel before running.** Supply a VCF containing the
  desired sites only. The program does not interpret INFO frequencies, genotype
  columns or FILTER labels. Population frequency and observed molecule count
  are distinct selection criteria.
- Use the same reference build and exact contig names in both files. Declare
  coordinate order and a sequence dictionary in the alignment header. Order
  the VCF by that dictionary and increasing position. Use a single record per
  position with distinct single-base uppercase A, C, G or T alleles. Plain
  VCF and gzip or BGZF files ending in `.gz` are supported.
- Supply one unique printable ASCII `CB` value per line in a headerless file.
  Keep barcode suffixes. Each accepted alignment must carry that barcode and
  its UMI tag as SAM string fields. The default is raw `UR`, as in 1.2.2 with
  barcodes. Specify `--umi-tag UB` to use corrected UMIs instead.
- Use an unused output directory. Keep the barcode list and resulting matrices
  in storage approved for the underlying human data.

## Counting rules

The [fetch implementation](https://github.com/single-cell-genetics/cellsnp-lite/blob/0decd016065f60dfd334621dd61ae0f2f86edc65/src/csp_fetch.c)
requires mapping quality at least 20 and at least 30 aligned bases across
CIGAR M, = and X operations. The UMI-mode exclusion mask is 0x304. It removes
unmapped, secondary and failed-QC reads. Paired reads must have the proper-pair
flag. Duplicate and supplementary flags alone do not exclude an alignment.
There is no base-quality threshold. Deletions and reference skips provide no
observation. Inserted and clipped bases do not occupy reference coordinates.

For each site and barcode the [upstream counter](https://github.com/single-cell-genetics/cellsnp-lite/blob/0decd016065f60dfd334621dd61ae0f2f86edc65/src/csp.c)
keeps the first eligible base for each UMI, including a third allele or N.
Changing the order of reads at tied coordinates can therefore change counts.
UMIs can count independently at other sites or barcodes. The positive
`--min-count` threshold applies to DP + OTH across all barcodes, inclusively.
There is no additional observed-frequency threshold.

## Outputs and diagnostics

| Product | Interpretation |
|---|---|
| `cellSNP.samples.tsv` | Barcode columns sorted in ASCII order, including requested barcodes without counts. |
| `cellSNP.base.vcf.gz` | BGZF VCF in retained panel order. INFO carries the three aggregate counts. |
| `cellSNP.tag.AD.mtx` | Alternate allele UMIs. |
| `cellSNP.tag.DP.mtx` | Reference plus alternate UMIs. Reference counts equal DP minus AD. |
| `cellSNP.tag.OTH.mtx` | UMIs with another base, including N. |

Matrix Market entries use one-based site rows and barcode columns. Missing
entries mean zero. The filenames follow the [Vireo workflow](vireo/reproduce.md)
directory convention. The command stops at allele counts. It does not discover
variants, calculate genotype likelihoods, assign donors or identify doublets.

**Inspect stderr, `analysis-status.json` and any `WARNINGS.md`.** The manifest
records checksums and counts of input reads, eligible reads and retained SNPs.

| Outcome | Required action |
|---|---|
| 0 with no retained sites | Empty matrices are valid software output. Do not run downstream analyses on them. Check build, overlap, barcode selection and threshold. |
| 3 (SKIP3) | Restore the missing BAM, SAM, VCF or barcode file before retrying. |
| 2 (FAIL2) | Check coordinates, alleles, unique barcode values, UMI tag and input format. If no reads qualify, confirm that the requested barcodes and both tags are present on suitable reads. |

Use a fresh output directory on retry. Failed and skipped runs produce no partial matrices.

## Comparison with 1.2.2

The [verification script](cellsnp/verify.py) needs Python 3.11 or newer. It
generates a synthetic coordinate-sorted SAM and compares all ordered VCF data
records, barcode columns, matrix dimensions and nonzero entries with the
[pinned upstream results](cellsnp/expected.json). It checks default counting,
a one-molecule minimum, an inclusive 25-molecule boundary, an empty result at
26 and corrected UMIs. The fixture includes conflicting observations, shared
UMIs between cells, a third allele, N, a deletion, a reference skip, clipping,
an insertion, missing tags, filtered reads and a second chromosome.

```sh
python -I -B docs/literature/cellsnp/verify.py --java /path/to/java \
  --jar /path/to/omicsmatic.jar --work new-java-run --receipt new-java.json
```

For a live comparison on Linux, use [Bioconda build hb0d9459_3](https://conda.anaconda.org/bioconda/linux-64/cellsnp-lite-1.2.2-hb0d9459_3.tar.bz2)
with archive SHA-256 `80507823eda945c903daba3ddc0a278daf3eb3e112bf39ebf7a0bbde3aae51ea`.
The reference script checks the executable hash. The original comparison used
Linux x86-64, samtools 1.19.2 and HTSlib 1.19.

```sh
python -I -B docs/literature/cellsnp/reference.py --cellsnp /path/to/cellsnp-lite \
  --samtools /path/to/samtools --work fresh-upstream --receipt fresh-upstream.json
python -I -B docs/literature/cellsnp/verify.py --java /path/to/java \
  --jar /path/to/omicsmatic.jar --work new-both-run --receipt new-both.json \
  --reference fresh-upstream.json --bam fresh-upstream/aligned.bam
```

The second command checks the exact BAM used by the upstream run as well as the
source SAM. These are synthetic software checks. They establish no patient-level
result and do not reproduce the atlas donor assignments.
