# Native BGEN writing and DeepRVAT pseudovariants

Use `bgen-writer impairment` to convert human gene impairment scores into the pseudovariants used in P154. Use `bgen-writer write` for ordinary diploid, biallelic, unphased genotype probabilities. Both produce a Layout 2 BGEN with embedded sample identifiers and a searchable SQLite `.bgi` index. These native commands run in the packaged Java CLI. [P154 methods](https://doi.org/10.1038/s41588-024-01919-z) · [DeepRVAT v1.0.0 conversion](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/deeprvat/deeprvat/associate.py) · [Oxford BGEN layout](https://www.chg.ox.ac.uk/~gav/bgen_format/spec/latest.html)

## Encode gene impairment scores

```sh
java -jar omicsmatic-0.4.1.jar bgen-writer impairment \
  --scores scores.tsv --genes genes.tsv --out exported

java -jar omicsmatic-0.4.1.jar bgen-writer impairment \
  --burdens scored/results/burdens.tsv --genes genes.tsv \
  --average-repeats true --out averaged
```

The first column of the wide scores TSV is `sample_id`. Following columns are the source gene identifiers in order. Each cell is a finite score between zero and one. The gene metadata TSV columns are `gene_id, ensembl_id, chromosome, start, end`, separated by tabs and in the same gene order. Prepare this metadata by joining the source gene list's IDs to its Ensembl labels and protein-coding gene intervals. Preserve exact versioned Ensembl IDs and chromosome spelling. Supply **zero-based, half-open** interval coordinates like PyRanges. For a GTF interval, subtract one from the inclusive start and preserve the end. A tab-separated example follows.

```text
gene_id	ensembl_id	chromosome	start	end
17	ENSG00000123456.2	chr2	999	2500
```

The pinned code writes `end - start` as the BGEN position. In the example above the stored position is 1,501. This is the gene length. Keep the supplied genomic interval for locus-based analyses. The pseudovariant's ID and rsID are both `pseudovariant_gene_` followed by the exact Ensembl label.

The alleles are artificial `A,C`. For score *s*, the probabilities of `A/A, A/C, C/C` are `s, 0, 1-s`. **First-allele A dosage is 2s** before quantization. Readers reporting second-allele dosage return the complement, 2(1−s). The exported probabilities use 16 bits, a grid of 1/65,535 and Zstandard compression. Nonfinite or out-of-range scores fail with the specific sample and gene. Upstream's conversion of a missing score produces a partly missing triplet, which the original writer rejects.

With the existing long `burdens.tsv` output, supply sample-major, gene-minor rows with `sample_id, gene_id, repeat_0, …, repeat_N, mean` or the corresponding `checkpoint_N` columns. The default selects the last repeat, as in the pinned source. Negative repeat indices count from the end. Use `--repeat 0` for the first repeat, or `--average-repeats true` to sum the stored float32 repeats in float64 and divide by their count. The latter recomputes the authors' mean from the repeat columns. An individual-checkpoint export preserves that alternative grouping and emits a warning.

The converter preserves sample order from the burden input. `data.sample` contains `ID_1 ID_2`, then `0 0`, then each ID duplicated on its own line. `data.bgen` includes the original free-text description. The score matrix is transposed in bounded memory using a temporary file of eight bytes per sample/gene cell on the output volume. For original Zarr, GTF and Parquet inputs, use the author workflow through `deeprvat-original`. [Archived-input workflow](ZARR.md)

## Write a genotype-probability matrix

```sh
java -jar omicsmatic-0.4.1.jar bgen-writer write \
  --samples samples.tsv --variants variants.tsv --probabilities probabilities.tsv \
  --compression zlib --bits 12 --out exported-gp
```

| Input | Ordered TSV header and interpretation |
|---|---|
| Samples | `sample_id` with unique IDs in output order. |
| Variants | `variant_id, rsid, chromosome, position, allele1, allele2`. Supply distinct variant IDs, biallelic labels and unsigned 32-bit positions. The same rsID can occur in multiple records. |
| Probabilities | `variant_id, sample_id, p11, p12, p22`. Supply every declared variant and every sample, variant-major then sample-minor. Probabilities refer to two copies of allele1, one of each, and two copies of allele2. |

Probabilities must be in [0,1] and sum to one within 10⁻⁷. Three `NA` values mark a fully missing genotype. Missing slots retain diploid ploidy in the BGEN block. Partial missingness fails. Use `--bits 1` through `32` and `--compression none|zlib|zstd`. Defaults are 8 bits and Zstandard. The native writer supports variable sites, indel labels and repeated rsIDs with unique variant IDs. Inputs requiring phased calls, other ploidies or more than two alleles need a writer supporting those encodings.

The default `--quantization upstream` independently rounds the first two probabilities as in Python bgen 1.6.1 and 1.6.3; the final probability is implied by the remainder. If two probabilities round up past the available total, Java reports FAIL2 with the variant and sample. For example, [0.5, 0.5, 0] can encounter this boundary. Select `--quantization simplex` to explicitly renormalize within the stated input tolerance and apportion remaining integer units by largest fractional part, breaking ties by input genotype order. This option preserves a valid sum and can differ from those historical packages. The study pseudovariant's middle probability is always zero.

The historical Python bgen 1.6.1 and 1.6.3 readers can misread header flags when the free-text metadata field is populated, including the DeepRVAT study description. To inspect these files, use a compatible reader such as Python bgen 1.11.0 or the project’s BGEN input reader. Keep the embedded study description intact.

## Validation

An independent decoder checked 96 binary encodings across all 32 bit depths and all three compression modes, including 384 BGEN records, 14,208 sample genotypes and 960 fully missing genotypes. The SQLite index offsets located every original record. [Final binary layout checks](NATIVE-LAYOUT-FINAL.json) · [Prior package checks](NATIVE-LAYOUT.json)

A second comparison used two normalized rare-allele counts calculated from measured human genotypes for 3,202 donors and eight genes. Selecting the first repeat, selecting the last repeat and averaging the two gave exactly the same 76,848 encoded probabilities for A/A as the July DeepRVAT source with Python bgen 1.6.1. These controls test conversion of measured scores. P154’s participant-level impairment scores require UK Biobank access. [Final measured repeat comparisons](NATIVE-REPEATS-FINAL.json) · [Prior package comparisons](NATIVE-REPEATS.json) · [Study inputs and provenance](PAPERS.md)

Both operations stage all products in a new output directory. Invalid input returns FAIL2. An unavailable input returns SKIP3. Open `WARNINGS.md` and `analysis-status.json` before consuming results. `manifest.yaml` records input and output hashes, compression and numerical settings. The dataset, pseudopositions and effect-allele direction determine how an association tool will interpret the file. [Python bgen 1.6.1](https://pypi.org/project/bgen/1.6.1/) · [Python bgen 1.6.3](https://pypi.org/project/bgen/1.6.3/)
