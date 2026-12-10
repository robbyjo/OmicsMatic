# Original Python bgen reader and writer

The DeepRVAT study reports bgen 1.6.1. The authors’ released environment pins 1.6.3. Both are versions of Jeremy McRae’s Cython/C++ Python package, distributed under the MIT license. The release comparison also includes 1.11.0. The study uses its writer to present a continuous impairment score for each gene as a pseudovariant to REGENIE. The reader and general writer in OmicsMatic also support verification and reuse of genotype probabilities. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525182/) · [Released author function](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/deeprvat/deeprvat/associate.py) · [Study environment](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/deeprvat_env.yaml) · [Original package and license](https://pypi.org/project/bgen/1.6.1/)

## Install a private environment

Use an existing interpreter with `--python` or set `BGEN_PYTHON`. Add `--require-version` to enforce a particular original release. The installer verifies the selected CPython 3.12 x86-64 Windows or Linux wheel against its published SHA-256, installs NumPy 1.26.4 and zstandard 0.23.0 in a new directory, then checks both original extension classes in a fresh process. A Linux machine without `ensurepip` can use an installed `uv` with `--uv /path/to/uv`. A user with a cached wheel can supply `--wheel FILE`. [Pinned installer](../../../tools/literature/bgen-python/install_original.py) · [Exact versions, digests, object generations and primary download links](ORIGINAL-REFERENCES.json)

```sh
python3 tools/literature/bgen-python/install_original.py --version 1.6.1 \
  --python /usr/bin/python3.12 --venv /work/venvs/bgen-1.6.1
python3 tools/literature/bgen-python/install_original.py --version 1.11.0 \
  --python /usr/bin/python3.12 --venv /work/venvs/bgen-1.11.0
```

For a GCS restoration, use the exact URI plus generation in the reference manifest, e.g. `gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/bgen-python/deeprvat-v1.0.0-example/imputation.bgen#1796876768068984' imputation.bgen`, then check the downloaded SHA-256. Each listed object was read back in full.

## Encode a general genotype-probability table

```sh
java -jar omicsmatic.jar bgen-writer write-original \
  --samples samples.tsv --variants variants.tsv --probabilities probabilities.tsv \
  --bits 16 --compression zstd --require-version 1.11.0 \
  --python /work/venvs/bgen-1.11.0/bin/python --out new-bgen
```

Use these exact tab-separated columns, in order.

| File | Columns | Interpretation |
| --- | --- | --- |
| samples.tsv | `sample_id` | Unique ordered sample IDs embedded in the file |
| variants.tsv | `variant_id, rsid, chromosome, position, allele1, allele2` | Two distinct alleles at each unsigned 32-bit position, in supplied order |
| probabilities.tsv | `variant_id, sample_id, p11, p12, p22` | Unphased diploid probabilities for allele1/allele1, allele1/allele2, allele2/allele2 |

Supply exactly one probability row for each ordered variant/sample combination, with samples changing fastest. Enter three `NA` fields for a missing sample genotype. Finite entries must lie in [0, 1] and sum to one within 10⁻⁷. The upstream writer generates Layout 2 `data.bgen` and SQLite `data.bgen.bgi`. Options include 1–32 bits, zstd, zlib or uncompressed storage and optional UTF-8 `--metadata`. Defaults are 8 bits and zstd. The bridge checks the stored integer probabilities in each output block before admitting the file.

## Encode DeepRVAT scores

```sh
java -jar omicsmatic.jar bgen-writer impairment-original \
  --scores scores.tsv --genes genes.tsv --require-version 1.6.1 \
  --python /work/venvs/bgen-1.6.1/bin/python --out new-impairment
```

The first column in `scores.tsv` is `sample_id`; subsequent columns are source gene IDs in declared order. The gene map header is `gene_id, ensembl_id, chromosome, start, end`, tab separated, with one row per score column. Use zero-based half-open gene intervals as delivered to the released function after GTF parsing. For each score `s`, the original writer stores `(s, 0, 1−s)` with alleles `A,C`, ploidy 2, zstd compression and 16-bit probabilities. Expected A dosage is 2s and expected C dosage is 2(1−s), up to quantization. The position is the coded length `end−start`. Both site identifiers begin with `pseudovariant_gene_` followed by the Ensembl gene ID. The bridge preserves the author metadata and two-column Oxford `data.sample` sidecar. The underlying author workflow for Zarr, Parquet and GTF has its own `deeprvat-original` command. [Study source](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/deeprvat/deeprvat/associate.py)

## Read genotypes and check allele orientation

```sh
java -jar omicsmatic.jar bgen-writer read-original --bgen new-impairment/data.bgen \
  --start-variant 0 --max-variants 10 --require-version 1.11.0 \
  --python /work/venvs/bgen-1.11.0/bin/python --out new-read
```

The reader uses the original `BgenReader` in file order. Optional `--oxford-sample FILE` supplies ordered participant IDs when the BGEN has no embedded IDs. On Linux and current Windows the upstream API reads the sidecar. The historical Windows adapter reads the first column in validated file order and uses the original package for all probabilities. The choice is recorded in `header.json`. When `ID_1` and `ID_2` differ, the original APIs return `ID_1`. For example, the sidecar row `family1 person1` labels the probability row `family1`. Check this convention before joining phenotype tables. `header.json` records the original file dimensions, free metadata, layout, codec and number of exported variants. `samples.tsv` preserves original sample order. `variants.tsv` starts with the six site columns above and adds a zero-based `variant_index`, all alleles as JSON and the phasing flag. `probabilities.tsv` preserves the full original vector as JSON, including nulls for missing entries or unused padding, plus the sample ploidy and phase. For unphased diploid biallelic samples it also reports the three named genotype probabilities and both allele dosages. Haploid, phased diploid and multiallelic rows keep the source vector and `NA` in the three conventional diploid columns. Re-encoding conventional exported rows through the general writer requires selecting its named input columns in the order shown above. Exporting the whole file produces one row per variant/sample. Use the optional range to bound disk usage.

## Warnings and recovery

| Status | Cause | Action |
| --- | --- | --- |
| **SKIP3** | The interpreter, original package or dependencies are unavailable, or `--require-version` differs from the installed version | Supply the appropriate interpreter or run the installer if local software installation is permitted. Retry in a fresh output directory. |
| **SKIP3** | An original 1.6.1 or 1.6.3 reader is presented with a file containing BGEN free-data metadata | Use original 1.11.0 to read this file. Both historical writers generate valid metadata headers for the study score encoding. |
| **Completed with warning** | Historical Windows bgen 1.6.1 or 1.6.3 cannot reliably read an external Oxford SAMPLE file | The adapter checks the row count and column widths, assigns the first-column IDs in order and decodes all probabilities with the original reader. Use 1.11.0 for direct upstream sidecar handling. |
| **FAIL2** | A historical writer rounds two stored GPs upward so their sum exceeds the precision denominator | Use 1.11.0 for this genotype table. At 16 bits, the historical writers encode the two 0.5 entries in `(0.5, 0.5, 0)` as 32768 each against 65535 total. This would imply a negative third probability. |
| **FAIL2** | Sample/gene/variant order, allele fields, genotype probabilities, or gene intervals are inconsistent | Correct the input according to its declared schema and examine `WARNINGS.md`. |
| **FAIL2** | An impairment score is missing | Supply a finite score consistent with the authors’ analysis, or explicitly select the input sample set before conversion. The original formula gives a partially missing `(NA, 0, NA)`. |

Successful outputs contain `runtime.tsv` and a transaction manifest. Skips and failures report the reason in `WARNINGS.md` and omit scientific products. The primary teaching file explicitly describes its 1,000 samples and 100 variants as randomly generated. Independent observed human genotype controls use a separately archived 1000 Genomes Phase 3 panel. [Public reference manifest](ORIGINAL-REFERENCES.json) · [Observed panel provenance](../ibdseq/STUDY-REFERENCES.json) · [Executable comparisons](../../../tools/literature/bgen-python/original_qualify.py)

## Original runtime comparisons

The final packaged CLI passed on Windows and Linux with bgen 1.6.1, 1.6.3 and 1.11.0. For each release, direct original calls and the packaged writers produced identical BGEN bytes and the same SQLite Variant index rows across the three general codec controls and the study encoding. The reader preserved genotype vectors and ploidy for haploid, phased diploid and triallelic examples. The unequal-ID check returned `family1` and `family2` from the first Oxford column on every validated route. [Linux qualification](ORIGINAL-LINUX.json) · [Windows qualification](ORIGINAL-WINDOWS.json)

| Validation input | Result |
| --- | --- |
| 1000 Genomes Phase 3, 503 EUR participants and 128 common chr3 variants | All 64,384 observed diploid hard calls encoded as one-hot GPs and both allele dosages were recovered. An independent reader agreed exactly on every probability with each original release. |
| Authors’ released artificial imputation file, 1,000 samples and 100 variants | The current original reader supplied 100,000 complete dosage pairs. Independent bgen-reader/cbgen differed by at most 7.34 × 10⁻⁸ per probability. |
| General uncompressed Layout 2, five bits | Original API and CLI agreed. bgen-reader 4.0.9/cbgen 1.0.6 rejected this small uncompressed example for each release. PLINK 2 independently recovered all 12 dosage entries, including two missing values, with maximum absolute difference 4.52 × 10⁻⁵ after its text export. |
| Study-style continuous scores, 16 bits | All three original writers generated the same bytes with the source metadata, allele order and gene-length position. The modern reader and independent reader recovered the quantized probabilities and correct dosage direction. |

The measured genotypes and the public teaching example address different questions. Neither dataset contains the study's protected UK Biobank participants or their phenotype associations. [Measured input provenance](../ibdseq/STUDY-REFERENCES.json) · [Public teaching input](ORIGINAL-REFERENCES.json)
