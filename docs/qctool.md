# Select a BGEN panel and compute signed LD

Use `qctool subset` for participant selection, then `ldstore-tools from-bgen` to calculate a signed correlation matrix. Both are native Java commands. Input genotypes and output panels may carry personal identifiers. Use approved local storage and fresh output directories.

## Prepare the sample panel

[The telomere study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11387196/) sampled 50,000 eligible participants for its autosomal LD reference and drew a separate female panel for chromosome X. The [metabolic study workflow](https://github.com/comp-med/ukb-mgwas/blob/9f1f1fb7c73433dfce264715d7bd7ff1657ddea6/03_finemapping/04_process_regions.smk#L118-L152) extracts regional markers by rsID with [BGENIX](bgenix.md), then filters participants with QCTOOL.

```sh
java -jar omicsmatic-0.4.1.jar qctool subset \
  --bgen region.bgen --sample cohort.sample --include reference-ids.txt --out selected
```

- Supply Layout 2 BGEN, uncompressed, zlib or Zstandard. When IDs are embedded, `--sample` is optional. When supplied, the Oxford file must start with `ID_1`, have a types row starting with `0` and match the input order. With no embedded IDs, verify this order independently.
- Provide unique, whitespace-separated identifiers with no header. A missing or duplicate ID fails the run. Like [QCTOOL sample filtering](https://enkre.net/cgi-bin/code/qctool/doc/tip/doc/html/qctool/documentation/examples/filtering_samples.html), selection preserves genotype-file order.
- To draw a new panel, supply the **eligible** IDs and add, for example, `--draw 50000 --seed 9724`. The seed is illustrative. Sampling uses a partial Fisher–Yates shuffle without replacement in source order. Prepare ancestry, relatedness, sex and other study filters first. For consistent membership across files, select once and reuse the resulting IDs. A fresh draw cannot recover the authors' participants.
- Output compression defaults to zlib. Set `--compression zstd` or `--compression none` to change it. The program streams one variant at a time, preserves the input probability bit width and copies packed genotype probabilities without rounding to hard calls. It retains allele order, phase, ploidy and missing flags. The maximum supported block size is 256 MiB. Layout 1 and other QCTOOL conversions are outside this operation.

`panel.bgen` embeds the selected IDs. `panel.sample` is a minimal Oxford file with ID_1 repeated as ID_2 and a zero placeholder for the missing column. It carries no phenotype or covariate data. `samples.tsv` maps the source index to the panel index, both one-based. Rebuild indexes for the new file. The original indexes use different offsets.

## Calculate the matrix in study order

```sh
java -Xmx4g -jar omicsmatic-0.4.1.jar ldstore-tools from-bgen \
  --bgen selected/panel.bgen --z region.z --n-samples 50000 --threads 4 --out region-ld
```

Use a regional, biallelic diploid BGEN panel, with `--sample` if needed. Set `--n-samples` to the actual expected count. The [authors’ master-file rule](https://github.com/comp-med/ukb-mgwas/blob/9f1f1fb7c73433dfce264715d7bd7ff1657ddea6/03_finemapping/04_process_regions.smk#L157-L198) specifies 50,000 for autosomes and 49,948 for X. Mixed-ploidy LD calculations require separate handling.

A whitespace-delimited Z file starts with these five columns. Additional columns are permitted.

```text
rsid chromosome position allele1 allele2
rs101 01 10000 A C
rs102 01 20000 T C
```

The key uses the BGEN **rsID field**, chromosome, position and allele pair. Chromosomes 01–09 match 1–9. Allele swaps reverse dosage direction. No strand or build conversion is inferred. Duplicate matches and unmatched Z rows fail. Extra BGEN records are counted. Check the direction and frequency of allele2 in `variants.tsv` before combining statistics.

The [LDstore reference](https://www.christianbenner.com/) describes Pearson correlations on dosages. This implementation centers each allele2 dosage vector, replaces missing values by that variant's observed mean, normalizes to unit length and takes pairwise dot products. The default upper bound on missing fraction is 0.1, inclusive. Change with `--max-missing` only after defining the QC policy. The command fails on constant variants or fewer than two observations. It writes full-precision, space-delimited `matrix.ld` with signed correlations, unit diagonal and no header. Both axes follow the Z rows. For a precomputed BCOR file use the [existing export](ldstore.md).

With N samples and M variants, allow at least 8NM + 4M(M+1) bytes plus JVM and reader overhead. Limit the input to the region of interest. Increase `-Xmx` if necessary. The default is one thread.

**Warnings need review.** Check imputation, excluded markers and swaps before fine-mapping. **SKIP3** means restore missing files or leave the run skipped. **FAIL2** means check the reported identifier, panel, encoding or quality problem. Use a new output directory for retries.

## Reproduce the comparisons

Use Java 17 or newer and Python with NumPy and bgen-reader. The [verifier](literature/gwas-reference/verify.py) generates synthetic inputs, including 60,000 Oxford rows for a 50,000-sample panel. It also reads the two [REGENIE examples](../src/test/resources/regenie) from this checkout. Keep that directory in place. The full workflow check selects eight markers with BGENIX, draws and reindexes a 50,000-person panel and compares the LD matrix against the original full genotypes. Add `--original /path/to/qctool` for a separate QCTOOL comparison. Run once per release, using [2.0.7](https://github.com/gavinband/qctool/tree/11b9e129526b58e152ab2fd1ebd1fe010535897e) for R010 and [2.0.8](https://github.com/gavinband/qctool/tree/f056c3da12ad67e0f5b736ec99a650afca2adba0) for R003.

```sh
python -B docs/literature/gwas-reference/verify.py build/cli/omicsmatic-0.4.1.jar
```

The [results](literature/gwas-reference/comparison.json) distinguish original QCTOOL selection checks from independent NumPy comparisons of dosage correlations. Genotype probabilities were decoded with bgen-reader. Separate tests exercise mixed ploidy, phase, multiallelic selection, seeded sampling, input corruption and unavailable prerequisites. Original UK Biobank data and the LDstore executable were not used. These checks cover BGEN selection and the text matrix, excluding BCOR production, association testing and downstream credible sets.
