# PolyFun GWAS priors and fine-mapping

OmicsMatic extracts precomputed UK Biobank priors in Java. It can also run the original PolyFun heritability calibration and SuSiE fine-mapping using a local PLINK LD panel. The lookup uses 19,476,620 variants across the two original Parquet files. The archived code is the last upstream revision available on the date reported by the dilated cardiomyopathy study. [Original code](https://github.com/omerwe/polyfun/tree/7227ed5261ee0ed9ad1af1031419a2180099b953) · [Study roles](literature/polyfun-studies/SOURCE-ROLES.json)

## Use the dated priors

Supply whitespace-delimited text, gzipped text, or Parquet with CHR, BP, A1 and A2 in the reference's GRCh37 coordinate system. Use each chromosome, position and allele pair once. The output obtains rsIDs and alleles from the reference. Optional input columns travel with the matched row. The cutoff defaults to the largest prior divided by 100, followed by a genome-wide rescaling. The original float32 summation order matters for this calculation.

```sh
java -jar omicsmatic.jar polyfun --method priors \
  --sumstats study.tsv.gz --reference-dir references --out new-priors
```

**Check signed statistics before fine-mapping.** For reversed single-base alleles, the dated extraction code reports reference alleles while preserving the original Z. OmicsMatic records every orientation in `results/alleles.tsv` and reproduces the dated extraction in `results/priors.tsv`. When the input includes Z, use `results/finemap-input.tsv` for the next command. This file orients Z to the reported A1. Other signed fields in the historical output need their own allele check. For indels the original ordered allele pair must match. Missing variants produce `missing.tsv` and exit 2. After checking build and allele encodings, use `--allow-missing true` to explicitly analyze the matched subset.

## Calibrate custom functional annotations

Supply matched summary statistics and chromosome-prefixed annotation tables, LD scores, LD weights and PLINK genotype files for chromosomes 1–22. Prefixes include their separator. Multi-source annotations accept comma-separated prefixes with corresponding LD-score files. The original three stages fit regularized chromosome-split regressions, compute bin LD scores, then estimate constrained per-SNP heritability. The outputs include `results/estimate.<chr>.snpvar_constrained.gz`.

```sh
P="$HOME/.local/opt/omicsmatic/polyfun/2020-11-14"
java -jar omicsmatic.jar polyfun --method calibrate --python "$P/bin/python" \
  --source "$P/source" --sumstats study.parquet --annotations ref/annotations. \
  --weights ref/weights. --panel ref/reference. --out new-calibration
```

## Fine-map a locus

Supply Z aligned to A1, SNPVAR, the relevant chromosome, the study sample size and an ancestry-matched PLINK panel. The example uses the sample size, region and number of effects of the authors’ public benchmark. For a study run, use that study's values. The output `results/finemap.tsv` contains posterior inclusion probabilities (PIP), posterior effect summaries and credible-set assignments.

```sh
java -jar omicsmatic.jar polyfun --method finemap --python "$P/bin/python" \
  --source "$P/source" --r-library "$P/paper-library" \
  --sumstats effect-aligned.tsv --panel ref/chr1 --chr 1 \
  --start 46000001 --end 49000001 --n 383290 --max-causal 5 --out new-finemap
```

**Missing runtime or reference — exit 3.** Restore the versioned reference and install the locked environment when permitted. Inspect `WARNINGS.md` and `upstream.log` for the affected stage. Invalid input or an upstream fit failure returns exit 2. Each run requires a fresh output directory. In the public calibration benchmark the original software warned about fewer than 200,000 SNPs and defaulted to a one-centimorgan LD window. The benchmark verifies the calculation. Study inference requires a suitable reference and adequately powered inputs.

## Restore on another Linux host

Restore the desired objects from the manifest in a new directory. This example retrieves the two precomputed priors. Select `original.tar.gz` for the original source, bundled 22-chromosome example, and published benchmark outputs. Always address the specified generation and verify its SHA-256. The two spreadsheets in the same manifest are the authors’ deposited study results. [Reference files and source URLs](literature/polyfun-studies/REFERENCE-GCS.json)

```sh
mkdir references
python3 - <<'PY'
import hashlib, json, pathlib, subprocess
manifest = json.loads(pathlib.Path("docs/literature/polyfun-studies/REFERENCE-GCS.json").read_text())
for name in ("snpvar_meta.chr1_7.parquet", "snpvar_meta.chr8_22.parquet"):
    info = manifest[name]
    dest = pathlib.Path("references") / name
    subprocess.run(["gcloud", "storage", "cp", info["uri"] + "#" + info["generation"], str(dest)], check=True)
    assert dest.stat().st_size == info["bytes"] and hashlib.sha256(dest.read_bytes()).hexdigest() == info["sha256"]
PY
```

The private Linux installation uses the explicit conda package lock. Restore with `micromamba create -p "$P" -f tools/literature/polyfun/linux-64.lock`. Extract the verified original archive to a new source directory and supply it with `--source`. The fine-mapping profile also requires the archived CRAN edition of susieR in a separate R library. On the project host these paths are already configured as shown above. [Linux package lock](../tools/literature/polyfun/linux-64.lock) · [CRAN archive](https://cran.r-project.org/src/contrib/Archive/susieR/susieR_0.11.92.tar.gz)

```sh
mkdir -p "$P/paper-library"
curl --fail --location --output susieR_0.11.92.tar.gz https://cran.r-project.org/src/contrib/Archive/susieR/susieR_0.11.92.tar.gz
echo '6bac024fbaba792531a0f2e3904051dfda8cabd850d87b6b33ee2daa77209cf2  susieR_0.11.92.tar.gz' | sha256sum --check
PATH="$P/bin:$PATH" "$P/bin/R" CMD INSTALL -l "$P/paper-library" susieR_0.11.92.tar.gz
```

## Paper comparisons and remaining inputs

- **Dilated cardiomyopathy.** Supplementary Table 6 contains 83 GWAS/MTAG entries and 75 distinct variant keys. All 75 matched the dated reference and original extraction. Repeating the posterior estimates requires the matching study statistics and LD from the authors’ random UK Biobank sample of 10,000 people. [Paper](https://doi.org/10.1038/s41588-024-01952-y)
- **Colorectal cancer.** Supplementary Tables 1–2 list 187 annotation rows and 8,880 variant rows. Among 2,654 rows with a credible-set assignment, six have deposited PIP below the paper’s stated 0.001 threshold. Preserve their published assignments when comparing results. The authors report PolyFun 1.4.1. All 43 inspected revisions of the upstream program display 1.0.0. Repeating this study requires the authors’ exact edition, calibrated annotation inputs and LD from 45,498 Genomics England controls. [Paper](https://doi.org/10.1038/s41588-024-01900-w) · [Version history](literature/polyfun-studies/version-history.json)
- **Independent software checks.** The Java extraction agreed at stored precision on all 19,949 benchmark variants. All 176 calibration tables matched independent original invocations. The SuSiE 0.11.92 run reproduced all 15 published PIPs and three credible sets in the example region. The reference comparison also tested reversed single-base alleles and unmatched indels. [Results](literature/polyfun-studies/QUALIFICATION.json) · [Comparison code](../tools/literature/polyfun/compare.py) · [Study table reader](../tools/literature/polyfun/study_tables.py)

To repeat the software comparison, place the extracted original source in a fresh fixture directory as `upstream/`, alongside the two prior files, `p090.xlsx` and `p169.xlsx`. From the checkout run `bash tools/literature/polyfun/qualify.sh FIXTURE_DIR JAR PRIVATE_PREFIX`. It writes `QUALIFICATION.json` after comparing each direct run. [Replay script](../tools/literature/polyfun/qualify.sh)
