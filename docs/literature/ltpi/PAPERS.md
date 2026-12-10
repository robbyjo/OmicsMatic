# LTPI in P147

Cue Hyunkyu Lee, Atlas Khan, Chen Wang, Chunhua Weng, Joseph D. Buxbaum, Krzysztof Kiryluk and Iuliana Ionita-Laza. *Liability threshold model-based disease risk prediction based on electronic health record phenotypes*. Nature Genetics 57, 2872–2881 (2025). Among the 250 frozen articles, this was the sole direct use of LTPI. The Code availability section identifies Python LTPI v1.0 and the archived software. [Article](https://doi.org/10.1038/s41588-025-02370-4) · [Code archive](https://doi.org/10.5281/zenodo.14531633) · [Audited paper locators](STUDY-SOURCE-ROLES.json)

The authors estimated genetic liability conditional on related binary and continuous phenotypes, evaluated chronic kidney disease prediction in eMERGE and tested genetic associations for nine UK Biobank outcomes. In the UK Biobank analysis, their trait-selection procedure stopped when the increment in explained variance fell below 0.001, with maxima of 30 binary and 20 continuous traits. REGENIE 3.2.2 tested the resulting liability scores and conventional case–control phenotypes using the same quantitative-trait model with five ancestry principal components, genotyping batch, sex and age. The published summaries support an independent check from the association stage onward. Re-estimation of individual UK Biobank liabilities, eMERGE prediction accuracy and the UK Biobank LD-defined loci would require the underlying records. [Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597826/) · [Original software commands](ORIGINAL.md) · [Native commands](NATIVE.md)

## Variant counts and independent loci

The public release contains 18 CC BY 4.0 files, one LTPI and one PheCode summary for each disease. We verified all 18 filenames, sizes, source MD5 declarations and 13-column REGENIE headers. We checked the complete bytes of ten files covering coronary artery disease and stroke plus the three remaining Figure 6 diseases. Each pair contained the same 7,362,467 allele-specific variants across 22 autosomes, for 36,812,335 comparisons. We joined on chromosome, position and the two reported alleles, retaining distinct allele pairs at recurrent positions. All joined records had identical variant IDs, allele orientation and allele frequencies. The verifier supports reversed allele order and does not infer strand complements. Two released files have two gzip layers. [GWAS release](https://doi.org/10.5281/zenodo.12796497) · [File and compression inventory](STUDY-ASSETS.json) · [Numerical comparisons](STUDY-COMPARISON.json)

| Disease | Significant LTPI variants | Significant PheCode variants | Significant in both | Published LTPI loci | Published PheCode loci |
| --- | ---: | ---: | ---: | ---: | ---: |
| Coronary artery disease | 5,045 | 2,208 | 1,526 | 139 | 51 |
| Stroke | 717 | 2 | 2 | 37 | 2 |
| Breast cancer | 1,424 | 1,191 | 1,183 | 26 | 21 |
| Prostate cancer | 1,199 | 2,085 | 1,150 | 27 | 36 |
| Type 2 diabetes | 17,895 | 3,069 | 2,782 | 314 | 84 |

Significant variants pass the strict threshold *P* < 5 × 10⁻⁸ on the released LOG10P scale. Four legible cells in Supplementary Table 19a agree exactly with the scans. These were both coronary artery disease counts, the prostate cancer PheCode count and the stroke PheCode count. Six cells in the five-disease comparison remain visually unconfirmed. The table occupies a 392 × 86 pixel raster on physical PDF page 55. The two rightmost columns above transcribe main Table 2. Its locus procedure used UK Biobank genotypes to apply an LD threshold of *r*² < 0.6 and merge lead-SNP blocks less than 250 kb apart, accounting for the difference between 5,045 associated CAD variants and 139 reported CAD loci. [Supplementary Table 19a, page 55](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597826.1/41588_2025_2370_MOESM1_ESM.pdf#page=55) · [Verified cells and source checksums](STUDY-TABLE19.json) · [Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597826/#Tab2)

## Replication effects in Figure 6

The archived figure table identifies the allele pair, position, discovery method and discovery standard error for every row, and omits disease labels. Using coordinate, alleles and exact discovery SE, all 619 discovery rows matched a single disease among the four plotted releases. Stroke provided an additional negative control and yielded zero matches. All 619 held-out discovery LOG10P values agreed exactly with the matched GWAS source and all effect directions agreed. One anchor per disease and method fixed the scale of the published standardized effect, *Z*/√*N*eff. The remaining 611 effects agreed within 1.39 × 10⁻¹⁷. The comparison uses the released external replication effects as supplied by the authors. [Figure source archive](https://doi.org/10.5281/zenodo.14531633) · [Assignment and calibration](STUDY-COMPARISON.json)

| Figure panel | Rows | Matching discovery/replication signs | OLS slope | OLS slope SE | Archived bootstrap SD of R² |
| --- | ---: | ---: | ---: | ---: | ---: |
| a · PheCode | 175 | 174 | 0.97971 | 0.03083 | 0.01723 |
| b · LTPI | 444 | 439 | 0.85448 | 0.02235 | 0.02472 |
| c · PheCode subset | 38 | 37 | 0.83347 | 0.07893 | 0.09040 |
| d · LTPI subset | 280 | 275 | 0.59965 | 0.02503 | 0.03250 |

The full-panel slopes reproduce the published 0.98 and 0.85. The paper describes the parenthetical uncertainties of 0.02 and 0.03 as s.e.m. The archived notebook pairs the fitted slope with a bootstrap standard deviation calculated on **R²**. The table shows both quantities because they describe different estimands. The second archived value, 0.02472, would round to 0.02 at two decimal places. The authors’ reported 275 concordant directions among 280 LTPI-subset rows also reproduces. [Figure 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597826/#Fig6) · [Recomputed panels and fixed-seed sensitivity](STUDY-FIGURE6.json)

## Repeat the checks

The reference manifest pins 13 source objects, 2,305,304,201 bytes in total. Each has its source URL, size, SHA-256, GCS generation and verified full download. Use a fresh review directory for the commands below. Set `DRIVERS` to the absolute repository path to `tools/literature/ltpi`, `MANIFEST` to the absolute path to `STUDY-REFERENCES.json`, and `PYTHON` to a Python environment with pandas 2.2.3, NumPy 1.26.4, SciPy 1.13.1 and pypdf 6.1.3. The asset inventory consults Zenodo and reuses the verified payloads. The figure driver accepts only the pinned archive and restricted numeric table member. [Restore manifest](STUDY-REFERENCES.json)

```bash
set -eu
: "${DRIVERS:?}" "${MANIFEST:?}" "${PYTHON:?}" "${STAGE:?}"
mkdir "$STAGE"
cd "$STAGE"
"$PYTHON" - "$MANIFEST" <<'PY'
import hashlib, json, pathlib, subprocess, sys
for row in json.loads(pathlib.Path(sys.argv[1]).read_text())["pinned"]:
    name = pathlib.Path(row["file"])
    subprocess.run(["gcloud", "storage", "cp", row["uri"] + "#" + row["generation"], str(name)], check=True)
    with name.open("rb") as source:
        assert name.stat().st_size == row["bytes"] and hashlib.file_digest(source, "sha256").hexdigest() == row["sha256"]
PY
"$PYTHON" "$DRIVERS/study_assets.py" --stage . --out STUDY-ASSETS.json
"$PYTHON" "$DRIVERS/study_figure.py" --stage . --out STUDY-FIGURE6.json
for trait in Heart_disease Stroke Breast_cancer Prostate_cancer Diabetes; do
    "$PYTHON" "$DRIVERS/study_pair.py" --stage . --disease "$trait"
done
"$PYTHON" "$DRIVERS/study_compare.py" --stage . --out STUDY-COMPARISON.json
"$PYTHON" "$DRIVERS/study_table19.py" --stage . --out STUDY-TABLE19.json
```
