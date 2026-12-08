# STAR-Fusion on published human cell-line data

The methods paper's four breast cell lines have 53 experimentally validated, directional gene pairs. The deposited STAR-Fusion v1.5 predictions recovered 40 of them, and v1.9.1 recovered 42. All 2,050 v1.5 records across the full panel of 60 cell lines match Supplementary Table S4 by sample, ordered gene pair, junction-read count and spanning-fragment count. The experimental validation list contains known positives only. Other real fusions can be present in these lines. [Methods paper and Table S3](https://doi.org/10.1186/s13059-019-1842-9) · [Raw predictions and library depths](https://doi.org/10.5281/zenodo.13363154) · [Published comparison](REVIEW-PUBLISHED.json)

## Expression thresholds and library sizes

| Deposited version | Minimum FFPM | RNA junction records retained across 60 cell lines | Known gene pairs retained out of 53 |
| --- | ---: | ---: | ---: |
| 1.5 | 0.1 | 2,050 | 40 |
| 1.5 | 0.5 | 577 | 30 |
| 1.5 | 1.0 | 300 | 19 |
| 1.9.1 | 0.1 | 2,114 | 42 |
| 1.9.1 | 0.5 | 460 | 29 |
| 1.9.1 | 1.0 | 224 | 19 |

The v1.10.1 FFPM utility rounds junction and spanning contributions separately to four decimal places before adding them. The expression filter retains values equal to its minimum. In the v1.9.1 tables, 680 of 2,326 records contain fractional estimated support, and 740 differ from the integer read counts in at least one support field. These abridged data support FFPM recalculation and thresholding. They omit the fragment identities required to refit the EM model. The v1.5 archives contain only integer support and deposited FFPM. Historical integer arithmetic and the newer estimated-support calculation each reproduce every deposited FFPM value within their respective versions. [Tagged original utilities](https://github.com/STAR-Fusion/STAR-Fusion/tree/bd4da24434697199c980e5736665dbb1ae525f01/util) · [Measured counts and original executable checks](REVIEW-ORIGINAL.json)

The benchmark protocol describes subsampling to 20 million paired fragments. That denominator reproduced all 2,219 v1.9.1 predictions outside the four breast libraries, including an independent count of 20 million names in the deposited 786-O library. It missed all 107 predictions in the four breast libraries. Counting all complete records in one deposited mate from each library gave **21,430,514** (BT474), **6,800,166** (KPL4), **8,412,431** (MCF7) and **18,145,504** (SKBR3). Every full compressed stream matched its published size and MD5. Use the original library's actual fragment count when comparing FFPM across samples. [Zenodo record](https://doi.org/10.5281/zenodo.13363154) · [Count provenance](REVIEW-ORIGINAL.json)

Both the initial and final JARs independently reproduced every original row, its order, and every output header in 360 expression-filter profiles and 60 FFPM profiles. The filter compared 13,128 threshold decisions, including 1,374 observations exactly on a threshold. The initial SHA-256 begins `55d5805c`, and the final SHA-256 begins `d44bea47`. The full checksums and per-version outcomes are recorded for both. [Initial package](REVIEW-COMPARISON.json) · [Final package](REVIEW-FINAL.json)

## Independent DNA evidence

Fusions4U analyzed matched RNA and whole-genome sequencing from 328 cell lines. Supplementary file 1 lists 2,244 STAR-Fusion rows supported by discordant DNA reads in 299 lines. Of these, 2,045 also had an identified genomic breakpoint. The paper reports 5,774 eligible input predictions, giving 38.9% DNA validation. The supplementary table contains validated rows and cannot establish that another RNA call is false. The two callers shared 1,596 validated events across 2,592 reported joint predictions. [Fusions4U article and complete supplemental file](https://doi.org/10.1186/s12885-025-15441-w) · [Independent tabulation](REVIEW-PUBLISHED.json)

Twenty-three cell lines had matching source names after removing study-specific prefixes, replicate suffixes and punctuation. Among their 892 v1.5 and 1,030 v1.9.1 RNA junction records, respectively 290 and 293 matched *both* ordered and oriented hg19 junction coordinates in a DNA-supported Fusions4U transcript. These correspond to 277 and 293 distinct matched junctions. Comparison against the hg38 coordinate columns yielded zero exact matches in either version. Matching ordered gene symbols alone gave 258 and 262 records. Different RNA reference annotations and sequencing depths affect these cross-study comparisons. [Underlying RNA calls](https://doi.org/10.5281/zenodo.13363154) · [Matched DNA resource](https://doi.org/10.1186/s12885-025-15441-w)

The original study also reported cross-caller consensus. As an independent sensitivity analysis, we counted distinct method families supporting each exact, directed gene-symbol pair in Table S4 while excluding STAR-Fusion. Of 329 pairs supported by at least ten other families, STAR-Fusion v1.5 recovered 311 and v1.9.1 recovered 320. The paper's own benchmark also mapped gene aliases and applied artifact filters. Cross-method agreement is a proxy for biological validity. [Authors' scoring workflow](https://github.com/STAR-Fusion/STAR-Fusion_benchmarking_data/tree/4ba1a0c85978549c7ed4b2f72c8d3053b05b58b7) · [Sensitivity analysis](REVIEW-PUBLISHED.json)

## Reproduction

Use Python 3.12 with requests, the tagged STAR-Fusion 1.10.1 source tree and its Perl modules, and the packaged JAR identified by BUILD.json. Supply a new work directory. The fragment-counting script streams four first-mate FASTQs and one read-name file and retains their counts and checksums. [Immutable references and restoration](REVIEW-REFERENCES.json) · [Package comparison](REVIEW-COMPARISON.json) · [Verified scientific archive](REVIEW-RETENTION.json)

```sh
python3 tools/literature/star_fusion/review_sources.py "$WORK"
python3 tools/literature/star_fusion/review_fragment_totals.py "$WORK"
python3 tools/literature/star_fusion/review_published.py "$WORK"
python3 tools/literature/star_fusion/review_package.py original "$WORK" --upstream "$STARFUSION_HOME"
python3 tools/literature/star_fusion/review_package.py native "$WORK" --upstream "$STARFUSION_HOME" --jar "$INITIAL_JAR"
python3 tools/literature/star_fusion/review_package.py final "$WORK" --upstream "$STARFUSION_HOME" --jar "$FINAL_JAR"
```
