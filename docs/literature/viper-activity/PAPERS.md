# Protein activity in the P134 pancreatic cancer study

P134 used ARACNe to infer regulatory networks, metaVIPER to combine network information when inferring protein activity, aREA for directional enrichment and the VIPER R package's Student t test for a differential expression signature. The full-text screen of all 250 fixed papers found the four names in P134. The paper does not specify software versions for these four methods. The Supplement cites version 1.14.0 of the network data package `aracne.networks`. [Study](https://doi.org/10.1038/s41588-026-02714-8) · [Reviewed paragraphs and source identities](SOURCE-ROLES.json)

The authors inferred three bulk networks from CUMC, ICGC and UNC profiles with ARACNe-AP, 100 bootstraps and a mutual-information significance threshold of 10⁻⁸. The fourth bulk network came from TCGA. A separate single-cell network had more than 50 targets for 506 of 1,835 regulators. For the remaining 1,329, the authors integrated the four bulk networks. They restricted each regulon to its 50 strongest targets. For the baseline cell-line contrast they compared untreated PATU8988S and HPAFII cells with KP4 cells using log-normalized expression, then tested enrichment of the 50 most activated and 50 most inactivated patient-signature proteins. [Supplementary Methods, pp. 2–6 and 17–18](https://pmc-oa-opendata.s3.amazonaws.com/PMC13553295.1/41588_2026_2714_MOESM1_ESM.pdf)

## Six patient states versus the bulk signature

Supplementary Table 2 contains six activity scores for 1,788 regulatory proteins. All 1,788 have a score in the 1,835-protein ICGC/TCGA bulk signature in Table 10. We ranked the full Table 10 profile and scored each Table 2 state's highest and lowest activity proteins as oppositely directed targets. The sensitivity analysis used 25, 50 and 100 targets per tail, each with equal likelihoods or likelihoods proportional to absolute Table 2 activity. No ties crossed selection boundaries. [Original tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC13553295.1/41588_2026_2714_MOESM3_ESM.xlsx) · [Numerical comparison](STUDY-COMPARISON.json)

| State | Figure 2g NES | aREA, 25 per tail | aREA, 50 per tail | aREA, 100 per tail |
| --- | ---: | ---: | ---: | ---: |
| GLS, MAPK-low | 4.38 | 6.22 | 7.21 | 10.46 |
| GLS, MAPK-high | 4.19 | 5.85 | 8.97 | 11.99 |
| MOS, MAPK-low | −4.94 | −8.31 | −12.52 | −17.81 |
| MOS, MAPK-high | −4.72 | −7.84 | −11.33 | −14.61 |
| PLS, MAPK-low | −1.92 | −1.71 | −3.44 | −5.94 |
| PLS, MAPK-high | 2.45 | 2.82 | 4.62 | 4.83 |

The table shows equal likelihoods. All 36 analytic settings agreed with the published direction. None reproduced the Figure 2g NES to the printed precision. **Check the enrichment method before comparing NES or P values.** The Results call the test two-sided aREA. The caption specifies two-sided GSEA with 1,000 permutations. The exact settings and permutations were unavailable. [Figure 2, pp. 2229–2230](https://pmc-oa-opendata.s3.amazonaws.com/PMC13553295.1/PMC13553295.1.pdf#page=4)

## Published MAPK signatures

Summing the three component activities in each row of Table 3 and dividing by √3 reconstructed all 1,834 integrated scores, with a maximum absolute difference of 3.20 × 10⁻¹⁴. Two component-column headers both read “PLS”. The calculation preserves their order. Figure 1g specifies the 25 most activated and 25 most inactivated patient regulators. All 50 occur among the 6,121 Table 4 cell-line activities. Analytic enrichment gave NES 11.9675. The figure reports NES 6.02 and 1,000 permutations. [Tables 3 and 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC13553295.1/41588_2026_2714_MOESM3_ESM.xlsx) · [Figure 1, pp. 2227–2228](https://pmc-oa-opendata.s3.amazonaws.com/PMC13553295.1/PMC13553295.1.pdf#page=2)

## TCGA pancreatic network and nine untreated samples

The authors' standalone Zenodo PAAD network has the same Git data-object hash as `data/regulonpaad.rda` in Bioconductor 1.14.0. Its 6,056 regulators have 520,756 edges. Pruning to the 50 highest likelihoods per regulator retained 285,655 edges. For 1,372 regulators, a tie crossed the cutoff. We resolved ties in archived target order. An exact symbol query using `org.Hs.eg.db` 3.23.1 mapped 1,813 of the 1,835 published symbols to unambiguous Entrez IDs. Of these, 1,774 occur in the network, yielding 86,607 selected edges. Requiring at least 25 observed targets left 1,735 scored regulators for both normalizations. [Bioconductor release](https://github.com/bioc/aracne.networks/tree/b73d69aadc3339d738c96a1b73b7a0783ce17725) · [Author-deposited network, CC BY-NC-ND 4.0](https://doi.org/10.5281/zenodo.22918956) · [Symbol crosswalk recovery](STUDY-XREF.json)

The baseline comparison uses three untreated samples per cell line from GSE161368. The contrast pools six GLS samples against three MOS samples and yields 17,604 finite Entrez-level statistics. We used the full finite gene universe with a precomputed signature, no pleiotropy correction and a 25-observed-target threshold. All 100 extreme patient regulators were scored. [Baseline contrast inputs](CONTRAST-REFERENCES.json) · [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161368)

| Input normalization | Regulators scored | Spearman correlation with Table 10 | NES for 50 high and 50 low patient regulators |
| --- | ---: | ---: | ---: |
| Log counts per million | 1,735 | 0.450 | 14.637 |
| Log median-ratio normalized counts | 1,735 | 0.496 | 15.132 |

Across all four profiles, 3,507 normalized scores and 37 raw enrichment scores were compared with independent rank calculations and the historical R VIPER 1.6.1 implementation. The maximum absolute difference from direct R was 4.62 × 10⁻¹⁴ for Java and 5.15 × 10⁻¹⁴ for the original adapter. [Source comparator](https://github.com/bioc/viper/tree/c7b6b9ce68691f934fcfcef1a33fba4253263cc8) · [Per-command comparison](STUDY-COMPARISON.json)

**Full historical metaVIPER run skipped.** The paper, accompanying files and reviewed repositories did not supply the other three exact bulk regulons, the exact single-cell regulon or the full original invocation. Replaying the four- or five-network integration requires those inputs and settings. Public CUMC read counts are available as GSE143584. The manuscript reports restricted access for some discovery datasets. Its code-availability statement says no custom code was developed. [Article data and code availability](https://doi.org/10.1038/s41588-026-02714-8) · [Public CUMC counts](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE143584)

**A subsequent source check recovered the CUMC-E network.** The authors deposited the processed network as a versioned R object with 2,211 regulators and 263,085 regulator–target edges. Two of the five P134 networks are now available for analysis, CUMC-E and TCGA PAAD. A five-network replay still needs the exact ICGC, UNC and single-cell networks and the original invocation. [Authors’ CUMC-E deposit](https://doi.org/10.6084/m9.figshare.13160078.v2)

## Reproduce

Restore the public files using the exact generations in the reference manifest. Keep the standalone CC BY-NC-ND network unmodified and use private working directories for derived edge tables. The projection requires R with `org.Hs.eg.db` 3.23.1 and `AnnotationDbi` 1.74.0. `CONTRAST` points to the nine-sample study contrast directory containing `direct-gpl/cpm-signature.tsv` and `direct-gpl/median-ratio-signature.tsv`. Set `JAR` to the packaged CLI and `VIPER_LIB` to the library containing the tested R comparator. [Public file generations](STUDY-REFERENCES.json) · [Crosswalk generation](STUDY-XREF.json)

```sh
scripts=tools/literature/viper-activity
python3 -B "$scripts/study_signatures.py" refs/41588_2026_2714_MOESM3_ESM.xlsx figure
python3 -B "$scripts/study_mapk.py" refs/41588_2026_2714_MOESM3_ESM.xlsx mapk
Rscript --vanilla "$scripts/study_paad.R" refs/regulonpaad.rda figure/bulk.tsv paad
for n in cpm median-ratio; do
    python3 -B "$scripts/study_network.py" paad figure "$CONTRAST/direct-gpl/$n-signature.tsv" "$n"
done
export R_LIBS_USER="$VIPER_LIB"
mkdir direct
Rscript --vanilla "$scripts/study_original.R" area figure/bulk.tsv figure/state-regulons.tsv direct/figure 20
Rscript --vanilla "$scripts/study_original.R" area mapk/expression.tsv mapk/regulon.tsv direct/mapk 20
for n in cpm median-ratio; do
    Rscript --vanilla "$scripts/study_original.R" viper "$n/expression.tsv" "$n/regulon.tsv" "direct/$n" 25
done
python3 -B "$scripts/study_qualify.py" --study . --direct direct --jar "$JAR" \
    --library "$VIPER_LIB" --out validations --report study-comparison.json
```
