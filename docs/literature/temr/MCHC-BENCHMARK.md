# Mean corpuscular hemoglobin concentration and hypertension

This benchmark uses measured Pan-UK Biobank GWAS associations from the East Asian, African, admixed American and European analysis groups. It tests TEMR’s numerical behavior and the effect of ancestry-specific instrument selection. The trait pair also appears in P177. The authors used several biobanks, including BBJ and Neale UKB. Table S9 row 68 lists four instruments for this pair. Table S12 row 72 reports an African-ancestry estimate of 1.58648931 (P = 0.228290567). The East Asian and Hispanic/Latino application tables have no row for this pair. The authors did not release the instrument identifiers, analysis matrices or exact target LD settings. The public PAGE files cited for Hispanic/Latino inputs include participants from multiple ancestry groups. [Study audit](PAPERS.md) · [Accession and sample groups](STUDY-PAGE-SOURCES.json)

## Measured exposure and outcome inputs

The Pan-UKB scans of MCHC (field 30060, inverse rank-normalized) and hypertension (phecode 401) each contained 28,987,534 variants. We joined on GRCh37 chromosome, position, reference and ALT allele. Pan-UKB reports the effect for the forward-strand ALT allele. The union of exposure associations with P < 5 × 10⁻⁸ in any of the four groups contained 31,447 rows. We removed four sex-chromosome rows, 893 rows with an incomplete set of population P-values and 600 rows with a low-confidence flag or an unavailable exposure estimate. That left 29,950 autosomal variants for ranking. The outcome contained all 31,447 union variants. We applied its high-confidence filter after instrument selection, separately for each selected set. [Pan-UKB file definitions](https://pan.ukbb.broadinstitute.org/docs/per-phenotype-files/index.html) · [Exposure scan](MCHC-PAN-EXPOSURE.json) · [Outcome and cross-release checks](MCHC-RELEASE-COMPARISON.json)

We separately verified the two exposure releases named in P177. The Neale UKB scan contained 25,654 significant variants among 13,791,467 records, with 1,725 explicit undefined P-values. The BBJ archive contained 606,254 marginal association rows inside its fine-mapped regions, yielding 4,702 significant allelic variants. Of the Pan-UKB hits, 24,896 were also significant in Neale UKB, 1,896 in the BBJ release and 1,797 in both. These comparisons use allele-resolved variant identifiers. [Neale scan](MCHC-NEALE-EXPOSURE.json) · [BBJ release](https://humandbs.dbcls.jp/en/research/hum0197/v5)

## Instrument ranking and LD

An independent R calculation reproduced the ordering of all 29,950 combined scores. The largest absolute discrepancies were 5.33 × 10⁻¹⁴ in summed Z and 5.12 × 10⁻¹³ in −log₁₀(P). The 1000 Genomes Phase 3 reference contained 29,334 of the ranked variants. We used 504 East Asian, 661 African and 347 admixed American reference founders. The study did not specify its clumping window. We checked both 10 Mb and 250 kb. [Reference extraction by chromosome](MCHC-LD-PANELS.json) · [1000 Genomes Phase 3](https://www.internationalgenome.org/data-portal/data-collection/phase3/)

| Target LD panel | Window | Java leads | PLINK 1.9 leads in common | PLINK 2 leads in common / total | Monomorphic in reference founders |
|---|---:|---:|---:|---:|---:|
| East Asian | 10 Mb | 1,334 | 1,334 | 1,331 / 1,332 | 1,000 |
| East Asian | 250 kb | 1,461 | 1,461 | 1,457 / 1,460 | 1,000 |
| African | 10 Mb | 414 | 414 | 403 / 407 | 27 |
| African | 250 kb | 511 | 511 | 502 / 508 | 27 |
| Admixed American | 10 Mb | 186 | 186 | 184 / 185 | 2 |
| Admixed American | 250 kb | 284 | 284 | 281 / 282 | 2 |

**Check reference allele counts before fitting.** Java and PLINK 1.9 retained identical index-variant sets in all six comparisons. A marker with only one observed allele in the target founders cannot support a pairwise LD estimate there. The independent check counted called founders and both alleles directly from the BED bytes, then repeated the 10 Mb fits using only polymorphic reference sites. PLINK 2 selected a slightly different set in every comparison. The receipt lists every differing identifier. [Complete clump comparison](MCHC-INSTRUMENT-COMPARISON.json)

## Conditional estimates and sensitivity to the LD reference

The choice of reference markers changed the East Asian estimate. At 10 Mb, 943 selected variants passed exposure and outcome harmonization. The published equations gave β = 0.195 (P = 0.0346). Requiring both alleles to be observed in the East Asian reference founders left 314 usable variants and gave β = 0.0359 (P = 0.801). The original TEMR package gave β = 0.0717 (P = 0.599) and β = 0.0604 (P = 0.750), respectively. Report the convention, the LD reference, the number of usable variants and the sensitivity analysis together. These estimates describe the Pan-UKB benchmark. Exact replication of the four-instrument P177 analysis still requires the authors’ original instrument IDs and inputs. [All target estimates](MCHC-FIT-TARGETS.tsv) · [Study comparison](MCHC-FIT-COMPARISON.json)

Across nine harmonized variant panels and three target populations, all 27 estimates from the published equations matched an independent R calculation within 4.30 × 10⁻¹⁴ for β and 1.58 × 10⁻¹⁴ for P. Computing on the correlation scale recovered four estimates that the earlier build reported as singular. All 27 estimates under the package convention agreed with the original R package within 3.23 × 10⁻⁶ for β and 2.11 × 10⁻¹⁰ for P. The original package supplies a signed likelihood-ratio statistic and P-value. It does not supply a TEMR confidence interval or standard error. [Final package checks](MCHC-FINAL-QUALIFICATION.json) · [Numerical conventions and limits](NATIVE.md)

## Reproduce the benchmark

The reference bundle contains the Pan-UKB exposure and outcome rows, the ranking input, four population BED/BIM/FAM panels and the original BBJ archive. The recipe restores the recorded GCS generation into a new directory. It recreates the earlier build’s six selections and nine fitted panels, then checks the corrected build against those outputs, the independent R equations and the founder counts. [Reference manifest](MCHC-REFERENCES.json) · [Release verification results](MCHC-FINAL-QUALIFICATION.json)

Set the seven environment variables named below to absolute paths. `STAGE` must be a new directory with an existing parent. `REPO` is a checkout containing the benchmark scripts. `OLD_JAR` and `NEW_JAR` identify the pre-correction and corrected qualification binaries, respectively. The corresponding TEMR source changes are `288d0cec` and `2714e76e`. `RSCRIPT` selects R 4.3.2 and `LIBRARY` holds the verified TEMR 0.1.0 installation and its source receipt. `PLINK19` selects the PLINK 1.9 executable. The Linux shell also needs Java, Python 3.11 or later, `gcloud` with read access to the reference object, GNU `sha256sum` and `plink2` on `PATH`. The recorded PLINK 2 release was v2.00a6 AVX2 (23 Nov 2023). [Original TEMR installation](ORIGINAL.md) · [Panel and PLINK versions](MCHC-LD-PANELS.json)

```sh
set -eu
: "${REPO:?set the repository path}" "${STAGE:?set a new benchmark directory}"
: "${OLD_JAR:?set the pre-correction JAR path}" "${NEW_JAR:?set the corrected JAR path}"
: "${RSCRIPT:?set the R 4.3.2 Rscript path}" "${LIBRARY:?set the verified TEMR library path}"
: "${PLINK19:?set the PLINK 1.9 executable path}"
SCRIPTS="$REPO/tools/literature/temr"
command -v plink2 >/dev/null

check_sha256() {
  printf '%s  %s\n' "$1" "$2" | sha256sum --check --status
}
check_sha256 3f48b157e392fb11f722959b83aab3ab1ed2059236d9f93e970ee4d445fee523 "$OLD_JAR"
check_sha256 b31baa4e2b631dceb6cc08f55506514b67e0c6b901b578827b98bede11137970 "$NEW_JAR"
check_sha256 0105040613b5e2d89f634e415b935a7221a1cfb1a6069c119cc06f1282bd9253 "$PLINK19"
mkdir "$STAGE"
gcloud storage cp \
  'gs://fhs-data/joehanes/omicsmatic/references/temr/mchc-hypertension-v1/public-gwas-and-1kg.zip#1796865993745101' \
  "$STAGE/public-gwas-and-1kg.zip"
check_sha256 5d5dd7a1f9b47b931cb5dd6d93eadc38faf478ce953ba59805216190d533cd22 "$STAGE/public-gwas-and-1kg.zip"
python3 -m zipfile -e "$STAGE/public-gwas-and-1kg.zip" "$STAGE"

"$RSCRIPT" "$SCRIPTS/mchc_ranks.R" "$STAGE/ld/selection.tsv" "$STAGE/oracle.tsv"
for target in EAS AFR AMR; do
  for window in 10000 250; do
    python3 "$SCRIPTS/mchc_clump.py" "$OLD_JAR" "$STAGE/ld" "$STAGE/oracle.tsv" \
      "$STAGE/sel-$target-$window" "$target" "$window"
  done
done
python3 "$SCRIPTS/mchc_founders.py" "$STAGE" "$PLINK19" "$STAGE/founder-qc"

fit_panel() {
  python3 "$SCRIPTS/mchc_fit.py" "$OLD_JAR" "$STAGE/pan/hits.tsv" \
    "$STAGE/hypertension/outcome-hits.tsv" "$1" "$RSCRIPT" "$LIBRARY" "$2"
  "$RSCRIPT" "$SCRIPTS/mchc_paper_reference.R" "$2/harmonized.tsv" "$2/paper-reference.tsv"
}
for target in EAS AFR AMR; do
  for window in 10000 250; do
    fit_panel "$STAGE/sel-$target-$window/java/instruments.tsv" "$STAGE/fit-$target-$window"
  done
  fit_panel "$STAGE/founder-qc/$target-10000.tsv" "$STAGE/polymorphic-$target"
done

python3 "$SCRIPTS/mchc_verify_release.py" "$STAGE" "$NEW_JAR" "$RSCRIPT" "$LIBRARY" \
  "$STAGE/final-qualification"
```

The verifier writes `final-qualification/verification.json` on success. It reruns both native conventions on all nine panels and the original TEMR package on the three 10 Mb panels restricted to polymorphic sites. The earlier fits include original TEMR output for all nine. To regenerate the public input subsets, run `mchc_scan.py` for `pan` and `neale`, then `mchc_outcome.py` with their hit files and the original BBJ archive. Run `mchc_ld.py` on the Pan-UKB hit file to rebuild the reference panels.
