# Compare metabolic credible sets with Open Targets GWAS signals

Use `coloc-clpp metabolic` to ask which GWAS signals share posterior mass with an existing metabolic credible set. This native Java operation reads the published Parquet files through the DuckDB driver in the executable JAR. No refitting or individual-level data are required. [R042](https://www.nature.com/articles/s41586-026-10532-5) uses **CLPP > 0.04**. The [P181 FinnGen and xQTL command](../credible-set-clpp.md) retains its separate 0.01 threshold.

> **The GP6 score differs from R042.** The public data give 0.117986 for CRP-XL reactivity. The paper reports 0.15. Both pass the cutoff. Obtain the authors’ exact input rows and calculation before claiming numerical replication.

## Reproduce the lactate comparisons

From the repository root, substitute your executable JAR for `omicsmatic.jar`. Use Python 3.10 or later to [fetch and verify](../../tools/literature/metabolic-clpp/prepare.py) the [28 pinned files](../../tools/literature/metabolic-clpp/sources.tsv) totaling 3,101,590,369 bytes. Allow additional space for results and temporary files.

```sh
python tools/literature/metabolic-clpp/prepare.py --sources sources --download
python tools/literature/metabolic-clpp/prepare.py --sources sources
```

Omit the download step for an existing copy. **Verify the hashes before interpreting results.** Java requires all 25 exact partition names by default and records observed hashes. The Python check establishes that the contents match the originals. Downloaded files can be resumed where supported. Existing files are checked and left in place.

This example compares the ZFPM2, GRK5 and GP6 sets, in that order, against the entire GWAS panel.

```sh
java -jar omicsmatic.jar coloc-clpp metabolic --metabolic sources/UKBB_EUR_fine_mapping_with_meta_EUR_lead_variants.parquet --sets sources/non-overlapping_cs_list.tsv.gz --study-index sources/part-00000-1e42fdda-f476-428f-8a26-2c8b5c9a3b1e-c000.snappy.parquet --open-targets sources/credible_set --trait Lactate --only Lactate_chr8:104569460-106569208_L1,Lactate_chr10:118251144-120250562_L1,Lactate_chr19:54028085-56027610_L1 --out focal
```

The 15 memberships yield 1,238 shared-variant contributions in 292 pairs. Of these, 269 exceed 0.04. For all eligible lactate sets remove `--only` and its list and use a fresh output directory. To examine another trait, use its exact `molecular_trait_id` and omit the lactate IDs.

| Lactate locus | Open Targets endpoint | Shared variants | Calculated CLPP | R042 |
| --- | --- | ---: | ---: | ---: |
| GRK5 | [PAR-1 platelet reactivity](https://www.ebi.ac.uk/gwas/studies/GCST90101811) | 1 | 0.988545 | 0.99 |
| GRK5 | [Thrombin-induced platelet aggregation](https://www.ebi.ac.uk/gwas/studies/GCST010601) | 1 | 0.988545 | 0.99 |
| GP6 | [CRP-XL platelet reactivity](https://www.ebi.ac.uk/gwas/studies/GCST90101810) | 3 | 0.117986 | 0.15 |

The GP6 terms are approximately 0.07462446, 0.02890082 and 0.01446117. All three occur in both Open Targets coverage masks. Using the SuSiE component probability yields 0.117715. Neither sensitivity explains the discrepancy. Check the exact endpoint and study ID before comparing nearby signals.

## Inputs and calculation

- `--metabolic` reads the European [Zenodo fine-mapping table](https://zenodo.org/records/18132538) with `molecular_trait_id`, `cs_id`, `cs_index`, `variant`, `pip` and `alpha1` through `alpha10`. Use full memberships. A table of high-PIP leads omits shared terms.
- `--sets` reads the authors’ [non-overlapping set list](https://github.com/ralf-tambets/EstBB-UKBB-metaanalysis/blob/238fe6707894ed29215994c4413a0a67cc9cc64f/data/fine_mapping/non-overlapping_cs_list.tsv.gz), a plain or gzipped one-column TSV headed `cs_id`. It contains 116,467 unique IDs across traits. See the [selection code](https://github.com/ralf-tambets/EstBB-UKBB-metaanalysis/blob/238fe6707894ed29215994c4413a0a67cc9cc64f/code/explore_finemapped_cs.r#L5-L24). Optional `--only` further restricts this list. Each selected ID must match the trait and component.
- `--open-targets` reads the [25.09 credible_set directory](https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/25.09/output/credible_set/). Only `studyType=gwas` is eligible. `--scope subset` allows a partial directory or single file with an explicit warning. Optional `--study-index` reads the [25.09 study table](https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/25.09/output/study/) to label matching studies.

For each metabolic set and GWAS study locus, match exact GRCh38 `chromosome_position_REF_ALT` strings, preserving allele order. No liftover, strand conversion, allele swapping or proxy substitution occurs. For shared variants sum `pip × posteriorProbability` using decimal arithmetic and no renormalization. Apply the strict cutoff before rounding. Keep separate memberships of the same variant across different sets.

**Probability choice matters.** The [R042 producer](https://github.com/ralf-tambets/EstBB-UKBB-metaanalysis/blob/238fe6707894ed29215994c4413a0a67cc9cc64f/code/fine_mapping/04_finemap_locus.R#L284-L303) exports both marginal and component probabilities. The paper’s exact join script was unavailable. We use the [CLPP dot product](https://platform-docs.opentargets.org/gentropy/colocalisation) with marginal PIP, following [earlier code from the same author](https://github.com/ralf-tambets/coloc/blob/6db437d2297e848adddb3738ff515ce2cd770b1a/bin/clpp_gwas.R#L31-L48). Review the sensitivity columns before interpreting a hit. CLPP does not establish causality and cannot be substituted for coloc PP.H4.

## Read the output

| File | What to check |
| --- | --- |
| `signals.tsv` | Every selected metabolic set, member count, maximum PIP, overlapping pairs and passing pairs. A zero count can reflect limited coverage. |
| `pairs.tsv` | One row per overlapping pair. `alpha_clpp` uses the component indexed by L1–L10. `clpp95` and `clpp99` restrict only the GWAS members to the corresponding flags. `passes` and `alpha_passes` apply the strict threshold separately. |
| `contributions.tsv` | Shared variants, the three probabilities, coverage flags and individual products. |
| `studies.tsv` | Original trait labels and PMIDs when the optional index is supplied. |
| `sources.tsv`, `manifest.yaml` | Observed input sizes and hashes, scope, selection and aggregate counts. |

**Read `analysis-status.json` and `WARNINGS.md` before using a result.** On **SKIP3**, supply missing partitions, files or the executable JAR with DuckDB and its native library. On **FAIL2**, correct the reported schema, IDs, duplicate members, invalid probabilities or release files. Use a new output directory on retry. Treat partial or failed outputs as unusable for full-release claims.

## Independent check

The [Python verifier](../../tools/literature/metabolic-clpp/check.py) checks hashes, extracts the original nested rows independently and verifies every individual product and study annotation. [Base R](../../tools/literature/metabolic-clpp/verify.R) rematches the variants, compares all four scores within 1 × 10⁻¹² and checks both strict threshold decisions. For the full check we used Python 3.14 with DuckDB 1.5.5, Java 21 and R 4.6.1. The verifier sets a 6 GiB Java heap limit. A 1 GiB heap filled during the full lactate run. Allow extra memory for Python, R and DuckDB, and several GiB of disk space beyond the inputs. Keep Java and Rscript on PATH or set `--java` and `--rscript`.

```sh
python tools/literature/metabolic-clpp/check.py --sources sources --jar omicsmatic.jar --out verification
```

Review `verification/comparison.json` alongside `verification/results/`. The full lactate check covers 108 sets with 6,424 members. Of these sets, 105 share variants with GWAS loci and 83 have a passing pair. Across 8,325 studies, 8,493 of 17,342 overlapping pairs pass. Ten decisions change under component weights. Inspect both columns when following up a hit.

One large set, `Lactate_chr17:45007207-47006317_L1`, accounts for 2,593,965 of the 2,795,899 variant contributions. These contributions repeat variant memberships across different studies or signals. The pair counts measure overlap in this release and do not estimate the number of independent biological mechanisms.
