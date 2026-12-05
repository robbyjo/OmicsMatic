# isoTWAS stagewise testing

Use `isotwas stagewise` for gene screening and transcript confirmation after nominal isoform association testing. It accepts the output of `isotwas burden` and the matching fields from the P108 supplemental workbooks. One study invocation represents one tissue and trait. Mixing traits changes the number of screened genes, the FDR adjustment and the confirmation threshold. [Study methods and inputs](STUDY-ROLES.md) · [Burden test](NATIVE.md)

```text
omicsmatic isotwas stagewise --input associations.tsv.gz --workflow p108-fdr --out new-study-result
omicsmatic isotwas stagewise --input associations.tsv --workflow components --mode Z --alpha 0.05 --out new-components
```

Use a plain or gzip-compressed tab-delimited file. Both workflows require `Gene` and either `Transcript` or `Feature`. The default `components` workflow reads the column named by `--mode P|Z`. For Z scores it calculates two-sided P values as 2Φ(−|Z|). `p108-fdr` requires nominal `P` and uses the paper's α₁ = 0.05. Supply the original `permute.P` or `Permutation P` column to obtain the final study selection flag.

## The two release functions

- `p_screen` passes a gene's vector of transcript P values to ACAT with equal weights. The Java command uses the project's checked ACAT 0.91 implementation, the minimum release listed in isoTWAS 1.0.0. Exact zero or one generates an original warning. Both extremes in a single gene cause the original function to stop. Inspect `WARNINGS.md` if extreme probabilities occur. A very small positive P may overflow the original transform. The command retains its raw ACAT result and reports the diagnostic. [isoTWAS p_screen](https://github.com/bhattacharya-a-bt/isotwas/blob/f9563cd9018129f1e1c5548570968d1d18066977/R/p_screen.R) · [ACAT 0.91](https://github.com/yaowuliu/ACAT/blob/e737d7d188ba6731800c5e6971539ca6a3888405/R/ACAT.R)
- `p_confirm` sorts the gene's P values in ascending order. For n ≥ 2 its multipliers are n−1, n−1, n−2, …, 1. It caps each product at one, takes the cumulative maximum, restores the original positions and sets values strictly greater than α to one. Equality to α is retained. A singleton's multiplier and confirmation result are zero, even for nominal P = 1. [isoTWAS p_confirm](https://github.com/bhattacharya-a-bt/isotwas/blob/f9563cd9018129f1e1c5548570968d1d18066977/R/p_confirm.R)

## The P108 tissue–trait procedure

The adult and developmental main analysis loops compute one ACAT P per eligible gene. They apply R's `p.adjust(method="fdr")` to the complete G-gene family. R is the number of genes with adjusted screening P strictly less than 0.05. They use α₂ = R × 0.05 / G for confirmation and set confirmation P to one for every gene that missed the screening threshold. A final discovery requires the adjusted screen to pass, confirmation P < α₂ and permutation P < 0.05. A confirmation P equal to α₂ survives the package's truncation and still misses the study's strict final test. The later developmental script block using Bonferroni is a separate spliTWAS comparison. [Adult analysis, lines 118–177](https://github.com/bhattacharya-a-bt/isotwas_manu_scripts/blob/c0e9da9da1ac5a26ccccfd5839245c8ab05e2e8c/Real%20Data/Association%20Testing/ScreenConfirm_Adult.R#L118-L177) · [Developing cortex, lines 118–177](https://github.com/bhattacharya-a-bt/isotwas_manu_scripts/blob/c0e9da9da1ac5a26ccccfd5839245c8ab05e2e8c/Real%20Data/Association%20Testing/ScreenConfirm_Developmental.R#L118-L177)

**Prepare the full testing family.** The original scripts discarded incomplete nominal rows, sorted descending by |Z|, kept the first occurrence of each transcript and removed nonfinite Z. They joined gene coordinates and excluded genes on chromosome 6 with start < 35,000,000 and end > 27,000,000. The study workflow expects the caller to supply these eligible rows. Duplicate transcript identifiers, missing P values and invalid permutation P values produce a failed transaction with an actionable message. The standalone component workflow accepts repeated transcript labels and preserves their positions. [Preparation for the published workbooks](../../../tools/literature/isotwas/prepare_stagewise.py)

## Result files

| File | Fields and interpretation |
| --- | --- |
| `genes.tsv` | One row per gene in first-appearance order. It contains the transcript count, raw ACAT P, BH-adjusted screening P, screening decision and confirmation α. The standalone components write `NA` for the across-gene adjustment and gate. |
| `transcripts.tsv` | One row per input row in its original order, including nominal P and confirmation P. `P108.Selected` gives the final three-part study decision when the permutation column is supplied in study mode. Other runs write `NA` in that field. |
| `manifest.yaml` | Records the version, command options, input/output hashes and row counts. An input failure records its reason in `WARNINGS.md` and omits the scientific tables. |

## Original R comparisons

The independent driver sources the two archived isoTWAS 1.0.0 functions and loads ACAT 0.91. It checks screening and confirmation statistics, threshold handling, the original identifiers and their order, the gene gates and all final selections. The release vignette supplies three human models and ten transcripts. Supplementary Data 11 and 13 supply the complete published raw association worksheets for fifteen traits in each cortex dataset. The comparison uses the worksheet's published numeric precision and coordinates, and evaluates both engines on exactly the same eligible rows. Reproducing upstream expression-model training, reconstructing pre-publication precision or regenerating fine mapping requires separate inputs. [Original comparison driver](../../../tools/literature/isotwas/compare_stagewise.py) · [Direct R script](../../../tools/literature/isotwas/original_stagewise.R) · [Technical comparison](STAGEWISE-COMPARISON.json) · [Developing-cortex workbook restore](DEVELOPMENTAL-REFERENCE.json)

The two engines agreed on all screening gates and final selections across 460,337 gene rows and 1,498,428 transcript rows. The largest absolute numeric difference was 5.55 × 10⁻¹⁶. The authors’ additional worksheet-export rule reconciled the adult gene–trait count by omitting the single passing panic-disorder transcript. Both tissue-specific gene–trait counts matched the paper after export. The published combined cross-tissue counts remain unresolved. The source and workbook comparison records which published selections could be checked. [Published selected tables](SELECTED-TABLES.md)
