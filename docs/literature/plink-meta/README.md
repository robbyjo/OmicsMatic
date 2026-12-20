# Fixed and random effects with PLINK 1.9

The [P072 Parkinson’s disease study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10786718/) used PLINK for inverse-variance meta-analysis alongside other methods. The [authors’ log](https://github.com/GP2code/GP2-Multiancestry-metaGWAS/blob/ae0351c1db793577e185a5244a0bd2c74878a32f/PT1.Meta-analysis/PD_MAMA.PT2.Meta-Analysis.md#L1122-L1141) records the 19 October 2020 build and seven input files. A [second command](https://github.com/GP2code/GP2-Multiancestry-metaGWAS/blob/ae0351c1db793577e185a5244a0bd2c74878a32f/PT1.Meta-analysis/PD_MAMA.PT2.Meta-Analysis.md#L1269-L1287) used four inputs. Both used `qt` to pool signed coefficients. Use this Java command for that operation. For ancestry meta-regression see [MR-MEGA](../MRMEGA_INTEGRATION.md).

## Run with your data

Create a tab-separated `studies.tsv` listing independent cohorts. Relative paths resolve from the manifest's directory. Each study needs a distinct file and a short unique label.

```tsv
study	file
BBJ	BBJ.tsv
EUR	EUR.tsv
```

```sh
java -jar omicsmatic.jar plink-meta --manifest studies.tsv --profile 1.90b6.21 --layout p072 --effect qt --study true --out pooled
```

Use the path to your actual JAR and a new output directory. No external PLINK installation is needed. Supply whitespace-delimited files, optionally ending in `.gz`. Include unique column names in any order. The two layouts are

| Layout | Chromosome | Position | ID | Effect allele | Other allele | Estimate | Standard error |
|---|---|---|---|---|---|---|---|
| p072 (default) | CHROMOSOME | POSITION | MARKERNAME | EA | NEA | BETA | SE |
| plink | CHR | BP | SNP | A1 | A2 | BETA | SE |

Choose `qt` (default) for coefficients, `logscale` for log odds or `or` for odds ratios in an `OR` column in place of `BETA`. Both odds modes need log-scale SE and report odds ratios. Use positive 1-based positions on numeric autosomes 1 through 22, one assembly and consistent strands. Harmonize definitions, allele encodings and phenotype units beforehand. Remove overlapping samples before pooling. The operation has no overlap correction, strand inference, liftover or weighted-Z mode.

**Check the profile before interpreting results.** Select it explicitly. Behavior below is scoped to mapped, biallelic inputs and the cases tested with these [PLINK executables](https://www.cog-genomics.org/plink/1.9/postproc#meta_analysis).

| Profile | Matching key | Repeated row within a study |
|---|---|---|
| [1.90b6.21](https://s3.amazonaws.com/plink1-assets/plink_win64_20201019.zip) | ID | First occurrence claims the ID even when rejected |
| [1.9.0](https://s3.amazonaws.com/plink1-assets/plink_win64_20260927.zip) | ID | Same first-occurrence rule |
| [1.9.2](https://github.com/chrchang/plink-ng/releases/download/v1.9.2/plink_win64.zip) | Chromosome, position, ID | A later valid row can replace a rejected first occurrence |

The first usable row anchors the allele pair and position. A reversed pair negates the coefficient. Other pairs are excluded. The older profiles can combine different positions under a shared ID. **Inspect each POSITION_CONFLICT before downstream analysis.** Check the assembly and harmonize IDs, then rerun if needed. Results follow the sorting key, with study order and original line number resolving ties. Set `--chunk-rows` to limit the sort batch size. Allow space for temporary runs.

## Read results and warnings

- **meta.tsv** contains the allele pair, N (contributing studies), fixed and random effects, and two-sided P and P(R). Each fixed weight is the reciprocal of the squared SE. The DerSimonian–Laird variance estimate is bounded below by zero. Random weights use the sum of within-study variance and that estimate. Q is the heterogeneity probability, I is I-squared in percent. Extra fields give SE, SE(R), Z, Z(R), the raw Cochran statistic Q_STAT and TAU2 on the coefficient scale. Java retains double precision. See the [1.9.0](https://github.com/chrchang/plink-ng/blob/665f8a68ffe9f7870c5b1888b2bed44304325aa7/1.9/plink_misc.c#L6443-L6516) and [1.9.2](https://github.com/chrchang/plink-ng/blob/ae21c25bf05f660438c03eed2ed69d3bfe09daf4/1.9/plink_misc.c#L6561-L6634) calculations.
- `--study true` adds aligned effects F0, F1 and subsequent studies in manifest order. An absent effect is NA. `--report-all true` includes singletons with NA heterogeneity. Both options default to false.
- **issues.tsv** records study, original line, ID, coordinates and reason. BAD_ES, BAD_SE, ALLELE_MISMATCH and DUPLICATE remove the row. POSITION_CONFLICT records a retained row. **manifest.yaml** includes study order, file hashes, counts, profile and output hashes. Review **WARNINGS.md** and **analysis-status.json**.
- **SKIP3** means a required file was unavailable. Restore it and rerun in a fresh directory. **FAIL2** requires correction of settings or inputs. For example, zero SE led to undefined estimates in the 2020 control. Java stops on that input for this profile. Later profiles reject the row. With no reportable variants, check overlap and the indicated rejection counts. Failed and skipped runs withhold result tables.

## Independent checks and limits

**The published SE calculation remains unresolved.** [Supplementary Table 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC10786718.1/41588_2023_1584_MOESM4_ESM.xlsx) contains 152 evaluable random-effects entries. Reconstructing SE as |beta| divided by |inverse normal CDF(P/2)| disagreed with all 152 beyond the input rounding intervals. The largest absolute difference was 0.00249044 at worksheet row 111. The [saved helper](https://github.com/GP2code/GP2-Multiancestry-metaGWAS/blob/ae0351c1db793577e185a5244a0bd2c74878a32f/PT1.Meta-analysis/PD_MAMA.PT2.Meta-Analysis.md#L426-L433) assigns Z to one table and reads from another. Using P without halving it was compatible with rounding at all 152 entries. That diagnostic cannot establish how the workbook was generated. Retain the reported values and seek the original intermediate tables before interpreting the difference.

The original cohort files were unavailable. Independent controls used public [BBJ](https://humandbs.dbcls.jp/files/hum0197/Dictfile_BBJ.html) and [European](https://humandbs.dbcls.jp/files/hum0197/Dictfile_EUR.html) Parkinson summary statistics. The verified archive prefixes extend past 10 Mb. In the observed chromosome 1 interval from 1 through 10,000,000, the two inputs contributed 39,953 and 65,778 single-nucleotide markers. All 22,945 shared markers agreed with all three executables at their printed precision, including both study effects. There were no reversals in this intersection. Nine additional cases across profiles and effect modes checked swaps, missingness, mismatches, duplicate handling, invalid statistics, conflicting positions, singleton output and gzip. These checks establish agreement for supplied inputs. They cannot reproduce the authors' seven- or four-input analyses or establish the contents of unread archive suffixes.

### Repeat the checks

Use the [three standard-library scripts](../../../tools/literature/plink-meta) with Python 3.11 or later. Only the comparison requires the three Windows executables. Supply absolute paths to the named builds. The scripts validate input digests. Keep all downloaded inputs and binaries outside Git. In a fresh working directory, set `tools` to the absolute path to that script directory. Use a server that honors HTTP byte ranges.

```sh
mkdir source
curl -fL --range 0-16777215 -o source/BBJ.prefix https://humandbs.dbcls.jp/files/hum0197/hum0197.v3.BBJ.PD.v1.zip
curl -fL --range 0-16777215 -o source/EUR.prefix https://humandbs.dbcls.jp/files/hum0197/hum0197.v3.EUR.PD.v1.zip
curl -fL -o source/analysis.md https://raw.githubusercontent.com/GP2code/GP2-Multiancestry-metaGWAS/ae0351c1db793577e185a5244a0bd2c74878a32f/PT1.Meta-analysis/PD_MAMA.PT2.Meta-Analysis.md
curl -fL -o source/PMC10786718.1.xml https://pmc-oa-opendata.s3.amazonaws.com/PMC10786718.1/PMC10786718.1.xml
curl -fL -o source/41588_2023_1584_MOESM4_ESM.xlsx https://pmc-oa-opendata.s3.amazonaws.com/PMC10786718.1/41588_2023_1584_MOESM4_ESM.xlsx
python "$tools/study.py" source study.json
python "$tools/cohorts.py" source cohorts
python "$tools/compare.py" --java "$JAVA" --jar "$JAR" --old "$PLINK_2020" --sep "$PLINK_190" --dec "$PLINK_192" --data cohorts --out check
```

Set the executable and JAR variables to local file paths before comparison. Expect `VERIFIED_WITH_DISCREPANCIES` for the study audit. Read the row-level differences in `study.json` separately from `check/comparison.json`. If an original executable is unavailable, skip that comparison and retain its pending status.
