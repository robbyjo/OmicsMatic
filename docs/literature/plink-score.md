# Apply PRS-CS weights to dosages in Java or PLINK 2

**Use per-allele posterior effects for A1.** Confirm the genome build, strand, training and target population, and any overlap exclusions before scoring. The six columns cannot identify standardized-genotype effects. Never submit those as per-allele effects. Protect the output directories as study data. They contain sample IDs, scores, commands and file paths.

## Study choices

| Source | Operation covered | Choices requiring study information |
| --- | --- | --- |
| [P114 · schizophrenia](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649597/) | Apply [PRS-CS](https://github.com/getian107/PRScs#output) weights by chromosome, exclude ambiguous SNPs and the MHC, sum autosomes 1–22, then standardize. | Supply the matching chr6 interval and genome build, target subjects outside discovery, harmonized weights and panel. The reported method leaves the missingness policy, SD divisor and exact PLINK 2 build open. |
| [P088 · dilated cardiomyopathy](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631763/) | Score target participants, remove the effects of ten ancestry PCs by ordinary least squares, then standardize the residuals. | Supply the original participant set and ten PC columns. Review allele handling and missingness before interpreting scores. |
| [P150 · metabolic syndrome](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549047/) | Sum the posterior effects multiplied by effect-allele dosages. Use a separate model ID and plan for each score. | Supply the UKB-excluded model corresponding to the selected component or factor. Subsequent regressions are separate analyses. |

These operations start with estimated posterior effects. Weight fitting, ancestry inference, disease prediction and replication of participant-level results are outside this check. Resolve allele coding and population differences explicitly. An identical model ID is a user declaration and cannot establish shared training provenance.

## Native Java scoring

Use the Java engine for one diploid autosome with VCF DS or GP or layout-2 BGEN. No PLINK installation is required for this route. The original adapter remains the default. Use the original route for PGEN input or pedigree-aware allele frequencies.

```sh
java -jar omicsmatic.jar plink-tools --task dosage --operation score --engine native \
  --vcf chr6.vcf --dosage DS --weights chr6.txt --chromosome 6 --model-id demo \
  --missing omit --absent fail --ambiguous drop --mhc 200-300 --out chr6-native
```

This runs on the synthetic example below. Its interval is for the example only. For GP change the dosage selector to `--dosage GP`. For BGEN replace the two VCF options with `--bgen chr6.bgen --ref-mode ref-first` or `ref-last` according to the allele order. Supply `--sample chr6.sample` when using Oxford IDs. Confirm the genome build and effect scale first.

**Inspect `WARNINGS.md` and the two audits before interpreting scores.** Check `weight-audit.tsv` for missing IDs, allele orientation and exclusions. Check `score-dosages.tsv` for observed counts, absent genotypes and imputation per marker. The [dosage readers](plink-dosage-native.md) preserve fractional genotypes on a 1/16,384 grid. When A1 is REF the scorer uses two minus ALT dosage. A missing VCF field can fall back to a called GT. An explicit zero-mass GP triple remains missing.

* `--missing omit` skips each unobserved call. A sample with no observed alleles has zero sum, zero denominator and undefined average. Do not interpret that zero as genetic evidence.
* `--missing mean` requires at least 50 samples treated as founders. The per-marker fill is the mean observed A1 dosage, or one copy when every genotype at that marker is missing. The latter raises a warning. Native scoring rejects Oxford parent columns for this policy. Use PLINK 2 to account for pedigree information.
* The named dosage sum and allele count cover observed calls only. Imputed calls contribute to the weighted sum and denominator. The Java engine retains double precision with compensated summation. PLINK prints rounded sums. A mixed-engine combination records a warning. Use a single engine throughout a close numerical comparison.

Both engines produce compatible chromosome directories. The native manifest records `engine: java` and `score_engine: java-dosage-v1`. Native scoring reads one genotype vector at a time. Allow heap space for the panel identifiers and the full weight table for one chromosome in either engine. Keep each complete result directory for `score-combine`.

## 1. Score one chromosome

For the default adapter use the [locked Windows PLINK 2 installation and panel formats](plink-dosage.md). In a permitted environment, install only once in a fresh private directory.

```text
python tools/literature/install_plink.py --home PRIVATE_HOME --allow-install --allow-download
```

Prepare one headerless [PRS-CS output](https://github.com/getian107/PRScs#output) file per autosome. Each row has chromosome, variant ID, position, A1, A2 and a signed posterior effect per copy of A1. Separate fields with spaces or tabs. Plain files and gzip files ending in `.gz` are accepted. For example, the first row below scores the A allele.

```text
6 v199 199 A G 0.5
6 v200 200 T G 1.5
6 v300 300 C T 3.5
6 v301 301 T C -0.25
6 v302 302 A T 0.5
```

Save the five weight rows as `chr6.txt` in a fresh directory. This optional Python 3 example creates the matching VCF with 64 synthetic people. It uses no downloads or additional libraries.

```python
from pathlib import Path

def field(d):
    if d is None:
        return "./.:."
    return ("0/0", "0/1", "1/1")[round(d)] + ":" + str(d)

a = [None if i % 8 == 0 else (i % 5) * .5 for i in range(64)]
b = [None if i % 6 == 0 else (i % 3) * .75 for i in range(64)]
records = [(199, "A", "G", a), (200, "G", "T", a), (300, "T", "C", b),
           (301, "C", "T", b), (302, "T", "A", b)]
with Path("chr6.vcf").open("x", encoding="ascii", newline="\n") as v:
    print("##fileformat=VCFv4.2", "##contig=<ID=6>", sep="\n", file=v)
    print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', file=v)
    print('##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dosage">', file=v)
    print(*"#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split(),
          *(f"S{i+1}" for i in range(64)), sep="\t", file=v)
    for pos, ref, alt, ds in records:
        print(6, pos, f"v{pos}", ref, alt, ".", "PASS", ".", "GT:DS",
              *map(field, ds), sep="\t", file=v)
```

This example uses **synthetic positions and a synthetic exclusion interval**. Replace all values for a real panel. Select a new output path for each run.

```text
java -jar omicsmatic.jar plink-tools --task dosage --operation score --vcf chr6.vcf --dosage DS --home PRIVATE_HOME --weights chr6.txt --chromosome 6 --model-id demo --missing omit --absent fail --ambiguous drop --mhc 200-300 --out chr6-omit --no-log --no-config
```

* `--chromosome` accepts 1 through 22. Every weight must be on this chromosome. Use a unique model name across analyses, with the **same** name for its chromosome parts.
* Check both alleles and position for every matching marker. Reversing REF and ALT relative to A1 and A2 is allowed. The software never flips strands. `--absent fail` stops on any missing ID. `--absent skip` records missing IDs. Conflicting alleles, positions, repeated or missing IDs in malformed records and empty selections fail.
* `--ambiguous drop` removes A/T and C/G SNPs in either order. `keep` requires prior strand verification. `--mhc START-END` removes positions in the closed interval on chromosome 6. Carry the same option on every chromosome. Use `none` for no interval. In the example only v199 and v301 survive when all IDs and alleles match.
* `--missing omit` uses PLINK's `no-mean-imputation`. The denominator counts observed alleles. `--missing mean` lets PLINK estimate frequencies on the supplied panel and impute missing calls. Its denominator includes both alleles per variant. This profile does not override PLINK's minimum-sample safeguard. Check ancestry and founder counts. A missing dosage can fall back to a genotype during import.
* For alternatives to `--vcf FILE --dosage DS`, use `--dosage GP` with a matching VCF, `--pfile PREFIX` or `--bgen FILE --ref-mode ref-first|ref-last` with optional `--sample FILE`. Confirm retained dosages and sample IDs. Use unique FID/IID pairs without nonzero SID. An absent FID is represented by 0.

Inspect `weight-audit.tsv` for every submitted row, `weights.tsv` for the signed coefficients used for scoring, and the [score report](https://www.cog-genomics.org/plink/2.0/formats#sscore) in `result.sscore`. The command checks the marker set in `result.sscore.vars`, the PSAM order, diploid counts and the relationship between averages and sums. Keep the complete result directory including `score-part.tsv`, `analysis-status.json` and `manifest.yaml`.

## 2. Sum chromosome scores and choose the standardization

Create a tab-separated `parts.tsv` plan with paths relative to its location or absolute paths. For a diagnostic subset the example contains only the previous run.

```text
CHR	DIRECTORY
6	chr6-omit
```

```text
java -jar omicsmatic.jar plink-tools --task dosage --operation score-combine --parts parts.tsv --scope subset --standardize sample --out combined --no-log --no-config
```

In this example, three participants have no observed dosage on the two retained markers. Their Z values should be `NA`. To compare with mean imputation, change `--missing omit` to `--missing mean`, choose a different output directory and update the plan.

**For genome-wide scoring, supply all 22 rows and use `--scope autosomes`.** A subset can contain 1–21 autosomes. Java validates completed parts and their recorded file hashes, checks the model and selection policies, rejects repeated scored IDs, and joins participants by FID and IID. Sample order may differ. Every chromosome must contain the same participants. The output follows the first chromosome in numeric order. Check `chromosomes.tsv` to trace the inputs. Combination needs no PLINK installation.

Use the **sum** column in [PLINK 2 scoring](https://www.cog-genomics.org/plink/2.0/score). Java adds the reported `BETA_SUM` values in chromosome order with compensated summation. Adding chromosome averages would reweight the variants. PLINK rounds individual chromosome reports, so the sum can differ slightly from a single call over all markers. In `scores.tsv`, review ALLELE_CT and DENOM alongside BETA_SUM. Unequal coverage can affect interpretation. With omission, zero DENOM preserves PLINK's reported zero sum and yields Z of NA. Standardization excludes those rows. Mean-imputed scores with zero observed alleles carry a warning.

* `--standardize none` retains raw scores and leaves Z as NA.
* `sample` and `population` subtract the eligible mean and divide by SD using n−1 or n, respectively. Constant or insufficient scores fail when standardizing.
* For P088 add `--pcs pcs.tsv` and choose the SD convention. Supply a complete tab-separated file with FID, IID and PC1 through PC10 for that study. The general operation accepts 1–30 consecutive PC columns. It requires exact participant agreement and positive DENOM throughout. Raw outputs keep Z as NA. The fit includes an intercept. Read `coefficients.tsv` and `adjusted.tsv` for slopes, residuals and standardized residuals. Check conditioning and participant inclusion if the fit fails.

## Warnings and verification

**Check the exit code, analysis-status.json and WARNINGS.md before using scores.** Exit 3 skips missing prerequisites. Restore the exact input files or install a permitted locked runtime and rerun in a new directory. Exit 2 rejects invalid input, unsupported options, failed fits, altered reports and existing destinations. Check the named issue and PLINK logs. Never edit a receipt to force agreement. A completed run with warnings requires reviewing the affected chromosome directories and missing calls.

[Run the comparison](../../tools/literature/plink_dosage/check_score.py) with Python 3 and the original [public validation VCF](popscle/REFERENCE-GCS.json) called `author.vcf.gz`. It accepts the pinned file only and downloads nothing.

```text
python -B tools/literature/plink_dosage/check_score.py --java JAVA_EXE --jar omicsmatic.jar --home PRIVATE_HOME --vcf author.vcf.gz --report NEW.json
```

The control uses 32 people and 32 SNPs per autosome, synthetic positive and negative effects on both REF and ALT, rotated sample order and ten synthetic covariates. All 704 per-person chromosome reports matched direct PLINK 2 output, covering 22,528 dosages. The verifier checks the printed dosage total at three decimal places and scores at six significant digits, then compares the combined sums, Z scores and PC fit to independent calculations. These are software checks on public inputs. They establish no individual disease risk.

### Reproduce the native comparison

The [synthetic checks](plink-dosage-native/SCORE-CHECKS.json) use 64 samples on chromosomes 1 and 6, both missingness policies, both A1 orientations, VCF DS and GP, and BGEN in both allele orders. They compare 1,024 chromosome scores with a separate direct PLINK 2 call and check 512 combined sample totals and 256 adapter scores. The dosage comparison allows half a unit in the third decimal place and a small floating-point tolerance. The score comparison accounts for six significant digits in the reference output. These checks do not validate an individual study’s training model or participants.

With Python 3.11 or newer and the locked Windows installation, choose a fresh working directory and report filename. The command creates synthetic inputs and temporary reports under `--work`. Leave the reference check skipped if that installation is unavailable.

```sh
python -B tools/literature/plink_dosage/check_native_score.py --java JAVA_EXE --jar omicsmatic.jar --home PRIVATE_HOME --work NEW_DIR --out check.json
```
