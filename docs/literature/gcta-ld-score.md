# GCTA LD scores from PLINK hard calls

Use `gcta-tools` with `engine` set to `native` to calculate additive LD scores in Java. Each row describes how strongly a marker correlates with its neighbors. The inputs are an ordered, autosomal, SNP-major BED panel with matching BIM and FAM files. No GCTA installation is required for native scoring or verification.

**Check the reference population first.** Changing the samples, ancestry, marker set, sample count or marker order can change the score. Check the genome build, relatedness and genotype quality before running. Record how the panel was prepared. The program never selects an ancestry or applies a quality filter on your behalf.

## Run and verify

Save this as `request.json` beside the three files. Replace the example file names and preparation note. Use a new output directory for each run.

```json
{
  "schema_version": 1,
  "mode": "RUN",
  "profile": "GCTA-1.94.1",
  "engine": "native",
  "model": "LD_SCORE",
  "genotypes": {"bed": "panel.bed", "bim": "panel.bim", "fam": "panel.fam"},
  "preparation_note": "European 1000 Genomes HM3 example on chromosomes 21 and 22, 503 samples",
  "ld_window_kb": 1000,
  "ld_adjusted": true,
  "ld_rsq_cutoff": 0,
  "maximum_native_cells": 20000000,
  "maximum_work": 40000000000,
  "out": "ld-fit"
}
```

```sh
java -jar omicsmatic-0.4.1.jar gcta-tools --request request.json
java -jar omicsmatic-0.4.1.jar gcta-tools --verify ld-fit
```

Use `LD_SCORE_REGION` with `"ld_region_kb": 200` for regional averages. Set `"extract": "ids.txt"` for a subset of markers, one unique BIM ID per line. Each must occur in the panel. The retained rows stay in BIM order. Extraction changes both the block boundaries and the set of potential neighbors.

The workflow defaults are 1,000 kb, no adjustment, cutoff zero and a regional width of 200 kb. Supply the window explicitly when comparing with standalone GCTA, whose default is 10,000 kb. The workflow supports 1–20,000 kb for the LD window and integer regional widths of at least 10 kb. It truncates the window in base pairs. Adjusted runs require at least three samples. [GCTA 1.94.1 options](https://github.com/JianYang-Lab/GCTA/blob/6da64e9d8be838d01c34efb974e69c72e861f4c2/main/option.cpp#L507-L566)

## Read the results

Open `WARNINGS.md` and confirm `results_admitted` in `analysis-status.json`. Native verification recalculates the entire `worker/result.score.ld` table and `worker/ld-metrics.json` from the captured files. The hashes provide integrity checks. Keep the original inputs and record of their origin.

| Field | Interpretation |
| --- | --- |
| `MAF`, or `freq` for regional output | Folded minor allele frequency in ordinary output. Regional output reports BIM A1 frequency, which can exceed 0.5. |
| `snp_num` | Number of qualifying other markers. Zero correlations count at zero cutoff. |
| `mean_rsq` | Mean of the included values. With adjustment, each raw squared correlation q contributes q − (1 − q)/(n − 2) using all n samples. Negative values are retained. |
| `max_rsq` | Raw maximum within the primary block. A shifted block can increase it only when at least one neighbor there passes the raw cutoff. |
| `ldscore` or `ldscore_SNP` | One plus the sum of qualifying contributions. Without neighbors this equals one. |
| `ldscore_region` | Regional average after the second, overlapping pass. Regions skipped in both passes retain zero. |

The program centers A1 counts using observed calls and applies the additive variance scale. Missing calls contribute zero after centering. All-missing and invariant columns have zero correlation. At zero cutoff these pairs still contribute to adjustment. Check `missing_calls`, `zero_norm_markers`, `without_neighbors` and `negative_means`. [GCTA genotype handling](https://github.com/JianYang-Lab/GCTA/blob/6da64e9d8be838d01c34efb974e69c72e861f4c2/main/data.cpp#L2040-L2112)

**A window controls overlapping blocks.** The primary pass uses inclusive blocks of at least three markers, with special handling for terminal markers, gaps over 1 Mb and short tails. The shifted pass adds pairs between adjacent block halves. A pair can span a gap. No extra distance filter is applied. Regional smoothing uses an integer mean segment size from a physical-width pass, then averages scores by marker blocks and blends the overlapping means. [Per-marker calculation](https://github.com/JianYang-Lab/GCTA/blob/6da64e9d8be838d01c34efb974e69c72e861f4c2/main/ld.cpp#L273-L444) · [Regional calculation](https://github.com/JianYang-Lab/GCTA/blob/6da64e9d8be838d01c34efb974e69c72e861f4c2/main/ld.cpp#L744-L905)

**Review chromosome boundaries.** The original regional smoothing can combine chromosomes, even though the pairwise correlations stay within chromosomes. The native workflow counts affected segments in `cross_chromosome_regions` and warns when the count is positive. Run separately by chromosome for chromosome-specific smoothing and document the changed analysis.

Java computes products of float genotype values, sums them in a fixed order with double precision, and retains float dot products and squared correlations. The cutoff applies to raw squared correlations before adjustment. Upstream matrix libraries and six-significant-digit output can differ numerically. At a positive cutoff, check `near_cutoff_pairs` and compare counts against the target build for borderline cases. Java exports unrounded values.

**Original GCTA can print a maximum r² of 1.00001.** This occurred on 40 rows of the public Windows comparison. The adapter preserves the source file, reports the count in `original_max_rsq_above_one` and warns in `WARNINGS.md`. Check the genotypes and numerical precision before treating a correlation as perfect. The exception applies only to that exact original export. Other values above the usual 1.000001 limit fail validation, and the native limit is unchanged.

## Warnings and recovery

- **SKIP3** means the dependent analysis was skipped. Restore missing input files. For `engine: original`, supply the exact permitted GCTA 1.94.1 runtime via `runtime`. If installation is forbidden, leave the analysis skipped. No automatic fallback runs.
- **FAIL2** means no complete result was admitted. Check the reported cause, inputs and limits. Preserve diagnostics and rerun into a new directory. Use sorted chromosomes and nondecreasing 32-bit positions. A regional request needs a segment with at least three markers.
- The native defaults permit five million genotype cells and two billion work units. Cells equal samples times retained markers. Work counts those cells plus samples times visited marker pairs per fit. Size the heap for the float panel and metadata, and budget for verification. Blocks above 10,000 markers need the original split-block implementation. Dominance, multiple annotation sets and regional input from a previously scored text file are outside this profile.

## Study interpretation and independent checks

[P245](https://pmc.ncbi.nlm.nih.gov/articles/PMC11267529/) used in-sample UK Biobank scores for LD quartiles crossed with two frequency bins split at 5%. The software list identifies GCTA 1.94.1. Confirm the window, adjustment, cutoff, cohort, variant filters and quartile conventions before reconstructing annotations. The GENIE fits and separate LDSC comparison require their own inputs.

[R023](https://pmc.ncbi.nlm.nih.gov/articles/PMC7619614/) reports `--ld-score` with `--ld-score-adj` at 1,000 kb in 503 European 1000 Genomes samples in the selection methods. The family mixed-model version belongs to a separate step. The [public GSA-MiXeR benchmark](gsa-mixer/ORIGINAL.md) matches the sample count and population description on chromosomes 21 and 22. The panel is a method check. The study's complete reference roster, marker selections and downstream matching were not reproduced.

The [comparison report](gcta-ld-score/RESULTS.json) covers eight archived runs from Windows and Linux, four additional Windows cases with missing calls, invariant sites and gaps, and one fresh Windows comparison on 34,958 public markers. Every comparison checks exact row identities, order and neighbor counts. For each numeric value the tolerance is 0.00001 times the greater of one and the absolute reference value.

To repeat the comparison, use Python 3.11 or later, the [Windows archive](https://yanglab.westlake.edu.cn/software/gcta/bin/gcta-1.94.1-Win-x86_64.zip) and the merged [public panel](https://github.com/precimed/gsa-mixer/tree/ab28c098d5394b1c95c0f3494915da4e825e0d3e/precimed/mixer-test/data). Place the executable and matching OpenMP library together as `gcta64.exe` and `libomp.dll`. The checker validates their hashes, the archive of saved runs and the three panel files. Choose a new directory.

```sh
python tools/literature/gcta_ld_score/compare.py --jar build/cli/omicsmatic-0.4.1.jar --gcta path/to/gcta64.exe --panel path/to/g1000_eur_hm3_chr21to22 --out ld-check
```
