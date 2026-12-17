# camel differential methylation regions

[R031, Siebert-Kuss et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179423/) used camel 0.4.7 and metilene within wg-blimp 0.10.0. This command implements camel’s unsmoothed two-group region caller in Java. It reads the existing camel HDF5 index and sample files directly. It does not require Python, a BAM file or a new alignment.

**Use `dmrs.tsv` for the original camel calls.** The effect is control minus case, with group 1 as control and group 2 as case in the [wg-blimp rule](https://github.com/MarWoes/wg-blimp/blob/b63eaba2c7dd077a0c4f7cd7c130896f1efb5f9f/snakemake_wrapper/Snakefile). Check group assignments, the common reference index and the endpoint convention before joining to annotations. The paper’s q-value filter belongs to metilene. The camel algorithm uses chromosome-specific t thresholds.

## Run

```sh
java -jar omicsmatic.jar camel dmr --index index.h5 --samples groups.tsv \
  --min-cov 5 --min-cpg 5 --min-diff 0.20 --out new-result
```

The three displayed thresholds are the OmicsMatic defaults for R031. The standalone upstream program and the workflow configuration have different defaults. [Workflow configuration](https://github.com/MarWoes/wg-blimp/blob/b63eaba2c7dd077a0c4f7cd7c130896f1efb5f9f/snakemake_wrapper/config.yaml)

Supply a tab-separated sample manifest. Paths may be absolute or relative to the manifest.

```tsv
sample	group	file
A	control	A.h5
B	control	B.h5
C	case	C.h5
D	case	D.h5
```

Use a distinct sample and file per row. At least one sample per group is required. Preserve order within each group. Keep the manifest, sample files and outputs private.

* The original index has one signed 32-bit integer vector `/CHROM/cpg_positions` for each of chromosomes 1 through 22 and X. Use the increasing positions emitted by [camel index](https://bitbucket.org/christopherschroeder/camel/src/d0f9119102f32c4a55558a62e0797ee9aff26fab/camel/modules/index.py).
* The [sample caller](https://bitbucket.org/christopherschroeder/camel/src/d0f9119102f32c4a55558a62e0797ee9aff26fab/camel/modules/call.py) stores `/CHROM/methylation` as N × 4 nonnegative signed 32-bit integer counts. The first and third columns contribute to the methylated count. All four contribute to coverage.
* **Verify that all samples were called against exactly the same index.** Each sample needs one row per indexed CpG, in order. Matching dimensions cannot prove genomic alignment. The command reads one chromosome at a time. Allow heap space for its per-sample fractions, working vectors and HDF5 counts.

## Interpret results

The [pinned DMR program](https://bitbucket.org/christopherschroeder/camel/src/d0f9119102f32c4a55558a62e0797ee9aff26fab/camel/modules/dmr.py) retains zeroed values at any CpG where any sample falls below minimum coverage. These sites still influence the percentile calculations. It computes the control-minus-case difference in mean fractions, then scales by the pooled within-group population standard deviation and the two group sizes. The deviation is capped at the chromosome’s 75th percentile. Zero deviations after capping are replaced with one.

The first and last t values are set to zero. Strict upper and lower tails use the 97.5th and 2.5th percentiles, respectively. Runs bridge up to two intervening CpGs. `--min-cpg` applies both to the span and to the number of extreme sites. `--min-diff` applies to the absolute weighted difference.

Two historical details matter when comparing results.

1. The reference clears the last extreme CpG of each directional tail before identifying runs. A terminal region can lose one site or disappear.
2. `start` is the original first CpG coordinate and `stop` is the final displayed coordinate plus one. The script’s cumulative sums include the next indexed CpG in `core_diff`, weighted along with the displayed sites by the population standard deviation across all samples at each position. Preserve these coordinates for comparisons. Avoid treating them as a generic BED conversion.

| File | Contents |
| --- | --- |
| `dmrs.tsv` | All five original fields with a header, in chromosome order and upper tail first. `n` counts displayed CpGs including any bridged sites. |
| `chromosomes.tsv` | CpG count, masked count, deviation cap, t cutoffs and region count. |
| `review.tsv` | Extreme sites, within-group ranges and inclusion in the optional sensitivity analysis. |
| `selected.tsv` | Calls passing both range limits. Without limits, this reproduces `dmrs.tsv`. |

### Within-group variability

R031 describes within-group limits of 30% for CTR and 15% for CZ. Neither the pinned DMR module nor the [released analysis scripts](https://github.com/VerenaDietrich/Spermatogenesis-Methylome/tree/a917cc046a813f9e0b00737ccb0126ef259972b8) specifies a reproducible formula for that additional filter. The optional sensitivity uses the maximum minus minimum individual mean methylation within each group, averaging the displayed CpGs that pass coverage in every sample. For a case group of CZ and control group of CTR, append `--max-case-range 0.15 --max-control-range 0.30`. For other comparisons, assign limits according to each group. These options affect only `selected.tsv` and the selection flag in `review.tsv`. This interpretation does not establish historical filtering equivalence.

**SKIP3** means a local index, manifest or sample file is missing. Restore the named file or skip the analysis. **FAIL2** means invalid data or settings, an incompatible index or a tail the original method cannot evaluate. Check `WARNINGS.md` and `analysis-status.json`. A constant chromosome can leave no usable run in a tail. The original program raises an indexing error in that case. Java rejects the analysis and withholds all partial calls. A successful run with zero qualifying regions instead reports a warning and writes header-only region tables.

## Numerical check

The [verifier](camel/verify.py) uses Python 3.11 or later with NumPy and h5py. It checks the version and DMR module hashes inside the [original Bitbucket archive](https://bitbucket.org/christopherschroeder/camel/get/d0f9119102f32c4a55558a62e0797ee9aff26fab.zip). Place the archive under `SOURCE/cam.zip`. Only the unmodified DMR program is executed.

```sh
python -I -B docs/literature/camel/verify.py --java /path/to/java \
  --jar omicsmatic.jar --source SOURCE --out comparison.json
```

The fixture contains 29,440 synthetic indexed CpGs across 23 chromosomes and six samples. Using NumPy 2.4.4 and h5py 3.15.1, all 690 fields for 138 calls at the paper thresholds and all 210 fields for 42 calls at thresholds of 2 reads, 8 extreme sites and 0.80 absolute difference matched. The maximum absolute difference in `core_diff` was zero. Independent checks covered 360 within-group ranges. The example range limits retained 92 of the 138 calls. A final constant chromosome triggered the upstream error and the Java failure check. No participant data, upstream methylation calling, metilene result combination or downstream enrichment was replayed.
