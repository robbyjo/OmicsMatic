# Human assembly reliability from Flagger calls

Use `flagger regions` to see which parts of a human interval have support, flags, overlapping labels or no assessment. It reads the published HPRC April 2022 assembly-space Flagger tables. It can also reproduce the two original unreliable-only exports and the haplotype totals in [HPRC Supplementary Table 5](https://pmc-oa-opendata.s3.amazonaws.com/PMC10172123.1/41586_2023_5896_MOESM4_ESM.xlsx).

**Use `regions.tsv` and `contigs.tsv` for physical coverage.** The historical `table5.tsv` uses a different counting convention. Check `uncovered_bp` and `conflict_bp` before interpreting any interval. The command works on existing classifications. It cannot infer the authors' decisions from a genome-wide total.

## Run a boundary check

Use the full `HG002.hifi.flagger_final.simplified.bed` in the HG002 subdirectory of the [April release](https://s3-us-west-2.amazonaws.com/human-pangenomics/index.html?prefix=submissions/e9ad8022-1b30-11ec-ab04-0a13c5208311--COVERAGE_ANALYSIS_Y1_GENBANK/FLAGGER/APR_08_2022/FINAL_HIFI_BASED/FLAGGER_HIFI_ASM_SIMPLIFIED_BEDS/). Create two tab-separated files in the parent directory. Relative BED paths resolve from the manifest directory.

**tracks.tsv**

```tsv
subject	bed
HG002	HG002/HG002.hifi.flagger_final.simplified.bed
```

**windows.tsv**

```tsv
region	contig	start	end
boundary	HG002#1#JAHKSE010000001.1	10396	10398
supported	HG002#1#JAHKSE010000001.1	10397	10407
```

```sh
java -Xmx1g -jar omicsmatic.jar flagger regions --input tracks.tsv --regions windows.tsv --out measured --no-config --no-log
java -Xmx1g -jar omicsmatic.jar flagger regions --input tracks.tsv --out assembly --no-config --no-log
```

Replace `omicsmatic.jar` with your installed JAR path. The first interval crosses from Unk to Hap and should return one flagged base and one Hap-only base. The second covers ten Hap-only bases. These examples test boundaries and have no assigned biological locus. Omitting `--regions` produces genome-wide summaries, filtered exports and a header-only regional table.

## Inputs and outputs

- Use one full assembly BED per subject. Identifiers begin with HG or NA followed by three to six digits. Each record needs the original `subject#phase#accession` contig, start, end and one of `Hap`, `Err`, `Dup`, `Col` or `Unk`. The optional trailing `#MT` marks a mitochondrial contig. Coordinates are zero-based and half-open. Additional BED fields and the initial track line are preserved in exports with LF line endings.
- Reject genome projections and prefiltered tracks when preparing the manifest. A table limited to flagged calls lacks the evidence needed to measure Hap coverage. Check that every query has a unique region ID and the exact contig name for its assembly. A chromosome label or reference-genome coordinate is insufficient.
- `contigs.tsv` covers each contig from zero through its largest supplied end. Missing tails beyond that end cannot be inferred. A query extending beyond that end records the unobserved portion explicitly in `regions.tsv`.
- `unreliable/SAMPLE.bed` retains all non-Hap records in input order. `unreliable/SAMPLE.no_MT.bed` additionally removes mitochondrial records. Phase 1 maps to pat and phase 2 to mat in this release, as verified against all published class totals. Do not assume this mapping in other releases.

| Regional field | Definition |
| --- | --- |
| `covered_bp` | Union of all supplied blocks within the interval |
| `flagged_bp` | Union of Err, Dup, Col and Unk. A region with a conflicting Hap call still counts as flagged there |
| `hap_only_bp` | Bases covered exclusively by Hap labels |
| `multiple_bp` | Bases covered by at least two rows, including duplicate labels |
| `conflict_bp` | Bases receiving two or more distinct labels |
| `uncovered_bp` | Interval length minus the union of all supplied blocks |

Each covered base contributes once to either the flagged or the Hap-only total. Multiple and conflicting coverage are additional diagnostics. The status reports the first applicable condition in this order. `NO_COVERAGE` means no assessed bases, `INCOMPLETE` means partial assessment, `CONFLICT` means inconsistent labels, `FLAGGED` means at least one non-Hap base and `HAP_ONLY` means complete coverage by Hap alone. Unk is an explicit source label, distinct from a missing observation.

**SKIP3** indicates an unavailable file. Restore the complete original files. **FAIL2** indicates an invalid input or failed analysis. Check the subject, contig, label and coordinate fields. Inspect `WARNINGS.md` and `analysis-status.json`, then retry with a new output directory.

## Why the totals differ

In the [original HPRC analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC10172123/), the reported mean unreliable length was 26.4 Mb per haploid assembly. Counting `end − start + 1` for every supplied row reproduced every numeric field in Supplementary Table 5 for all 94 HPRC haplotypes, including the rounded percentages. This is an empirical match for that release. The command keeps those historical values separate from the half-open interval calculation.

| Accounting across 47 samples | Total bases | Flagged bases |
| --- | ---: | ---: |
| Historical row sums | 283,434,706,251 | 2,481,768,049 |
| Half-open interval unions | 283,433,928,030 | 2,481,180,044 |

The total difference is 665,897 extra row endpoints plus 112,324 bases of overlapping intervals. Thirty contigs have conflicts. The historical mean was 26.402 Mb and the mean percentage was 0.8753%. The [machine-readable comparison](REGIONS.json) covers 94 original exports, all 38,324 contigs and 236 boundary, conflict and missing-coverage controls.

## What this establishes for P235

The [P235 paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11344006/) used several checks for a mucin locus. The HPRC IDs exactly match the 29 HPRC and 18 HPRC_PLUS entries in [Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11344006.1/mmc2.xlsx). The 57 HGSVC participants in S2 are a separate group. Neither the historical release used in P235 nor the original per-haplotype query bounds and visual decisions could be verified. HG02509 remains unresolved. Obtain the original assembly coordinates and decisions before comparing study exclusions. See [cohort accounting and histogram fitting](../flagger.md).

## Repeat the independent comparison

Use Python 3.10 or newer. The [verifier](../../../tools/literature/flagger_regions/verify.py) needs only the standard library. Place the full release BED and both unreliable-only variants under the original sample subdirectories of `references`. Save the two linked workbooks as `references/HPRC.xlsx` and `references/P235.xlsx`. The verifier checks their digests, compares all Table 5 cells and exported BED files, and independently merges intervals to check coverage and conflicts. The two CHM13 controls in Table 5 are outside the 94 HPRC rows.

```sh
python tools/literature/flagger_regions/verify.py --source references --jar omicsmatic.jar --out verification
```
