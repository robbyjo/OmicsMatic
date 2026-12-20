# PLINK 1.9 LD clumping in Java

Use `plink-clump` to select index variants from association statistics and report nearby associations in linkage disequilibrium (LD). The Java command reads an existing autosomal BED panel and needs no PLINK installation. Supply a local genetics PLINK 1.9 executable only to compare implementations.

**Check IDs, build and ancestry first.** The join uses exact marker IDs. Coordinates come from the panel's BIM. The command does not harmonize alleles, infer ancestry or check genome build. A missing or mismatched panel can change the selected leads. Inspect `missing-index.tsv`, `WARNINGS.md` and the number of selected founders before using any result.

## Run it

For the European analysis settings reported in [P076, Hoggart et al.](https://doi.org/10.1038/s41588-023-01583-9), use the following command with your own matched reference panel. Replace `omicsmatic.jar` with the path to your build. Give `--bfile` the shared prefix of the .bed, .bim and .fam files. Choose a new output directory each time.

```sh
java -jar omicsmatic.jar plink-clump --bfile panel --input gwas.tsv.gz --p1 0.01 --p2 0.01 --kb 1000 --r2 0.01 --out loci
```

- Use a variant-major BED set with diploid calls on chromosomes 1–22, one contiguous block per chromosome, increasing or equal base-pair coordinates within blocks and unique selected marker IDs. Sort the BED set as a unit. Reordering just the BIM would attach genotypes to the wrong markers.
- Give each association report a header and whitespace-delimited rows. Use `SNP` and `P` or supply `--snp-field ID --p-field P` for PLINK 2-style column names. Include only the intended tests, such as additive SNP tests. Keep background association rows if you want the full histogram. A .gz extension selects gzip decoding.
- Use `--input first.tsv,second.tsv` for multiple reports with common field names. File numbers start at one. Avoid commas in paths and marker IDs. A repeated association counts separately. Use `--index-first true` to restrict lead eligibility to the first report. Supply unique IDs within that first report in this mode.
- `--keep` takes two headerless FID and IID columns. Include both IDs for each person. `--extract` takes one BIM ID per line. Both lists require unique entries. Only founders with both parents recorded as 0 contribute to LD. Each pair omits founders missing either genotype.
- For a large panel, set the Java heap before `-jar`. The reader retains marker metadata and matched tests in memory, then reads packed genotypes by physical BED row through a bounded cache. If necessary, process whole chromosomes separately and retain the original file order.

### Reporting rules

The [PLINK documentation](https://www.cog-genomics.org/plink/1.9/postproc#clump), [standard report format](https://www.cog-genomics.org/plink/1.9/formats#clumped) and [1.9.2 implementation](https://github.com/chrchang/plink-ng/blob/23d5bc5dc3c1e8ebbe8fac8fabfe74010c240627/1.9/plink_ld.c#L12736-L13849) define the target.

| Setting | Default | Interpretation |
| --- | ---: | --- |
| `--p1` | 0.0001 | An index candidate needs P at or below this cutoff. |
| `--p2` | 0.01 | List a member in SP2 only for P strictly below this cutoff. An explicitly supplied p2 must be at least p1. |
| `--kb` | 250 | For integer kb, distance must be strictly less than the window. The default includes 249,999 bp and excludes 250,000 bp. See the [integer radius calculation](https://github.com/chrchang/plink-ng/blob/23d5bc5dc3c1e8ebbe8fac8fabfe74010c240627/1.9/plink.c#L5960-L5977) for fractional kb. |
| `--r2` | 0.5 | Require maximum-likelihood unphased haplotype r² strictly above the cutoff. A negative cutoff admits every defined pair. |
| `--allow-overlap` | false | When enabled, a member can belong to several clumps. Previously assigned candidates still cannot seed another clump. |

Candidates are processed by increasing P, with ties resolved by BIM order. A site represented in more than one report contributes its lowest eligible P to this ordering. The selected lead row is removed from its own counts. Other rows at the same ID can contribute. Only panel markers with association rows can be members. A monomorphic locus can be an index, but a pair with undefined LD cannot be assigned. The calculation uses the project's haplotype likelihood estimator with the PLINK small-disequilibrium cutoff. At the last floating-point digit of a threshold, independently computed values can differ.

**Do not prefilter to p1 for a full report.** For example, a neighboring marker with P of 0.03 that meets the distance and LD rules contributes to TOTAL and S05 with the defaults. It does not appear in SP2.

### Files and warnings

- **clumped.tsv** contains all 12 standard columns, one row per lead. CHR, F, SNP, BP and P describe the selected index. Java retains the parsed P value. PLINK prints three significant digits. TOTAL is the sum of the five member counts. NSIG includes P ≥ 0.05. S05, S01 and S001 use the half-open intervals [0.01, 0.05), [0.001, 0.01) and [0.0001, 0.001). S0001 includes P < 0.0001. SP2 lists IDs with file numbers in panel order or NONE.
- **members.tsv** audits every row counted in TOTAL. It gives the index, member ID and file, member BP and P, r², signed distance in kilobases (member minus index), bin and SP2 membership.
- **missing-index.tsv** lists absent eligible IDs once with the smallest eligible P. The manifest includes counts of all unmatched association rows, excluded missing P values, repeated tests and undefined LD pairs.
- **NO_ELIGIBLE_INDEX** with exit 0 means the selection was empty. There is no clump report. Check IDs, the panel, `--extract` and `--p1`. A run containing only missing P values is invalid. Explicit missing tokens are `.`, `NA`, `NaN`, `nan` and `N/A`. The Java reader rejects malformed rows, nonfinite values, probabilities outside [0,1] and nonzero P values that underflow double precision. Numeric zero is accepted.
- **SKIP3 (exit 3)** means a required file, founder panel or requested executable is unavailable. Restore the named prerequisite. **FAIL2 (exit 2)** means a validation or execution error. Inspect the diagnostic, check the report schema, panel order and options, and retry in a fresh directory. Failed and skipped analyses withhold result tables. Consult `analysis-status.json`, `manifest.yaml` and `WARNINGS.md` when present.

The existing `clump` operation for TwoSampleMR remains separate. This command targets the standard PLINK 1.9 report. Sex-chromosome and haploid logic, dosage input, best-proxy selection, gene ranges, annotations and PLINK 2 clumping are outside its scope.

## Compare with the study version

To run an installed executable alongside Java, add `--compare-plink /path/to/plink`. Choose genetics PLINK 1.9, distinct from PuTTY's similarly named SSH client. The comparator checks its version and records its SHA-256. It uses the same reports, filters and thresholds and runs with a default timeout of 3,600 seconds. Set `--timeout-seconds` to change this. The normal Java command needs no external binary.

- On a successful comparison, `upstream.clumped` preserves the original report. Check `differences.tsv` for the one-based row, field and values from both programs. Only the P comparison accommodates the original three-significant-digit rounding. Other fields, including SP2 ordering, must match literally.
- **DIFFERENCES** means both analyses completed but disagreed. The command returns 0 with a warning and preserves both results. Check `comparison_status` in the manifest before using the leads. Inspect ties and version history first.
- **If the requested original executable fails**, the comparison returns an error and withholds both tables. Check the version and arguments. Remove `--compare-plink` to run only Java. Do not split a multi-report analysis into independent clumps if the joint selection matters.

### Version-specific results

Both Java packages matched all 151 ordered clumps across ten deterministic test cases with PLINK 1.9.0 (27 September 2026) and 1.9.2 (8 December 2026). The tests include exact distance and P boundaries, founder selection, missing calls, same-position variants, repeated rows, overlaps and multiple reports.

**PLINK 1.90b6.21 for Windows (19 October 2020) disagreed or failed in eight cases.** Two single-report cases matched. Two others used leadA instead of leadZ for a tied minimum, changing the lead and SP2 fields in each case. The [historical ordering code](https://github.com/chrchang/plink-ng/blob/598128973c2b629ae54246e7a2595cf7a9c2dbd7/1.9/plink_ld.c#L13207-L13228) lacks the explicit tie-break in the [newer implementation](https://github.com/chrchang/plink-ng/blob/23d5bc5dc3c1e8ebbe8fac8fabfe74010c240627/1.9/plink_ld.c#L13307-L13328). The older Windows executable failed to open a report in all six multi-report cases. The requested Java comparison returned FAIL2 and withheld tables in those cases. Use the actual study release when investigating historical results.

## P076 comparison

The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10786716/) gives p1 and p2 of **0.01** for its European clumping and thresholding analysis. The [BridgePRS example README](https://github.com/clivehoggart/BridgePRS/blob/fc7eb56a30aaee2d45c4fc3f0a8e5ee45105576b/README.md) lists **0.1**. We used the paper's 0.01 cutoffs, 1,000 kb window and r² threshold of 0.01 with the authors' [deposited example data](https://zenodo.org/records/8385984). The African panel is a separate check using those same settings. The restricted UK Biobank inputs and the paper's prediction performance were outside this comparison. See the [BridgePRS study record](../bridgeprs/PAPERS.md) for downstream analyses.

| Example | People kept | Association rows | Eligible variants | Index variants | Member rows | SP2 rows |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| EUR | 1,000 | 19,711 | 1,093 | 948 | 1,915 | 145 |
| AFR | 1,000 | 19,685 | 338 | 333 | 466 | 5 |

Each panel had 19,734 markers across 22 autosomes. The 23 European and 49 African markers without an association row contributed to no clump. The two Java packages agreed with all three upstream builds on the ordered standard reports. A second PLINK run changed only the secondary display threshold to 1 and enabled verbose output. All 2,381 individual member pairs matched in order, including signed distances, LD and P at PLINK's printed precision. Selecting the samples directly with Java `--keep` on the original 3,000-sample data produced identical Java result tables to using the prefiltered panels.

### Repeat the comparisons

Use Python 3.11 or later, Java 17 or later, a built JAR, a genetics PLINK executable and the [BridgePRS 0.1 archive](https://zenodo.org/api/records/8385984/files/clivehoggart/BridgePRS-0.1.zip/content) with SHA-256 `caa1332d4664f5159519fe9bd4b26d5ffaac2277945bc743508045c7d1e3369e`. The [validation scripts](../../../tools/literature/plink-clump) require no Python packages beyond the standard library. The BridgePRS check verifies the archive and the executable against pinned hashes for these three Windows releases.

```sh
python tools/literature/plink-clump/probes.py /path/to/java omicsmatic.jar /path/to/plink probes
python tools/literature/plink-clump/bridge.py /path/to/java omicsmatic.jar /path/to/plink BridgePRS-0.1.zip bridge
```

Read `summary.json` in each output directory. Run once per executable with new paths. The probes return nonzero for any discrepancies or upstream failures, including the recorded 2020 cases. No comparison is counted for a failed reference. If required inputs are unavailable, skip the affected comparison. Keep individual data and local working files private.
