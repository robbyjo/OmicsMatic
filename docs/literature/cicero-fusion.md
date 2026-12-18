# Rank an annotated CICERO 0.3.0 human report

**Start from one annotated sample.** The native Java command scores and ranks existing rows. Skip this step if the annotated table, read length or matching reference tables are unavailable. It does not align reads, discover events, annotate breakpoints, run the seven callers or establish clinical significance.

[R006 supplementary methods, page 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=7) name CICERO 0.3.0 as one of seven contributors to the AML EnFusion analysis. CICERO appears in 38 of 49 displayed groups. These workbook groups do not establish participant counts. Use the catalog ID `review-cicero-fusion` to distinguish this caller from single-cell Cicero.

## Run

Use a fresh output directory and a Java 17 or later runtime. Replace the example length with the actual read length for your sample.

```sh
java -jar omicsmatic-0.4.1.jar cicero-fusion rank --input annotated.all.txt.frame.tab --read-length 100 --known-fusions known_fusions.txt --known-itds known_ITDs.txt --out ranked
```

Use unquoted tab-delimited text, optionally with a `.gz` suffix. Provide the original frame header with the first 28 report fields plus `sv_inframe` and `sv_posB_adjusted`. Additional annotation fields pass through when present. Missing optional output annotations are blank. Use finite nonnegative evidence, fractions in [0, 1] for repeats and ratios, and nonnegative integer positions and read counts. Rank samples separately. In a comma-separated adjusted B coordinate, a leading integer before the first comma replaces the original position.

Supply two headerless tables for the same genome build. The first starts with two partner symbols. The second starts with gene, chromosome, start and end. Avoid sorting or silently deduplicating these files. The [original ranking program](https://github.com/stjude/Cicero/blob/f324db6a1fd5193dc1969ad349307ba9e076ecc3/src/scripts/rank_SVs.pl) has several consequential conventions.

* **Descending partner rows become self-pairs of the second symbol.** A reference row with B followed by A becomes A with A. Candidate comparison still treats the two sides symmetrically. The command warns about affected reference rows. The archived control contains 295 such rows among 1,657.
* **Check KMT2A.** One interval in the GRCh37-lite 0.2.0 file uses spaces. The original tab parser therefore fails to register KMT2A. To reproduce it, provide the exact uncompressed 280-byte reference. Java skips that interval with a warning only for the pinned SHA-256. For new tables provide actual tabs. A corrected entry changes the evidence and must be evaluated separately.
* The last interval per gene wins. An internal duplication must have both positions strictly inside it to qualify by this rule. The lookup uses the gene alone.
* A previous nonduplicate row with strictly more total reads suppresses a row with the same ordered chromosomes and both position differences below ten bases. An earlier rejected row can suppress a later row.
* A zero ratio contributes zero. A positive ratio below `--min-ratio` (default 0.01) uses a positive exponential weight. A nonfinite score fails the run. Check the ratios and threshold before retrying.
* The two support terms use the opposite side’s match length and repeat fraction. Orientation, frame, event type and proximity affect scores. Prior evidence can rescue weak support. Two stable rating and score sorts surround the promotion step. Initial HQ calls count toward the promotion limit.

## Check the result

Read `WARNINGS.md` and `analysis-status.json` first. `SKIP3` means a required file is unavailable. Restore a readable copy or skip. `FAIL2` means to correct the format, options or output path and use a new destination. `NO_RESULT` means the run completed without a retained event. Review the decisions before drawing conclusions.

* `final_fusions.txt` contains 55 columns. Scores are printed to two decimal places. Repeats and ratios use three.
* `decisions.tsv` links each data row to its unrounded score, initial and final rating, medal, duplicate parent or rank and adjusted position. Check `summary.tsv` for totals.
* To [compare reports](fusion-reports.md), create a tab-separated manifest named `reports.tsv` with this layout, using paths relative to the manifest.

```tsv
caller	file
CICERO	ranked/final_fusions.txt
```

```sh
java -jar omicsmatic-0.4.1.jar fusion-reports combine --input reports.tsv --out comparison
```

This second command ranks by read support. Unresolved `NA` partners in a 55-column report retain their ranks and cannot vote, even when an alias is supplied. Resolve them upstream if appropriate. A single caller cannot establish agreement between callers.

## Reproduce the control

Use [the pinned release files](cicero-fusion/sources.json) privately under the [upstream terms](https://github.com/stjude/Cicero/blob/f324db6a1fd5193dc1969ad349307ba9e076ecc3/LICENSE). Place the annotated and final example tables from [the upstream example](https://github.com/stjude/Cicero/tree/f324db6a1fd5193dc1969ad349307ba9e076ecc3/test/data/output/SJBALL020016_C27.1.1) and the two specified reference members in one directory named `control`. The reference is Tian et al., [stjude/CICERO reference files, GRCh37-lite, version 0.2.0](https://doi.org/10.5281/zenodo.3839940), CC BY 4.0. The caller version is 0.3.0. The verifier checks sizes and SHA-256 hashes before analysis. Use Python 3.11 or later.

```sh
python docs/literature/cicero-fusion/verify.py --jar omicsmatic-0.4.1.jar --inputs control --out verification.json
```

The test alignment was unavailable. Inverting the [gene table calculation](https://github.com/stjude/Cicero/blob/f324db6a1fd5193dc1969ad349307ba9e076ecc3/src/scripts/get_geneInfo.pl#L137) gave 100 bases for all 15,820 informative rows among 24,438. At that length the ranking matched the archived nine-row result byte for byte, including 495 data fields. Sixteen of 25 rows were rejected. Lengths 99 and 101 each changed one score. Eight results had unresolved partners, leaving one voting pair. The ranking also matched the private original Perl run across those lengths and three synthetic settings on 480 rows. This example checks the method independently of the R006 participants.
