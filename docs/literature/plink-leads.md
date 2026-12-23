# Select regional leads and merge GWAS loci

Use `plink-clump leads` for an association table with multiple phenotypes. The native Java command can suppress nearby hits within a trait, group the retained variants by linkage disequilibrium (LD), then merge physical intervals. Each step is optional. No external installation is required for analysis.

**Before using a locus count, confirm the genome build, founder population, distance convention and thresholds.** Review `WARNINGS.md` and `suppressed.tsv`. A locus constructed from positions alone does not establish independence. The [published checks](plink-leads/RESULTS.json) document discrepancies in P035 and P097.

For sequential significance thresholds with separate singleton decisions, see [two-stage LD clumping](gwas-groups.md). Each LD threshold has its own two stages. In this mode the membership and held tables together account for the eligible associations.

## Input and choices

Use a tab-separated table with a header. For example, the following two rows refer to the same marker for different proteins.

```tsv
trait	chr	pos	id	p
proteinA	1	450001	rs123	1.2e-10
proteinB	1	450001	rs123	2.4e-9
```

Supply `--input`, `--genome-build GRCh37|GRCh38`, `--scope trait|pooled` and a fresh `--out` directory. The build is a declaration. No coordinates are lifted over. Use human autosomes 1–22 and positive one-based positions. Keep one record per trait and ID in the selected round. An ID must have consistent coordinates across traits. Use stable IDs without whitespace or surrounding padding. The TSV reader trims spaces around unquoted fields. The command admits at most 500,000 qualifying pairs.

1. For [quantitative scans](plink-quantitative.md), use `results.tsv` with an explicit `--round N` whenever a round column is present. Review withheld markers separately. The default metric is `p` with 0 < P ≤ 1. Decimal comparisons preserve values such as `1e-400`. For numerical underflow provide `--metric neg_log10_p` with the nonnegative negative base-10 logarithm of P. A printed zero in the P column is unusable for ranking.
2. Use `--cutoff VALUE --boundary strict|inclusive` together to filter in the selected scale. Strict retains smaller P or larger negative log values. Inclusive also retains equality. With neither flag every valid row in the round qualifies. Set `--lead-bp N` to visit the strongest rows first, suppressing candidates within **at most N bp** of any retained hit on the same chromosome for that trait. The strongest such hit owns the suppression. Ties use input order. This step precedes pooling.
3. Choose `--scope trait` for separate analyses or `--scope pooled` for cross-trait groups. Supply `--bfile PREFIX --kb K --r2-list R1,R2` together for optional [PLINK-style clumping](https://www.cog-genomics.org/plink/1.9/postproc#clump). Use variant-major BED, BIM and FAM files, with optional `--keep` FID/IID pairs. Every retained ID must match the panel and position. Check alleles and ancestry separately. This step uses founder hard calls. Each distinct cutoff from 0 up to but excluding 1 starts a fresh pass, up to 16 passes. The priority of an ID is its best qualifying association. Tied IDs follow BIM order. An unassigned marker joins the first eligible index with r² **above** the cutoff and distance **below** the requested window in whole bp. Use whole-bp windows, for example `--kb 250` admits up to 249,999 bp. Every qualifying ID can be an index. For separate PLINK primary and secondary P thresholds use [plink-clump](plink-clump/README.md). Without a panel each retained pair starts its own block.
4. Choose a physical span. The default `--span point` uses the index. Use `members` for the extremes of an LD block or `input` for the outer bounds of all inclusive `start` and `end` intervals in a block. Each supplied interval must contain the row's position. Optional `--flank-bp N` expands both sides, clipping the start at 1. Check chromosome ends against a reference if needed.
5. To merge overlapping or nearby blocks use `--merge-bp N --gap lt|le`. Compare the next start minus the running rightmost end with N, using < or ≤ respectively. The merge is transitive within a scope and chromosome. The best block lead becomes the sentinel, with input order breaking ties. Without these flags blocks stay separate, even when their spans overlap.

## Examples verified by the companion script

The first command uses simulated founder genotypes. The second uses P035 intervals. The third checks the literal P097 regional rule on reported primary associations only. The last two supply the authors' P097 locus numbers in the trait column and use a unique protein–variant key as ID. Their 1 Mb merge limit spans each supplied group and serves only to check the sentinel within that group.

```sh
java -jar omicsmatic.jar plink-clump leads --input hits.tsv --genome-build GRCh37 --scope pooled --bfile panel --kb 250 --r2-list 0.9,0.6 --span members --out ld --no-config --no-log
java -jar omicsmatic.jar plink-clump leads --input intervals.tsv --genome-build GRCh37 --scope pooled --span input --merge-bp 100000 --gap le --out merged --no-config --no-log
java -jar omicsmatic.jar plink-clump leads --input proteins.tsv --genome-build GRCh37 --scope pooled --lead-bp 10000000 --cutoff 5e-8 --boundary strict --out regional --no-config --no-log
java -jar omicsmatic.jar plink-clump leads --input groups-0.9.tsv --genome-build GRCh37 --scope trait --merge-bp 1000000 --gap le --out groups-0.9 --no-config --no-log
java -jar omicsmatic.jar plink-clump leads --input groups-0.6.tsv --genome-build GRCh37 --scope trait --merge-bp 1000000 --gap le --out groups-0.6 --no-config --no-log
```

Read `leads.tsv` and `suppressed.tsv` for the regional decisions. In `membership.tsv`, join on the cutoff and locus number. Each retained pair appears once per cutoff. The index is the LD anchor before physical merging, while `sentinel` marks the final lead. LD to the index is 1 for the same marker and NA if LD was disabled. The row number is the one-based input record number after the header. `loci.tsv` distinguishes block count, distinct markers and trait–marker pairs. Check the manifest for input hashes, selections and undefined comparisons. Undefined LD leaves a pair unassigned in that comparison. Review founder calls before interpreting the result.

**SKIP3** means a prerequisite is unavailable. Restore the indicated table or BED set and verify founder selection. **FAIL2** means the input or settings failed validation. Correct issues such as an absent BIM ID, mismatched coordinates or a missing boundary choice. Retry with a fresh directory. A completed run with zero qualifying leads warns and writes header-only tables.

## Study-specific evidence

| Source | Interpretation and limits |
| --- | --- |
| [P023](https://doi.org/10.1038/s41586-025-09866-3) | The study uses r² 0.01 and a 10,000 kb clumping window, then consolidates nearby leads within 100 kb. Use point spans for this distance. |
| [P035](https://doi.org/10.1038/s41586-025-09820-3) | After the study's LD step, the interval rule with an inclusive 100 kb gap gives 109 groups from 412 Table 41 records. Every printed Table 42 set maps to a distinct group. 105 agree exactly. Four printed sets omit 11 Table 41 keys in total. The comparison preserves all 412 rows and lists the differences. |
| [P097](https://doi.org/10.1038/s41588-025-02413-w) | ST2 contains 364 pairs, 343 proteins and 327 markers. The primary pairs agree with ST3. Reapplying a 10 Mb exclusion to ST2 alone suppresses three pairs for PROT002266_NP1 and PROT013234_NP3. Review those rows before attempting replication. The supplied 308 and 295 groups at r² 0.9 and 0.6 respectively match all 306 and 293 explicit minimum-P sentinel labels. Two singletons per partition lack that label. Reconstructing LD requires the original panel and fuller clumping settings. |
| [P120](https://doi.org/10.1038/s41588-025-02410-z) | A 1,000 kb LD window and r² 0.1 address LD, while a ±1 Mb reported region uses `--flank-bp 1000000` on the index. |
| [P162](https://doi.org/10.1038/s41588-026-02704-w) | For the post-clump distance rule use `--span point --merge-bp 1000000 --gap lt`. Points exactly 1 Mb apart remain separate without a bridging point. |

The P023, P120 and P162 settings illustrate the different rules. No participant-level fits or original LD panels were reproduced. Threshold equality and marker eligibility must be checked against the specific analysis.

## Reproduction

From the repository root, use Python 3.10 or newer without optimization, Java 17 or newer, and the original PLINK 1.9 executable. The [verifier](../../tools/literature/plink_leads/verify.py) generates the simulated panel, checks every assignment at both LD thresholds and executes the five commands above. The bundled comparison used PLINK 1.9.0 from September 2026. Only the verifier needs PLINK.

```sh
python tools/literature/plink_leads/verify.py --jar omicsmatic.jar --plink1 /path/to/plink --p035 public --p097 public --work new-check
```

Use local workbook paths instead of `public` to run offline. The verifier checks byte lengths and SHA-256 against the [P035](plink-leads/RESULTS.json) and [P097](biostrings/P097-REFERENCES.json) reference records. Omit both workbook options for simulated checks alone. Verification creates temporary data under the new work directory. Remove that directory after reviewing the results.
