# Gene-level copy number counts in Java

`plink-tools --task cnv-genes` reproduces the per-region CNV export used in the [P114 schizophrenia study](https://www.nature.com/articles/s41588-026-02732-6). Start from prepared human CNV calls and case–control phenotypes. No PLINK installation is needed for the analysis.

**Count people and calls separately.** The authors summarized PLINK log entries. Two calls from one person contribute two events. Use `regions.tsv` for distinct carriers. Keep `events.tsv` private because it includes sample IDs. No association P values are produced.

## Worked example

Save the three whitespace-separated files below. Replace the JAR path as needed and use a fresh output folder for each command.

**panel.fam** has no header. The fields are FID, IID, father, mother, sex and phenotype. Sex uses 1 or 2. A phenotype of 2 denotes a case and 1 denotes a control. Unknown sex (0) or absent phenotype (0 or -9) excludes the person. Use unique FID/IID pairs. Names that become ambiguous when joined with an underscore are rejected.

```tsv
F	A	0	0	2	2
F	B	0	0	1	1
```

**calls.cnv** needs the eight-field header. Use nonnegative integer copy numbers and site counts and finite numeric scores. Rows are retained independently, including repeated events. Check duplicates before interpreting the totals.

```tsv
FID	IID	CHR	BP1	BP2	TYPE	SCORE	SITES
F	A	1	100	199	1	11	10
F	A	1	100	199	1	15	12
F	B	1	100	299	3	20	15
```

**genes.txt** contains chromosome, start, end and a unique label without spaces or commas. Treat each row as a separate gene job. Calls and genes must use the same genome build and one-based closed coordinates. Use chromosomes 1–22, X, Y, XY or MT. Coordinates may extend to 2,147,483,646 to allow an additional map position.

```tsv
1	199	200	GENE1
1	200	300	GENE2
2	100	300	GENE3
```

```sh
java -jar omicsmatic.jar plink-tools --task cnv-genes --cnv calls.cnv --fam panel.fam --regions genes.txt --out combined
java -jar omicsmatic.jar plink-tools --task cnv-genes --cnv calls.cnv --fam panel.fam --regions genes.txt --cnv-type del --cnv-kb 0.099 --cnv-sites 10 --out deletions
```

GENE1 has two deletion events in one case and one duplication in one control. All three calls have frequency 3 within that job. Only the duplication touches GENE2, giving frequency 1 there. The second command retains the two deletion rows in GENE1. GENE3 has no events in either run.

## Read the output

| File | Interpretation |
| --- | --- |
| `summary.csv` | The publication format. File Name is the logical region log name. CopyN maps exactly 1 to del and 3 to dup. Other observed numbers retain their values. Case and Control count events. Only observed types appear. |
| `regions.tsv` | Total events, distinct carriers, affected carriers and unaffected carriers per region. Includes empty regions. |
| `events.tsv` | Original input row number, selected call and FREQ for that particular region. Score retains the supplied text. |
| `map.tsv` | Reconstructed per-region markers at distinct starts, ends and end + 1. No legacy map input is required. |
| `excluded.tsv` | Input row numbers dropped for unmatched samples, ineligible samples or explicit filters. A valid call outside every requested region contributes no events. |
| `manifest.yaml` | Input hashes, thresholds, eligible sample counts and output totals. |

**Check `analysis-status.json` and `WARNINGS.md`.** SKIP3 means restore missing files or supply eligible people. FAIL2 means correct the header, ranges, scores, labels or sample identities and retry in a new folder. Verify identifiers, prior QC, coverage and coordinate build before treating a zero as evidence of absence.

## Source behavior and limits

The pinned [author code](https://zenodo.org/records/20802211) uses PLINK 1.07 in `09_make_gene_cnv_matrix.r`. For the combined sample, the active loop uses one region per job. The first size and frequency choices in that loop pass the calls through unchanged despite the folder name ending in 20kb. Earlier cohort filtering is separate. The public [crosswalk](plink-source-review/CROSSWALK.md) records the edition and workflow. The [archive manifest](../../tools/literature/plink_catalog/P114-AUTHOR-CODE.json) lists the pinned source members.

* The default includes all copy numbers. The optional `--cnv-type del` selects 0 and 1. `--cnv-type dup` selects 3 or greater. `--cnv-kb` uses (BP2 − BP1) / 1000 and `--cnv-sites` uses marker count. Both apply an inclusive minimum before computing frequencies. Neither filter is active by default.
* A single shared base is sufficient for region membership. Within the selected region and type set, [PLINK 1.07](https://zzz.nyspi.org/plink/cnv.shtml) method 2 counts the event itself and every other call whose full intersection length divided by full union length, plus 0.000001, exceeds 0.5. Both lengths include endpoints. FREQ counts events across copy numbers in the combined job. Recompute it for each type-specific run. Interpret this as a count.
* The [summary script](https://github.com/yu-1011/EAS_SCZ_rCNV_analysis/blob/main/analysis_code/gene_focus_assoc/10_summary_frequency.py) uses the final allCNV log's case and control block. It leaves the exon count statistic out of the summary. This command covers that export and optional type-specific variants. It assumes prepared data and regenerates endpoint maps. Cohort-specific rare CNV filtering, exon burden, full coding-sequence coverage, permutations and downstream association models are separate analyses.

## Validation

For the original comparison only, use the official [Windows release](https://s3.amazonaws.com/plink1-assets/1.07/plink1_win32.zip) on the [PLINK mirrors page](https://www.cog-genomics.org/plink/1.9/). Verify the archive and executable against ZIP_HASH and EXE_HASH in the [verifier](../../tools/literature/plink_cnv/verify.py). From the source root with Python 3.11 or later, run

```sh
python -B tools/literature/plink_cnv/verify.py --jar omicsmatic.jar --plink temporary/plink.exe --out comparison
```

The [reference driver](../../tools/literature/plink_cnv/original.py) uses the actual staged map, intersect, write and final frequency commands on simulated calls. It uses the same test regions as the final count file. The original exon file is unavailable. For seven regions across four configurations, all 489 event rows and frequencies, 927 map markers and 119 copy-number summary rows agreed with PLINK. The four configurations include all calls, deletions, duplications and an explicit 20 kb and ten-site minimum.

A separate check used all 20,345 protein-coding spans from the authors' GENCODE v19 annotation with 3,078 simulated calls. Independent enumeration confirmed 4,789 event–region pairs and carrier counts across all regions, including 15,886 empty regions. Those public spans are a validation panel. Participant CNVs, exact per-job files and original logs remain unavailable, so this does not replicate the cohort. If the original software or archive is unavailable, skip the comparison and restore access before claiming verification.
