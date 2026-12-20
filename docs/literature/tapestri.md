# Check a human Tapestri v2 DNA export

Use these native Java commands to review cell selection and genotype quality on an existing single-run HDF5 file. They need no Mission Bio installation. Use only authorized data and keep identifiers, matrices and manifests in private storage.

**Original Tapestri processing is skipped.** [R006](https://www.nature.com/articles/s41588-024-01929-x) used Tapestri Pipeline before R analysis of three AML cases. The [supplement, pages 11–12](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=11) mentions hg19 and GATK 3.7 but gives no Tapestri release. The patient files are controlled. The commands do not run FASTQ processing, alignment, primary genotyping, protein selection, v3 cell calling or the study's visual review. All comparisons below use separate public human controls.

```sh
java -Xmx3g -jar omicsmatic.jar clone-tracking tapestri-cells --input original.h5 --out cell-review
java -Xmx3g -jar omicsmatic.jar clone-tracking tapestri-variants --input original.h5 --out variant-review
```

Substitute your JAR name. Give each run a new output directory. Both commands read scalar `metadata/pipeline_version` in the corresponding `assays` group. Supply an unmerged v2 file with unique nonblank IDs and a single sample label if labels are present. The two operations are independent. Variant QC uses the existing assay rows and never silently transfers cell calls between groups.

**Read `WARNINGS.md` first.** Check `analysis-status.json`, `manifest.yaml`, `summary.tsv` and any differences from stored flags before continuing.

| Exit | What to do |
| --- | --- |
| 0 with warnings | Inspect discrepancies. Restore the original unsubsetted export before interpreting a disagreement. Blank comparison fields mean no stored reference. For `NO_RESULT`, stop downstream analysis and review the panel and recorded thresholds. |
| 3, SKIP3 | Restore the readable H5 or its all-barcode layer. Called cells alone cannot reconstruct selection. |
| 2, FAIL2 | Check release, grouping, dimensions, IDs, layer types and values. Retry with a supported file and a fresh directory. |

## DNA cell completeness

The [v2 cell-calling description](https://support.missionbio.com/hc/en-us/articles/360042381634-Step-5-Cell-calling) motivates the calculation. The strict comparisons and the per-barcode coverage rule below are implementation choices checked against stored decisions. They may differ across releases.

1. Read `all_barcodes/dna_read_counts/layers/read_counts` in row blocks. Include a barcode as a candidate when its total exceeds eight times the number of amplicons.
2. Set the threshold to 20% of the overall mean count in the candidate matrix, including zeros. A working amplicon has a candidate mean above the threshold.
3. Require counts above that same threshold in at least 80% of working amplicons. With no working amplicons, no barcode passes. Compare against `ra/cellfinder_pass` where present.

`amplicons.tsv` lists candidate totals, means and working flags. `barcodes.tsv` preserves original `ra/barcode` strings, candidate totals and call comparisons. Its `positive_cell` column repeats the 80% check with any positive read count as coverage. These calls can differ substantially. A joint DNA and protein run may apply additional selection.

Use nonnegative integer counts up to 2,147,483,647. Limits are two million rows, 100,000 columns, one billion entries and 50 million entries among candidates.

## Genotype quality

Read `assays/dna_variants` with raw `NGT`, `DP`, `GQ`, and percent `AF` layers, `ra/barcode`, `ca/id` and six scalar metadata cutoffs. Use the [H5 schema](https://missionbio.github.io/mosaic/v2.4.1/4_data_structure.html) to inspect the export. The order of operations below was inferred from the controls. The numbers in parentheses are from the v2.0.2 AML cell-line file. Other input files supply their own values.

1. Require at least `mutated_cells_cutoff` percent (1%) of all rows with NGT 1 or 2. Zero means reference and 3 means unknown.
2. In candidate columns only, mask calls below `dp_cutoff` (10) or `gq_cutoff` (30), or calls with nonzero NGT below `af_cutoff` (20%). Do not count an unknown genotype as a mutation.
3. Retain columns with at most `missing_cells_cutoff` percent masked rows (50%). Retain cells with at most `missing_variants_cutoff` percent masked calls across those columns (50%). Reapply the mutation threshold using unmasked mutations and the retained cell count.
4. Compare the resulting masks and retention with optional `FILTER_MASK`, `ra/filtered` and `ca/filtered` (1 means excluded). The median mutation count on the retained rectangle uses the original genotypes.

Inspect `variants.tsv` and `cell_qc.tsv` for each decision. The maximum matrix is 200,000 rows by 100,000 columns, subject to 100 million entries in total. The commands refuse larger files. Do not split a matrix to bypass these limits because the denominators change.

**Choose a matrix explicitly.** Both outputs contain the same retained cells and variants. `cells.tsv` retains original 0/1/2 calls and represents NGT 3 as `NA`. `masked.tsv` additionally sets low-quality calls to `NA`. If no rectangle survives, neither file is written.

```sh
java -jar omicsmatic.jar clone-tracking cells --input variant-review/masked.tsv --markers reviewed.tsv --filter both --out profiles-masked
```

Provide independent matching marker annotations using [the clone tracking format](clone-tracking.md). Study-level VAF is a fraction in that file, separate from the per-call percent AF above. Review coding, intronic and nonsynonymous annotations and IGV decisions. Compare `both` and `either` interpretations of low VAF (below 1%) and low call rate (below 50%) in separate directories. Check complete-cell denominators for each matrix. A shared profile alone cannot establish lineage.

## Reproduce the checks

Use Python 3.11+ with NumPy and h5py. Tests used Python 3.14, NumPy 2.4.4 and h5py 3.16.0. The [verifier](tapestri/verify.py) pins the byte lengths and SHA-256 of the three controls. Download once or provide the three named files locally. The second command runs offline, uses temporary output folders and writes an aggregate JSON report. If installation or download is unavailable, skip the independent comparison and report it as unverified.

```sh
python docs/literature/tapestri/verify.py --fetch controls
python docs/literature/tapestri/verify.py --inputs controls --jar omicsmatic.jar --out checks.json
```

| Public control | Comparison |
| --- | --- |
| [Mission Bio four-cell-line mixture](https://zenodo.org/records/24992360), `amlmix.h5`, CC BY-SA 4.0 | All 313,882 barcode flags matched. Of 127 amplicons, 122 were working. The DNA rule retained 1,313 cells. The one-read sensitivity check retained 1,460. |
| [KaryoTap experiment 1, panel v1](https://zenodo.org/records/11094529), `panelv1.h5`, CC BY 4.0 | All 1,115,929 barcode flags matched. The DNA rule retained 3,555 cells and the sensitivity check retained 6,398. **Panel uniformity differed.** The calculation gives 282/330 versus a stored fraction equivalent to 283/330. The [paper's downstream selection](https://pmc.ncbi.nlm.nih.gov/articles/PMC11463636/) is a separate step. Only cell selection was tested for this panel. |
| [Mission Bio reduced PBMC example](https://github.com/MissionBio/mosaic-jupyter/blob/4589bf6fe99af1a318193500a5d87f8fe8612aa9/exampleH5/2pbmcmix.h5), `pbmc.h5`, v2.0.1 | All 12,186 mask bits set in the reduced matrix matched. **11 cell flags and four metadata values differed.** The export has only 21 columns while metadata reports 59 passing variants. The calculation retains 3,746 cells versus 3,741 recorded. Obtain the original export before using those decisions. |

The v2.0.2 mixture has 1,313 cells and 27,719 variants. All 36,395,047 mask positions and all stored cell and variant flags matched. There were 191 initial candidates, 96,491 masked positions and 129 first-pass variants. The retained matrix contains 1,287 cells and 40 variants. The stored median counts of 76 before selection and 17 on the retained rectangle were reproduced.

The [cell check](tapestri/check_cells.py) compares all barcode and amplicon rows and retained count vectors. It records any explicit `-1` suffix mapping needed for comparison. The [variant check](tapestri/check_variants.py) independently recalculates decisions and both matrices. **Check the denominator before comparing profiles.** With all 40 markers selected using synthetic annotations, 1,052 of 1,287 cells had complete original calls. Only 13 had complete masked calls. This tests the import and missing-data rules. It cannot establish patient clone frequencies. A passing report means Java agreed with these independent calculations. Consult the recorded discrepancies for agreement with stored vendor results.
