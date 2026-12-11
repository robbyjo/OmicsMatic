# Mondrian single-cell whole-genome workflows

The P011 authors used Mondrian within Isabl for BWA-MEM alignment and joint DeStruct calling across four human cancer cell-line populations. The article gives no Mondrian release number. OmicsMatic supplies a Cromwell launcher for the alignment and DeStruct entry points from v0.0.93, plus Java commands for input review, breakpoint reports and deposited BAM evidence. [Article and source evidence](ARTICLE-SOURCE.json) · [Authors’ workflow](https://github.com/mondrian-scwgs/mondrian/tree/ee04cc070212faea9ea6b7b3f83cfa97bf7b66cb) · [Study data and limits](PAPERS.md)

## Run the original workflow

Restore the release WDLs and their dependencies from the project root. Supply a compatible Cromwell JAR and a backend configured to run the author images. Install dependencies on a machine where you have permission to do so. The release manifest records the source hashes. [Source manifest](WDL-SOURCES.json) · [Setup and qualified execution backends](UPSTREAM.md)

~~~sh
python3 tools/literature/mondrian/restore_wdls.py --out mondrian-source
java -jar omicsmatic.jar mondrian run --workflow breakpoint \
  --source-dir mondrian-source --cromwell cromwell-66.jar \
  --backend-config backend.conf --inputs joint-inputs.json --out joint-result
~~~

Use `--workflow alignment` with an `AlignmentWorkflow` input JSON for per-cell paired FASTQ. The released `DestructWorkflow` takes one tumour/normal BAM pair, indexes, library metadata, sample IDs, reference files and chromosomes. The paper describes a joint call across four populations. Repeating that call requires the study’s original joint configuration. The paper’s separate Isabl deployment also remains unavailable. Relative input paths resolve against the directory containing the input JSON. The `mondrian manifest` command lists file roles and sample or cell identifiers before execution. [Input and report schemas](NATIVE.md)

Completed runs write the declared products under `products/`. Read `products/outputs.json` for their relative paths or remote URIs. The run also writes Cromwell metadata, stdout, stderr and an analysis status. Engine diagnostics can include local paths. Keep those files with the run.

**If a run is skipped (exit 3)**, read `WARNINGS.md`, restore the named input or dependency, and retry in a new output directory. **If a run fails (exit 2)**, inspect `WARNINGS.md`, the Cromwell logs and any `task-diagnostics.txt`. Fix the reported configuration or input before retrying. Only use a scientific output after confirming its successful analysis status.

The two-cell alignment control used 8,519 paired reads and produced all 15 declared outputs. The authors’ comparator passed all 92 comparable alignment-metric fields and all 306 GC-metric fields. [Alignment control and measured differences](ALIGNMENT-CONTROL.json)

The breakpoint control recovered all 216 published somatic calls. Its indexed VCF contained 264 records on chromosome 20 and 86 on chromosome 21. Java and the original workflow agreed on all 313 prediction–cell groups and 3,868 distinct read contributions in the fresh caller output. [Original workflow comparison and recovery](UPSTREAM.md)

## Review the deposited BAMs

The `bam-audit` command compares three independently recorded identifiers: cells declared in BAM header comments (`@CO CB:`), cells observed in alignment tags (`CB`) or read names (`:CB_`), and cells in the released breakpoint-support table. The audit keeps tag/name disagreements and source-specific counts. The default sample is the first 1,000 records in file order. Set `--records 0` for a header-only audit. [How to produce the released cell roster](PAPERS.md)

~~~sh
java -jar omicsmatic.jar mondrian bam-audit --bam SRR39951680.prefix.bam \
  --prefix true --records 1000 --cells p011-inputs/cell-support.tsv \
  --run-accession SRR39951680 --out bam-review
~~~

Use `--prefix true` for an unchanged leading byte range. A range must contain the complete header and enough readable records for the requested sample. For P011, the four public 4 MiB ranges capture the headers and sampled alignments. Genome-wide alignment rates and per-cell coverage require a suitable full-file analysis. The output includes the reference dictionary, read groups, program names and versions, per-cell counts and a JSON summary. [Range fetcher](../../../tools/literature/mondrian/fetch_study_bam_ranges.py) · [Independent samtools comparison](../../../tools/literature/mondrian/check_bam_audit.py)

## Cells in the four study BAMs

Every cell in the released breakpoint-support table appears in the corresponding deposited BAM header. The headers declare 138 additional run–cell entries. Across the first 1,000 records per BAM, all 4,000 alignments carry cell and read-group tags. Read names in this sample carry no `:CB_` suffix. Program records and cell declarations describe the deposited, merged files. [Independent comparison](BAM-AUDIT.json) · [Public input ranges](STUDY-REFERENCES.json)

| Run | Header cells | Cells with released support | Header only | Distinct CB tags in first 1,000 records |
|---|---:|---:|---:|---:|
| SRR39951680 | 925 | 888 | 37 | 407 |
| SRR39951681 | 924 | 869 | 55 | 388 |
| SRR39951682 | 923 | 896 | 27 | 400 |
| SRR39951683 | 924 | 905 | 19 | 409 |
