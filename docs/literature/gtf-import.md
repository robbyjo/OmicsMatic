# Import a GTF and annotate gene results

Use `rtracklayer --method gtf` to build a gene-name lookup or attach names to results by exact **gene_id**. Use `--method gtf-ranges` for genomic intervals. Both operations stream the annotation in Java. [Signal tracks, liftOver and the pausing analysis](../rtracklayer.md) have separate input and R requirements.

**Match the annotation release to the experiment.** Different version suffixes may represent different annotations. The command preserves suffixes, chromosome names and gene identifiers. It never joins on gene name or silently falls back to a versionless identifier.

## Run the included example

From the project root, substitute your jar path if needed. Start with fresh output directories. These [four annotation records](../../examples/rtracklayer-gtf/annotation.gtf) and [three input rows](../../examples/rtracklayer-gtf/results.tsv) are synthetic.

```sh
java -jar build/cli/omicsmatic-0.4.1.jar rtracklayer --method gtf --gtf examples/rtracklayer-gtf/annotation.gtf --results examples/rtracklayer-gtf/results.tsv --out named --no-config --no-log
java -jar build/cli/omicsmatic-0.4.1.jar rtracklayer --method gtf-ranges --gtf examples/rtracklayer-gtf/annotation.gtf --attributes gene_id,gene_name,transcript_id --out intervals --no-config --no-log
```

The lookup contains three pairs. The repeated pair for `g.1` occurs once. `h.2` matches two different names, so both are returned. `g` remains unmatched. The join yields four rows.

**Read `join-audit.tsv` before summarizing.** Grouping the four rows as if they were independent observations would count one measurement twice. Use the original `input_row` to track each measurement.

## Input and output

Supply an unquoted UTF-8 results table with a header and a nine-column, tab-separated GTF. Gzip inputs ending in `.gz` are supported. In the GTF, quote string attribute values such as `gene_id "ENSG00000223972.5";`. The reader also accepts single unquoted tokens. It skips comments and standalone track and browser directives. It rejects GFF3. Lines have a two-million-character limit.

| Operation | What is written |
| --- | --- |
| `gtf` | `genes.tsv` holds distinct `gene_id`, `gene_name` pairs in first encounter order across **all** feature types, including transcripts and exons. `gene-status.tsv` flags missing fields by one-based pair number. Both attributes must occur in the file. |
| `gtf --results FILE` | `annotated.tsv` preserves input fields, row order and repeated keys. Matching names follow pair order. `join-audit.tsv` records one-based input, output and pair rows, the number of matches, and whether a missing name reflects an unmatched ID or a missing annotation. |
| `gtf-ranges` | `ranges.tsv` has one record per interval. The fixed fields are `seqnames start end width strand source type score phase`. Choose comma-separated attribute names with `--attributes`. The defaults are `gene_id,gene_name,transcript_id`. |
| Both | `types.tsv` lists the number of source records per type. The manifest records SHA-256 input hashes, counts and repeated attribute keys. Read `analysis-status.json` and `WARNINGS.md` for the outcome. |

The results table needs distinct, nonblank headers and an exact `gene_id` column. An existing `gene_name` becomes `gene_name.x` and the annotation becomes `gene_name.y`. Resolve conflicting suffixes before joining. A blank key represents a missing value and can match a missing GTF key, as in the default local dplyr join. The literal text `NA` stays an identifier. Missing names print as `NA`. Inspect the status tables to distinguish them from a literal name.

Coordinates are one-based and inclusive. The dot strand becomes `*`. Missing score, phase, source and requested attributes print as `NA`. In range output this can coincide with literal text. Consult the GTF when the distinction matters. On repeated attribute keys the exported value is the last one in the record, matching the two tested rtracklayer releases. The Java reader also exposes all values in order through `GtfImport.Feature.attributes()`.

This is a text projection of the GTF fields. The command does not check chromosome lengths against an assembly or infer R column types for arbitrary metadata. It accepts up to 256 requested attributes, 100,000 feature types and 2 million distinct annotation pairs. Joins are bounded at 10 million output rows and 4 billion output characters. Allow heap for the distinct pairs and disk space for the expanded tables.

**SKIP3** means an input is missing. Restore the required file. **FAIL2** means an input, option or output path failed validation. Check the named row or field, file encoding and available space. Retry in a new directory. Failed and skipped attempts publish no analysis tables.

## What the study used

The [P032 study](https://doi.org/10.1038/s41586-024-08314-y) released [statistical analysis scripts](https://zenodo.org/records/13924126/files/Statistical_analyses.zip). Script 03, lines 25–29, imports the [GENCODE v41 basic chromosome annotation for GRCh38.p13](https://www.gencodegenes.org/human/release_41.html). The authors select `gene_id` and `gene_name` and take distinct pairs. Line 144 left-joins the lookup to differential-expression results. The version for this particular import is unreported.

The [comparison](gtf-import/RESULTS.json) uses all 1,968,859 source records. R and Java give identical ordered tables of 61,852 gene pairs. Each identifier has one name, but 122 names occur under multiple identifiers. The independent join uses the gene IDs from the [public RNA counts](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276096). All 61,852 IDs match exactly. The check preserves the original 96 sample columns and all 5,937,792 counts. It does not recreate the authors’ differential analysis or establish the file format used for R031.

## Repeat the comparison

Download the original [GTF](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_41/gencode.v41.basic.annotation.gtf.gz), [counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE276nnn/GSE276096/suppl/GSE276096_dedup_counts_all.csv.gz) and script ZIP. The [independent parser](../../tools/literature/gtf_import/studies.py) verifies their exact bytes. Run [reference.R](../../tools/literature/gtf_import/reference.R) twice on Linux with the installations indicated below. Use a separate, new destination per release. The older run uses R 4.3.3 and rtracklayer 1.62.0 with base R pair reduction. The current run uses R 4.6.2, rtracklayer 1.72.0 and dplyr 1.2.1. The original-package reads request only the fields needed for the lookup. The smaller range control uses a full import.

```sh
mkdir controls
"$R_162" --vanilla tools/literature/gtf_import/reference.R gencode.v41.basic.annotation.gtf.gz GSE276096_dedup_counts_all.csv.gz controls/1.62.0
"$R_172" --vanilla tools/literature/gtf_import/reference.R gencode.v41.basic.annotation.gtf.gz GSE276096_dedup_counts_all.csv.gz controls/1.72.0
python -B tools/literature/gtf_import/verify.py --gtf gencode.v41.basic.annotation.gtf.gz --counts GSE276096_dedup_counts_all.csv.gz --scripts Statistical_analyses.zip --original controls --jar build/cli/omicsmatic-0.4.1.jar --out checked
```

Set `R_162` and `R_172` to the corresponding Rscript executables. The [verifier](../../tools/literature/gtf_import/verify.py) needs Python 3.11 or newer with assertions enabled. It checks every projected interval independently, the full ordered mapping under both releases, all joined rows against dplyr, 512 original intervals plus five edge cases and six failure or skip paths. If original R packages are unavailable or installation is forbidden, skip the reference comparison. Neither native command requires those packages.
