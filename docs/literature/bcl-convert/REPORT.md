# Review BCL Convert demultiplexing results

```sh
java -jar omicsmatic.jar bcl-convert report \
  --input run/Reports/Demultiplex_Stats.csv --out new-report
```

Use the lane-level CSV from a completed conversion. This native Java command reads both the 3.6.3 schema, which includes Q30 base counts and mean quality, and the 3.9.3 schema, which includes two-mismatch counts and percentage fields. The comparison set includes both versions reported in the reviewed mouse studies. The public report examples come from the MultiQC test-data collection. [Illumina report fields](https://support-docs.illumina.com/SW/BCL_Convert/Content/SW/BCLConvert/BCLConvert_MetricsOutput.htm) · [Public fixtures at the pinned revision](https://github.com/MultiQC/test-data/tree/4159d29d23f07e6820f2aa4ef8d295623d8a3890/data/modules/bclconvert)

`rows.tsv` preserves all source fields and their order, including a blank index in an unindexed run. `summary.tsv` gives pass-filter read counts for the complete report, each lane and each SampleID. Its assigned fraction is the assigned PF count divided by the total reported PF count for the corresponding group. A zero denominator gives NA. These counts reflect the original report's unit of reads. Conversion to FASTQ read-pair, base or molecule counts would require additional information.

| Summary field | Interpretation |
| --- | --- |
| `pf_reads` | Sum of the vendor's reported PF read counts |
| `undetermined_pf_reads` | PF reads in rows whose SampleID is Undetermined |
| `assigned_pf_reads` | PF reads in the remaining sample rows |
| `assigned_*_index_reads` | Original barcode class counts summed over assigned rows only |
| `q30_pf_bases` | Sum of the reported Q30 PF bases across contributing rows, including Undetermined |

Some source reports place every Undetermined read in the perfect-index column. The original numbers remain visible in `rows.tsv`. A perfect count in an index-free row likewise retains its source meaning. A metric that the report omits or leaves incomplete is NA in the corresponding aggregate. Mean quality and source percentage fields remain available on each original row. Recalculating an overall mean quality requires the number of bases underlying each mean. The report must contain one row per lane, sample and index combination.

**For a skipped analysis**, restore the original report and rerun in a new output directory. **For a failed analysis**, consult `WARNINGS.md` for invalid counts, duplicate rows, or the missing columns. The independent comparison checks each projected field, all group totals and every assigned fraction. [Comparison script](../../../tools/literature/bcl-convert/verify_reports.py)

## Public comparison results

The packaged command matched all 4,876 source fields from 462 rows and all 266 run, lane and sample summaries. The public zero-assigned-yield example contains 1,288,866,297 passing reads, all marked Undetermined. The command retained that count and printed an action to check the indexes, their orientation and the original run reports. These fixtures are independent of the three papers. [Packaged comparisons](REPORT-VALIDATION.json) · [Reference restoration](ORIGINAL-REFERENCES.json)
