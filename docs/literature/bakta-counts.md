# Check Bakta RNA totals and the P054 quality labels

These two Java commands read completed reports. They run offline with Java 17 or newer. The [Microflora Danica study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823411/) used Bakta 1.8.1 with the full 5.0 database to obtain bacterial RNA counts. The supported Bakta operation is the five final RNA tallies. **Skip annotation.** Neither command generates features, fits models or establishes that the original run finished.

**Check WARNINGS.md and analysis-status.json.** An unavailable input skips the analysis (SKIP3). Supply a readable file when authorized. Invalid data or a disagreement with a supplied companion report stops the analysis (FAIL2). Check the filenames, versions and counts, then retry in a new output directory. Failed analyses publish no result tables. A successful comparison can still flag study discrepancies.

## Recalculate five RNA totals

Use the original final feature TSV with its six header lines. The optional text report must come from the same run. Both inputs may be gzipped. The example uses dummy rows. Save the first block as `features.tsv` with tabs and the second as `report.txt`.

```tsv
# Annotated with Bakta
# Software: v1.8.1
# Database: v5.0, full
# DOI: 10.1099/mgen.0.000685
# URL: github.com/oschwengers/bakta
#Sequence Id	Type	Start	Stop	Strand	Locus Tag	Gene	Product	DbXrefs
row1	tRNA	1	2	+	A	.	.	.
row2	rRNA	1	2	+	B	.	.	.
row3	tRNA	1	2	+	C	.	.	.
row4	tmRNA	1	2	+	D	.	.	.
```

```text
tRNAs: 2
tmRNAs: 1
rRNAs: 1
ncRNAs: 0
ncRNA regions: 0
Software: v1.8.1
Database: v5.0, full
```

```sh
java -jar omicsmatic.jar checkm2 bakta-counts --input features.tsv --out tally
java -jar omicsmatic.jar checkm2 bakta-counts --input features.tsv --summary report.txt --out checked
```

Open `counts.tsv`. Each matching row counts once, including repeated rows and rows with a pseudo label. The five exact Type values are `tRNA`, `tmRNA`, `rRNA`, `ncRNA` and `ncRNA-region`. Other types contribute zero. The example gives 2, 1, 1, 0 and 0. Only the second command checks these values against the report. Without it, reported and match are NA. Confirm that the source run included the intended categories before interpreting zeros. The [Bakta report writer](https://github.com/oschwengers/bakta/blob/v1.8.1/bakta/main.py) counts final type labels. This calculation cannot infer tRNA diversity or rRNA subtypes.

## Compare published numerical screens

Save this example as `groups.tsv`. The same command accepts the complete published `mags_shallow_all.tsv`. Extra columns are allowed. Each bin must be unique, with a published HQ or MQ label and a GTDB domain.

```tsv
bin	Completeness_CheckM2	Contamination_CheckM2	bakta_tRNA_all	bakta_tRNA_uniq	bakta_16S	bakta_23S	bakta_5S	barrnap_16S	barrnap_23S	barrnap_5S	uniq_trna_arc	MAG_status	gtdb_classification
A	93.5	3	27	18	0	1	1	1	1	0	0	HQ	d__Bacteria
B	90	4	41	20	1	1	1	1	1	1	18	MQ	d__Archaea
```

```sh
java -jar omicsmatic.jar checkm2 p054-quality --input groups.tsv --out survey
```

Read `screens.tsv` and the two-domain totals in `summary.tsv`. Each screen uses the supplied [CheckM2 scores](checkm2.md). The named screen uses Bakta rRNA counts and `bakta_tRNA_uniq` for bacteria, and barrnap counts and `uniq_trna_arc` for archaea. For sensitivity, the union screen accepts each rRNA type from either source. The tRNA column stays fixed. A has split evidence and changes from MQ to HQ under this alternative. B stays MQ because the high threshold is strict.

* HQ requires completeness above 90%, contamination below 5%, positive counts for 5S, 16S and 23S, and a published unique count of at least 18.
* Of the other rows, those at or above 50% completeness and below 10% contamination receive MQ. The remainder receive BELOW.
* **These are numerical screens.** The [MIMAG guidance](https://doi.org/10.1038/nbt.3893) calls for coverage of at least 18 of 20 amino acids. A count above 20 cannot represent that exact quantity. Verify the definition of uniqueness and the original evidence before assigning a quality category. Keep the publication's label.

## Results and limits

The [released table](https://doi.org/10.5281/zenodo.17162544) contains 19,253 rows. Each screen was independently recalculated in Python. Only the final status labels and aggregate counts are available here. The study comparison cannot validate the individual annotation calls.

| Domain | Rows | Published HQ | Named HQ | Union HQ | Unique count above 20 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Bacteria | 18,079 | 593 | 547 | 593 | 2,765 |
| Archaea | 1,174 | 96 | 96 | 96 | 283 |

The named comparison disagrees on 46 bacterial rows. In 44 of those, the alternate source alone covers all three rRNA types. In the other two, only the combined evidence covers all three. The union screen agrees with all published labels. This observation does not identify the authors' actual rule. The alternative was examined after observing the discrepancies.

## Repeat the independent checks

Use Python 3.11 or later. Replace JAVA and JAR with file paths. Each work directory must be new. Put the following inputs in `refs` with the indicated names.

* For the [software comparison](../../tools/literature/bakta/verify.py), use the pinned v1.8.1 [main.py](https://raw.githubusercontent.com/oschwengers/bakta/v1.8.1/bakta/main.py), [constants.py](https://raw.githubusercontent.com/oschwengers/bakta/v1.8.1/bakta/constants.py) and [tsv.py](https://raw.githubusercontent.com/oschwengers/bakta/v1.8.1/bakta/io/tsv.py). The checker uses only the original report formatting and counting expressions on synthetic rows. It tests plain and compressed tables, empty categories, malformed input, an absent file and a report mismatch.
* For the [study comparison](../../tools/literature/bakta/study.py), use [P054.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12823411.1/PMC12823411.1.xml) and `./Nitrifiers/data/mags_shallow_all.tsv` from the authors' [archive](https://zenodo.org/records/17162544/files/Nitrifiers.tar.gz?download=1). Save the table as `mags_shallow_all.tsv`. Both checkers verify input hashes before use.

```sh
python tools/literature/bakta/verify.py --refs refs --java JAVA --jar JAR --work controls
python tools/literature/bakta/study.py --refs refs --java JAVA --jar JAR --work study
```

Inspect `controls/comparison.json`, `study/study.json` and `study/P054-comparison.tsv`. The row comparisons are in `study/screen/screens.tsv`.
