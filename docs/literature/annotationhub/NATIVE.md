# Human transcript annotation with AnnotationHub

`annotationhub query` searches a complete AnnotationHub SQLite catalog with the visibility and metadata rules of AnnotationHub 2.18.0. `annotationhub tx2gene` reads a human EnsDb SQLite payload and exports a transcript-to-gene table for `transcript-import`. In study P227 the authors used AnnotationHub to select a database, then ensembldb to extract transcripts from it. [P227 publication](https://doi.org/10.1016/j.ajhg.2024.06.017)

## Select the Ensembl 99 human resource

Write the two expressions on separate lines in `patterns.txt`.

```text
Ensembl 99 EnsDb
Homo sapiens
```

```shell
omicsmatic annotationhub query --catalog annotationhub.sqlite3 --bioc-version 3.10 --patterns patterns.txt --out ensembl99-query
```

The versioned catalog identified AH78783, “Ensembl 99 EnsDb for Homo sapiens,” on GRCh38. The catalog’s addition date was 2019-10-29. The EnsDb metadata gives a database creation date of 2020-02-03. These are dates from the two separate resources. The query returns the full ordered hit list. The authors took its first element.

- `resources.tsv` gives the accession, title, data provider, species, assembly, resource class, addition date, and path. `metadata.tsv` also includes description, tags, maintainer, taxonomy and source information. The manifest identifies the catalog checksum, effective snapshot and number of visible and matched records.
- The default snapshot is the latest recorded catalog date on or before the release date. An explicit `--snapshot YYYY-MM-DD` can move back within the release’s allowed range. For a Bioconductor release other than 3.10, give the official release date with `--bioc-version` and `--release-date`. The command implements released-version visibility. [Bioconductor release dates](https://bioconductor.org/about/release-announcements/)
- The ordinary-resource filter checks the version and addition/removal dates. On the recorded removal date a resource ceases to be visible. OrgDb has a separate original rule that selects the release-specific, currently unremoved entries regardless of their addition date.
- Regular expressions search the combined 15 metadata values, including the tags and child records. The accession is an R row name outside this search text. The default combines all expressions and ignores case. `--match any` and `--ignore-case false` change those choices. Use portable literals, brackets, ordinary repetitions, grouping and alternation. Locale-dependent R character classes, backreferences and Perl/Java-specific extensions are outside this interface.
- `--species`, `--genome` and `--rdataclass` perform exact, case-sensitive field selection in addition to the metadata search. With no patterns the command lists all visible resources that pass the field filters. A search with zero hits writes header-only tables and a warning.
- Use a stable standalone copy of the catalog or EnsDb. A SQLite backup of a live database includes committed changes from its write-ahead log. The Java commands use read-only connections and flag outstanding nonempty transaction sidecars.

## Export and match transcript IDs

```shell
omicsmatic annotationhub tx2gene --ensdb EnsDb.Hsapiens.v99.sqlite --out ensembl99-mapping
omicsmatic annotationhub tx2gene --ensdb EnsDb.Hsapiens.v99.sqlite --ids selected-transcripts.txt --out selected-mapping
```

The study selected columns 9 and 7 from the DataFrame returned by `ensembldb::transcripts(edb, return.type="DataFrame")`. In AH78783 these are **tx_id_version** and **gene_id**. Its first row maps `ENST00000387314.1` to `ENSG00000210049`. The historical reader returns 250,641 transcript rows spanning 67,998 genes, ordered by transcript start with database order retained for ties. The default Java export preserves those transcript versions and source order. For quantifiers that use unversioned transcript IDs, explicitly select `--id-column tx_id`.

- `tx2gene.tsv` uses the two headers `transcript` and `gene` expected by OmicsMatic’s transcript importer. `author-tx2gene.tsv` uses the source column names. Both contain the same row values.
- `--ids` reads one exact identifier per line. The mapping retains each selected transcript once in database order. `matches.tsv` records every requested row in input order, including repeats and unmatched IDs. An unversioned request for a versioned transcript is an unmatched row.
- A repeated transcript identifier or missing gene assignment causes a failed mapping and identifies the input issue. The transaction publishes a status and diagnostic before any partial scientific tables can reach the output. An unrestored input produces SKIP3.

`query-original` and `fetch-original` run the upstream R operations. The separate BiocFileCache commands inspect cached paths. Quantification import and gene-level aggregation run through the existing transcript importer. [AnnotationHub 2.18.0](https://bioconductor.org/packages/3.10/bioc/html/AnnotationHub.html) · [ensembldb](https://bioconductor.org/packages/3.10/bioc/html/ensembldb.html)

The independent comparison covers the historical catalog’s 48,092 visible accessions, all 16 exported metadata fields, the effective snapshot and the prior day, missing assembly labels, both 250,641-row transcript ID conventions, and repeated or unmatched input IDs. [Native comparison](NATIVE-QUALIFICATION.json) · [Original resource fingerprints and restore commands](ORIGINAL-REFERENCES.json)
