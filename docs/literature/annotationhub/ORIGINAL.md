# Original AnnotationHub discovery and retrieval

P227's public RNA-seq workflow queries for `Ensembl 99 EnsDb` and `Homo sapiens`, opens the first result, and maps transcripts to genes. Its methods name AnnotationHub 2.18.0, BiocFileCache 1.10.2 and BiocGenerics 0.32.0. In R 3.6.3 with Bioconductor 3.10 the original query selected **AH78783**, the sole match among 48,092 records at the default snapshot of 2019-10-29. AnnotationHub 4.2.0 also selected AH78783. [Bioconductor AnnotationHub](https://bioconductor.org/packages/AnnotationHub/) · [Original resource](https://annotationhub.bioconductor.org/fetch/85529)

The human GRCh38 Ensembl 99 database is 387,170,304 bytes. With ensembldb 2.10.0 the original `transcripts(ed, return.type="DataFrame")[, c(9,7)]` selects **tx_id_version** and **gene_id**, spanning 250,641 transcripts and 67,998 genes. The application also checks `BiocGenerics::organism(ed)`. The generic belongs to BiocGenerics and the EnsDb method to ensembldb. It returns `Homo sapiens`. The authors' script does not explicitly call this extra check. [Verified sources and GCS restore commands](ORIGINAL-REFERENCES.json)

## Run the study query

Write the following two lines to `paper-patterns.txt`.

```text
Ensembl 99 EnsDb
Homo sapiens
```

```sh
java -jar omicsmatic.jar annotationhub query-original --patterns paper-patterns.txt --cache ./cache310 --rscript /private/ah310/r/bin/Rscript --r-library /private/ah310/library --out query-99
java -jar omicsmatic.jar annotationhub fetch-original --id AH78783 --cache ./cache310 --rscript /private/ah310/r/bin/Rscript --r-library /private/ah310/library --out human-99
```

Query applies the original case-insensitive R regular expressions with AND, then any exact `--species`, `--genome` and `--rdataclass` filters. Inspect `records.tsv` for accession, title, provider, organism, assembly, class, date and resource path. Fetch accepts one accession. It writes the original file as `resource.sqlite` for EnsDb or `resource.bin` for another single-file resource and reports SHA-256 in the manifest. EnsDb also goes through the original `[[id]]` R method. Other resource classes retain their distributed byte format.

Online execution can create or refresh the supplied cache. `--offline true` selects the upstream localHub view of cached resources. Populate the cache first. See `settings.tsv` for the effective snapshot, visible catalog size and package versions. The historical constructor can probe connectivity. Its explicit snapshot setter consults Bioconductor release metadata. Keep separate caches for distinct package releases. The paper did not publish its original cache or an explicit snapshot date.

## Private installation

```sh
python3 tools/literature/annotationhub/runtime_install.py --micromamba /path/to/micromamba --download --prefix /private/ah310
```

This recreates the explicit Linux x86-64 R 3.6.3 environment, checks six original source archives, installs them into a private library, and verifies package loads plus a genuine cache lookup. For an existing compatible R 3.6 environment use installer option `--rscript /path/to/Rscript`. Use `--sources DIR` to install from the six files restored using the reference manifest. The compatible dependencies include dplyr 0.8.5 and dbplyr 1.4.4. A tested dplyr 1.0.6/dbplyr 2.1.1 pairing permitted loading the original packages but failed during the historical `filter_` database lookup.

The original DESCRIPTION files specify Artistic-2.0 for AnnotationHub, BiocFileCache and BiocGenerics, GPL (>=2) for tximport, and MIT with the bundled license file for dplyr and dbplyr. The catalog identifies Ensembl as the annotation data provider.

The command defaults to AnnotationHub 2.18.0. For an installed 4.2.0 environment select `--version 4.2.0` and its own R/library paths. You can also set `ANNOTATIONHUB_RSCRIPT` and `ANNOTATIONHUB_R_LIBRARY`. To restore offline access, retain or regenerate the original BiocFileCache database, search index and resource payloads. Selecting an earlier snapshot in 2.18.0 rebuilds its shared local index. A later offline lookup can therefore return zero matches even with the resource present. Reopen the default snapshot online before returning offline. The raw catalog alone supports the project's native catalog reader. Original online query and fetch regenerate the content of the local R cache. [Source and reference restoration](ORIGINAL-REFERENCES.json)

### Restore the archived references

After restoring the exact catalog and EnsDb using the reference manifest, run these commands with the matching R library. The recovery helper rebuilds the full release-specific index, registers the resource through BiocFileCache, and checks original query, resource identity and organism.

```sh
R_LIBS_USER=/private/ah310/library /private/ah310/r/bin/Rscript --vanilla tools/literature/annotationhub/runtime_cache.R annotationhub.sqlite3 EnsDb.Hsapiens.v99.sqlite restored-cache
java -jar omicsmatic.jar annotationhub fetch-original --cache restored-cache --id AH78783 --offline true --rscript /private/ah310/r/bin/Rscript --r-library /private/ah310/library --out restored-human-99
```

## Warnings and recovery

- **SKIP3** covers unavailable R or package versions, an incomplete offline cache, or an inaccessible network resource. Read `WARNINGS.md` and `original.log`, restore the named prerequisite, and retry into a new output directory.
- **FAIL2** covers invalid options, unsupported snapshot dates, a corrupt cache and absent IDs in the online view. Check the accession and snapshot, or restore a consistent cache. A missing ID in an offline view can still be present in the full catalog.
- An empty query writes the column header with an explicit warning and zero data records.
