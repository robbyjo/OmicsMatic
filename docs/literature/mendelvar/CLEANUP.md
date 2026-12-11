# MendelVar cleanup and recovery

After the implementation and catalog reached GitHub main, cleanup recovered **4,063,383,552 bytes (3.78 GiB)**. Each figure is the change in available disk space measured during a separate removal.

| Removed items | Bytes recovered |
| --- | ---: |
| Windows qualification build | 802,598,912 |
| Three Gradle daemon logs | 61,440 |
| Linux original runtime and control files | 1,876,574,208 |
| Linux study comparison intermediates | 1,102,921,728 |
| Linux native validation files | 7,696,384 |
| Linux parent JAR and ontology copies | 273,530,880 |

Restore the article, workbook, public GWAS release and ontology files using their recorded versions and checksums. Rebuild the CLI from source. [Article and workbook](STUDY-REFERENCES.json) · [GWAS release](PUBLIC-GWAS-REFERENCE.json) · [Ontology files](ONTOLOGY-REFERENCES.json)

The project owner’s private handover contains the exact removal records and recovery locations for the Bristol control and retained scientific results. The public archive records provide the study table and keyword evidence checksums. [Study comparison archive](STUDY-RESULTS-ARCHIVE.json) · [Keyword evidence archive](NATIVE-STUDY-ARCHIVE.json)
