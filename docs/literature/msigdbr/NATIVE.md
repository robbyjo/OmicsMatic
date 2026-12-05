# Human msigdbr 7.5.1 queries

The Java command reads the human tables from the original CRAN release and returns one row per joined membership. Omitting the filters queries the complete release. The command supports exact category names and resolves subcategories inside that selection, first by full name, then by the text after the last colon. Matching is case-sensitive. [CRAN release archive](https://cran.r-project.org/src/contrib/Archive/msigdbr/) · [Original function](https://github.com/cran/msigdbr/blob/7.5.1/R/functions.R)

Prepare the private reference bundle once. The exporter uses base R and a SHA-256 utility when the installed R version lacks one. It verifies the release archive and its internal data file before exporting 32,880 gene sets, 3,906,883 memberships and 70,538 human identifiers. The normal query requires Java 21 and the exported bundle.

```sh
Rscript --vanilla tools/literature/msigdbr/export_7_5_1.R msigdbr_7.5.1.tar.gz /private/msigdbr-7.5.1
java -jar omicsmatic.jar msigdbr --bundle /private/msigdbr-7.5.1 --category C5 --subcategory BP --out bp.tsv
java -jar omicsmatic.jar msigdbr --bundle /private/msigdbr-7.5.1 --out human.tsv
```

The query joins memberships to gene identifiers and collects the distinct human Ensembl, symbol and Entrez combinations present in the selection. Joining those combinations back through the human Ensembl identifier can yield multiple rows per membership. Duplicate rows survive. Results use stable C-locale ordering by gene-set name, human symbol and projected symbol, with missing values last.

The 15-column UTF-8 TSV uses LF line endings. It distinguishes an empty field from the missing-value marker `\N`. The escapes `\\`, `\t`, `\r` and `\n` represent a literal backslash, tab, carriage return and line feed. Interpret these escapes once when reading text fields. The headers follow the original human output order. The release tables must be obtained under the relevant data terms and kept in a reference location appropriate for their use. [MSigDB terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp)

**Warnings and required actions.** Exit 3 identifies a missing or inaccessible bundle. Run the exporter on the original archive and check file permissions. Exit 2 identifies an invalid filter, mismatched reference checksum or output conflict. Check case and spelling, use a new output path and recreate a damaged bundle. The command publishes the result only after it has verified all three complete table digests. Cross-species ortholog conversion requires the original R software.
