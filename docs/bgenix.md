# BGENIX variant indexing and extraction

Use this Java command to select reference markers from an existing BGEN file. The [R003 methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11387196/) credit BGENIX 1.1.7 and QCTOOLS 2.0.8 together in preparing BGEN files for an LD reference from 50,000 individuals. The commands below retain every sample in its original order. For an authorized participant subset, use [qctool subset](qctool.md) on the extracted regional BGEN and rebuild its index. The [R010 workflow](gwas-reference.md) follows this order.

```sh
java -jar omicsmatic.jar bgenix index --input reference.bgen --out indexed
java -jar omicsmatic.jar bgenix list --input reference.bgen --index indexed/data.bgen.bgi --include-ranges regions.txt --out preview
java -jar omicsmatic.jar bgenix extract --input reference.bgen --index indexed/data.bgen.bgi --include-ranges regions.txt --include-rsids markers.txt --exclude-rsids omit.txt --out subset
```

Use the path to your packaged JAR. Each output directory must be new. Range files take one inclusive interval such as `5:1285859-1285859` per line. Identifier files take one exact rsID per line. The chromosome text must match the BGEN, including leading zeroes. Coordinates use the input assembly. Blank lines are ignored and empty selectors fail.

* Include the union of the markers and ranges. With no inclusion file, start with all variants. Either exclusion file removes a match. Use `--exclude-ranges FILE` to remove intervals.
* The output order is lexical chromosome, numeric position, rsID, allele 1, allele 2, then input offset for ties. Repeated selectors select a row once. Separate records at different offsets remain separate.
* `variants.tsv` reports the original byte offsets, block sizes, allele count and first two alleles. `data.bgen` keeps all alleles and the original probability bytes. The header variant count changes. Reindex that file before another query. Preserve any external sample file.

The reader handles [BGEN](https://www.chg.ox.ac.uk/~gav/bgen_format/spec/latest.html) layouts 1 (plain or zlib) and 2 (plain, zlib or Zstandard). Indexed text must be UTF-8. The first two alleles are limited to 16 MiB each. The native [BGI schema](https://enkre.net/cgi-bin/code/bgen/wiki/The%20bgenix%20index%20file%20format) includes file size and the first 1,000 bytes. Queries open the index read-only, check that metadata when present and check every selected record against the source. This avoids a whole-file hash during random access. The manifest records the source under `bgen`, its size and modification time, selector hashes and product hashes. Rebuild the index after changing the source. Selection does not validate unselected entries or decompress probability payloads.

## Warnings and recovery

**SKIP3** means a required file or SQLite JDBC is unavailable. Restore the named file or use the full packaged JAR. **FAIL2** means the request could not be validated. Check ranges and file integrity, then rebuild the index from the same BGEN. Use a fresh output directory. Failed runs release no partial genotype files.

**Check WARNINGS.md before using results.** An empty Metadata table in an earlier writer index limits verification to selected records. Rebuild it for stronger checks. Zero matches produce a header-only result. Check labels, coordinates and assembly before downstream use.

See the [imputation guide](imputation-workflows.md) for companion commands.
