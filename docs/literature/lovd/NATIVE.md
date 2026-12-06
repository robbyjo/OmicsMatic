# Reading a saved LOVD3 export

`lovd variants` projects the genome and transcript variant sections of a local LOVD3 full or gene download into `variants.tsv`. The reader accepts UTF-8 and gzip and preserves the original file order within each genome record. Export field names, join keys and escaping follow build 30. A supplied `--assembly` records the caller’s assembly label. An unspecified build stays empty. [Original download writer](https://github.com/LOVDnl/LOVD3/blob/759f5cdcd962325149f2ce7274f4a59897693e2a/src/download.php) · [LOVD export documentation](https://lovd.nl/3.0/docs/manual.html)

```sh
java -jar "$JAR" lovd variants --export gene-download.txt.gz --gene APC \
  --transcript NM_000038.6 --queries queries.tsv --out apc-lookup
```

The same numeric `id` joins `Variants_On_Genome` to `Variants_On_Transcripts`. Each transcript variant’s `transcriptid` then joins `Transcripts.id` to recover its gene and versioned accession. The output retains padded identifiers and source line numbers. The separate DBID groups source observations and can match multiple records. A genome record with two transcript links produces two rows. Genome-only records survive a projection without a gene or transcript filter. A link whose parent definition is absent remains visible with a missing-link status. The file’s `## Filter` is recorded in the manifest as provenance. [Source format and original fixtures](https://github.com/LOVDnl/LOVD3/tree/759f5cdcd962325149f2ce7274f4a59897693e2a/tests/test_data_files)

The source’s two-digit `effectid` records a reported and a concluded effect. Both digits are available separately for the genome and transcript. A clinical classification requires its own original field. Select the exact available column name with `--genome-class-column` or `--transcript-class-column`. The calculation preserves that literal value. Source HGVS strings, genomic positions and intronic descriptions keep their original meaning. The command performs exact matching without transcript remapping or sequence normalization. [LOVD effect fields](https://lovd.nl/3.0/docs/LOVD_manual_3.0.pdf#page=65)

For `--queries`, provide a tab-separated file with `query_id`, `namespace` and `value`. Optional columns are `gene`, `transcript` and `chromosome`. Each query ID is unique. The accepted namespaces are `record_id`, `dbid`, `hgvs_c` and `hgvs_g`. Supply the transcript accession for `hgvs_c` in the query or with `--transcript`. Supply the source chromosome label for `hgvs_g`. Query order is preserved, and `matches.tsv` reports every matching output row and explicitly identifies missing and nonunique keys.

The independent verifier compares all projected fields and exact queries with four original files, including the LOVD2-to-LOVD3 converter’s output. Its inputs come from the official regression suite. The distinct `study-apc` and `study-jag1` operations read published human study workbooks. [Verifier](../../../tools/literature/lovd/native_variants.py)
