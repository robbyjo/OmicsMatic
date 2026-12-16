# RSQLite compatibility for an R015 MODULE database

[Rossi et al., Nature Genetics](https://doi.org/10.1038/s41588-026-02646-3)
distributed prediction models as SQLite databases. Their
[MODULE extraction script](https://github.com/fabiana1rossi/coTWAS/blob/088fed14499626694aec303f6924164674c54a3a/STEP5.Match_Geno/3.Extract_MODULE_DB_info.R)
opens the per-network databases with RSQLite and reads the `extra` and
`weights` tables. The Java command writes those tables and indexes for
one already selected region and network using SQLite JDBC. Training,
filtering for predictive performance, genotype matching and TWAS remain
upstream or downstream tasks.

## Build the database

```text
omicsmatic rsqlite module --extra extra.tsv --weights weights.tsv --out new-model
```

Supply UTF-8 tab-separated files with named headers. Preserve full precision
for numeric fields. For example, 17 significant digits suffice for binary64.
Each gene has one summary and its corresponding nonzero coefficients.
The following two header lines belong to separate files, in command order.

```text
gene	genename	gene_type	network	module	alpha	lambda_min_mse	n_snps_in_window	n.snps.in.model	pred.perf.R2	pred.perf.pval	pred.perf.qval
gene	rsid	varID	ref_allele	eff_allele	weight	network
```

* Use one consistent `network`. Supply nonnegative penalties, probabilities
  in [0, 1], and positive counts. `n.snps.in.model` must equal the number of
  nonzero weights for this gene and cannot exceed `n_snps_in_window`.
* Use `NA` for absent `pred.perf.qval`. The released column has INTEGER
  affinity and missing values are SQL NULL. Each retained gene and `varID`
  pair must be unique. Reference and effect alleles must differ.
* The output `model.db` preserves input row order within each table after
  dropping zero coefficients. It includes the four released indexes.
  `manifest.yaml` records input hashes, the driver version and model counts.

**Check stderr and WARNINGS.md.** Zero coefficients are omitted with a
warning. Verify the selection counts. Missing inputs or an unavailable
JDBC driver skip the analysis (3). Restore the indicated inputs or use
a package with SQLite JDBC and a writable temporary directory. Invalid
fields, inconsistent counts and duplicate retained keys fail the analysis
(2). Correct the data and retry in a new output directory. Neither failure
path should leave a partial database.

## Verify against the public AMY model

Use the original [Zenodo deposit](https://zenodo.org/records/18936827).
In `Data.zip`, extract `Data/predictive_models/MODULE.zip`, then
`MODULE/AMY/MODULE_AMY_network_caudate.db` (32,825,344 bytes).
The SHA-256 must be
`20c00e5d01f6aad22d8fc5bf4943ff4efa5f155e9c99d72f1b97351fd7983d38`.

```text
python docs/literature/rsqlite/verify.py --model MODULE_AMY_network_caudate.db --java java --jar omicsmatic.jar --rscript Rscript --work fresh-dir --receipt comparison.json
```

The comparator requires Python with SQLite and R with DBI and RSQLite.
Set `R_LIBS_USER` to the appropriate library directory when necessary.
Only the comparator uses R. Both the work directory and receipt must be new.

The verifier exports every row in rowid order with round-trip precision
and rebuilds the model through the CLI. Python's SQLite reader compares
integrity checks, declared column types and constraints, index names,
uniqueness, indexed columns and collation. It checks every row including
rowid, SQL NULLs, text, integer and exact binary64 values, plus every gene
and gene–variant key. The [R reader](rsqlite/reference.R) independently
compares both complete tables, including types, missing values and order.
Physical page layout and SQL identifier quoting can differ. Truncated and
missing inputs must produce exit codes 2 and 3 with no residual database.

**Version boundary.** The paper reported RSQLite 2.4.7. The compatibility
check used R 4.6.1 with RSQLite 3.54.1 to read the original and rebuilt
1,079 summaries and 215,008 coefficients. R warned that the installed
RSQLite package was built under R 4.6.2. Both reads passed. This establishes compatibility
with that reader. It does not establish execution under RSQLite 2.4.7 or
replication of the trained models from participant data.
