# Original GTDB-Tk workflows

For existing classifications, use the [Java report reader](NATIVE.md). The two original workflows require a separately installed GTDB-Tk executable, its dependencies and a matching reference package. OmicsMatic supplies the adapter.

- `gtdbtk classify-original` requests classification summaries. For 2.x, select exactly one of `--mash-db FILE`, `--build-mash-db true` or `--skip-ani-screen true`. Omit these settings for 1.x.
- `gtdbtk denovo-original` requests a decorated tree. It also needs `--domain bacteria` or `--domain archaea` and a rank-prefixed `--outgroup` taxon.

Use `gtdbtk --help` for available options. Both commands expect `--genomes DIR` with one assembled genome per FASTA file, `--runtime-version` and a new `--out` directory. The default filename suffix is `fna`. Set `--extension` without a leading dot. Use distinct file identifiers without whitespace or tree punctuation.

| Program version | Default reference | Additional supported choice |
|---|---|---|
| 1.3.0 | r95 | |
| 1.6.0 | r202 | |
| 2.3.2 | r214 | `--reference-release r207` with the v2 package |
| 2.4.0 | r220 | |

Use `--executable PATH` to select the program and `--data DIR` to select its reference directory. The adapter also recognizes `GTDBTK_DATA_PATH`. The reference must declare the selected release in `metadata/metadata.txt`.

## Check the outcome

Review `analysis-status.json`, any `WARNINGS.md` and `genome-status.tsv` on success. The last file reconciles submitted IDs with reports or tree tips. A missing tip can reflect the selected domain or filtering. Inspect the original summary or decorated tree before interpreting omissions.

**Exit 3** signals an unavailable prerequisite or no usable classification. Check the input directory, suffix, program version and reference metadata. Review `runtime.log` and `upstream.log` when available for missing dependencies or filtered genomes.

**Exit 2** signals invalid options or inputs, a failed run, or incomplete or inconsistent products. Check the reported cause and upstream log. Correct it and retry in a new output directory.
