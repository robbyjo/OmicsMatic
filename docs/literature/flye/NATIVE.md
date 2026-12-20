# Inspect a completed Flye plant assembly

`flye inspect` reads the final Flye report in Java. If you need to generate the report first, see [Run the original Flye assembler](ORIGINAL.md).

```sh
omicsmatic flye inspect --info zs9-flye/assembly_info.txt \
  --assembly zs9-flye/assembly.fasta --out zs9-inspection
```

Use a new output directory. Both inputs accept plain text or gzip with a `.gz` suffix. Supply the final FASTA from the same run to verify each fragment's ID and length. The first word of each FASTA header identifies the fragment. Omitting `--assembly` leaves FASTA concordance unchecked and generates a warning.

- `fragments.tsv` preserves report order, coverage, flags and signed graph paths. A `??` marks a gap. A terminal `*` marks a graph endpoint. The seven-column report uses `+` and `-` flags and lacks alternative groups. The eight-column report uses `Y` and `N` and includes `alt_group`.
- `summary.tsv` counts fragments, gaps and edge visits. Fragment N50 is the length at which descending cumulative lengths first **exceed** half the total. Mean coverage is the length-weighted average rounded down.

## P102 example

In the project's oilseed rape ZS9 plastome interval check, Flye 2.4.1 reported one linear fragment of 51,222 bp. Its fragment N50 was 51,222 bp and reported coverage was 56. This comparison covers a selected interval. The six deposited nuclear assemblies identify Canu 1.8.

## When a check stops

Read `analysis-status.json` and any `WARNINGS.md`. **SKIP3** means a missing file or a recognized report header with no fragments. Restore the complete output before retrying. **FAIL2** means the check failed. Verify the report schema, unique IDs and FASTA lengths, then retry in a new directory. A header-only report supplies no N50.
