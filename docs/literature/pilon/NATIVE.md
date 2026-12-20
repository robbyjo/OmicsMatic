# Check a Pilon change report

`pilon changes` reads the four-column change file from [one Pilon round](ORIGINAL.md) in Java. Use the complete input and output FASTAs from that round, before renaming or cropping any scaffold.

```sh
omicsmatic pilon changes --changes zs9-round1/pilon.changes \
  --draft zs9-draft.fa --polished zs9-round1/pilon.fasta --out zs9-check
```

Inputs may be plain text or gzip with a `.gz` suffix. Each record gives the draft coordinate, polished coordinate, old allele and new allele. Source coordinates are one-based and inclusive. A dot represents an empty allele at the boundary before the given position.

- `events.tsv` preserves the original coordinates and adds zero-based, half-open intervals.
- `scaffolds.tsv` and `summary.tsv` count reported events and affected bases. They do not estimate accuracy.
- `fasta-check.tsv` reports checks of the listed alleles and intervening bases. Omit both FASTAs for a report-only summary with a warning.

## P102 example

In the project's ZS9 oilseed rape plastome interval check, 688 first-round edits agreed with both FASTAs. The original Pilon output also changed T at draft position 32,880 to A at polished position 32,614 outside those edits. Strict checking fails here. Add `--unreported audit` and use a new output directory to inspect such differences in `unreported-differences.tsv`. Reported allele conflicts and unexplained length changes still fail.

## When there are no changes

An empty change file yields zero reported edits and a warning. Use both FASTAs to check for other differences. **SKIP3** means a file is missing. Restore the matching inputs. **FAIL2** means the check failed. Review the coordinates, allele spans and round pairing. Check `analysis-status.json` and any `WARNINGS.md`, then retry in a new directory.
