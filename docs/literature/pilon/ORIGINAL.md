# Run one original Pilon polishing round

P102 (Zhang et al., DOI `10.1038/s41588-024-01957-7`) describes three Pilon 1.22 rounds after three Racon rounds on oilseed rape assemblies. Each `pilon polish-original` call runs **one** round. Supply your own official Broad Pilon 1.22 JAR through `--jar` or `PILON_JAR`. OmicsMatic checks its checksum and version.

```sh
omicsmatic pilon polish-original --assembly zs9-draft.fa --frags zs9-round1.bam \
  --jar pilon-1.22.jar --out zs9-round1
```

Use a DNA FASTA, optionally ending in `.gz`, and coordinate-sorted BAMs aligned to that exact draft. Each BAM needs an adjacent BAI. The command checks reference names, lengths and available `@SQ M5` values. Missing checksums trigger a warning. If recorded during alignment, supply the FASTA file hash with `--aligned-assembly-sha256`.

Choose `--frags`, `--jumps` or `--unpaired` by library type. Use `--bam` for automatic inference. For multiple files, `--libraries` accepts a TSV headed `type` and `bam`. Relative paths resolve from the TSV's directory.

Retain `pilon.fasta` and the default `pilon.changes` together. Review `unreported-differences.tsv` for additional base changes. Use [the Java reader](NATIVE.md) to audit the change file against both FASTAs. Remap the reads to the new FASTA and rebuild each index before another round.

**Zero reported edits** triggers a warning. The command keeps the checked FASTA. **SKIP3** means a prerequisite is unavailable. Restore the matching JAR, input files or BAI and confirm mapped reads are present. **FAIL2** means the run or verification failed. Check the draft, alignments and any `upstream.log`. Review `analysis-status.json` and any `WARNINGS.md`. Retry in a new output directory.
