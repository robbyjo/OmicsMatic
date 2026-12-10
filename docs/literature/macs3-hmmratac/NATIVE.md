# MACS3 paired-fragment filtering and saved-model decoding in Java

P023 used MACS3 3.0.3 to remove duplicate fragments and call accessible chromatin in human ATAC-seq. OmicsMatic provides a Java duplicate filter, a Java decoder for a saved model, and an adapter for the full upstream caller. [Paper](https://doi.org/10.1038/s41586-025-09866-3) · [Installation and full peak calling](ORIGINAL.md)

## Pool paired libraries and remove duplicate fragments

```sh
java -jar omicsmatic-0.4.1.jar macs3 filterdup \
  --input lane1.bam lane2.bam --format BAMPE --gsize hs --out dup-filter
```

The filter pools both libraries before computing the duplicate cap. The default `--keep-dup auto` uses the total number of eligible fragments, the effective genome size and the MACS3 binomial tail cutoff of 0.00001. Supply an integer for a fixed cap or `all` to retain all eligible copies. A BAM record bearing the duplicate flag is still eligible under MACS3's paired-fragment selection. For existing intervals, use the MACS three-column fragment format with `--format BEDPE`.

Read `summary.tsv` for the chosen cap and parsed, retained and removed counts. `fragments.bedpe` contains one line per retained fragment. Chromosomes have deterministic order. OmicsMatic sorts the coordinates within each chromosome using temporary disk space beside the output. Use `--dry-run` if only the counts are needed.

## Decode a saved model

```sh
java -jar omicsmatic-0.4.1.jar macs3 hmmratac-decode \
  --model run_model.json --bins run_training_data.txt \
  --lengths run_training_lengths.txt --out decoded-training
```

The model supplies the emission family, bin size, start and transition probabilities, and identities of its three biological states. Each bin row contains a chromosome, end coordinate and four signals in short, mononucleosomal, dinucleosomal and trinucleosomal order. Each line of the lengths file gives the number of bins in one independent sequence. Preserve the order and boundaries from extraction. A chromosome can recur when the original program emits multiple batches.

Java computes posterior probabilities with the forward–backward algorithm for full or diagonal Gaussian covariance and independent Poisson signals. `posteriors.tsv` gives the probability of the open, nucleosomal and background states at every supplied bin. `states.bed` gives non-background intervals after MACS3's six-decimal state assignment. The example above decodes the exported **training regions**. For whole-library Java decoding, supply the **candidate bins and sequence lengths** used during whole-library prediction. Add `--fold-change fold-change.bdg --minlen 100` with the original fold-change track to emit scored peaks. The comparison script captures these upstream quantities. [Comparison script](../../../tools/literature/macs3_hmmratac/native_qualify.py)

## Independent numerical comparison

On public yeast ATAC-seq run SRR1822137, the original and native duplicate filters both read 467,908 fragments from each supported format. With an effective genome size of 12,100,000, the automatic cap retained 444,997 fragments. A fixed cap of one retained 414,968. Every within-chromosome row matched the upstream result under both caps and when retaining all fragments. [Six original comparisons](FILTERDUP-QUALIFICATION.json)

Each saved model decoded 605,941 candidate bins across 1,523 regions in the same yeast experiment. Java matched every six-decimal posterior, every emitted state interval and every narrowPeak field. The Gaussian model produced 1,605 peaks and the Poisson model produced 1,167. A separate positive control produced 39 peaks. [Numerical comparisons](NATIVE-QUALIFICATION.json) · [Build and regression tests](BUILD-FINAL.json)

## Warnings and recovery

- **Exit 3 — analysis skipped.** Restore the input file named in `WARNINGS.md`. For full peak calling, install the supported MACS3 release and set `MACS3_EXECUTABLE` or pass its path with `--macs3`.
- **Exit 2 — analysis failed.** Check the reported chromosome, row, format or model field. Sequence lengths must sum to the number of bin rows. Recreate bins from the matching model and signals if a sequence has no finite likelihood. Retry in a fresh output directory.
- **Successful call with zero peaks.** Examine the candidate regions, states, fold-change signal and minimum span. A failed upstream training run can retain its completed cutoff table under `diagnostics/`. [Original workflow and diagnostic modes](ORIGINAL.md)
