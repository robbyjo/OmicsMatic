# Combine per-library CIRIquant results

Run `ciri matrix` on the per-library GTFs produced by CIRIquant. It implements the four CSV outputs of release 1.1.3's `prep_CIRIquant` helper. The command uses the back-splice junction (BSJ) values and junction ratios already reported by the quantifier. [Release source](https://github.com/bioinfo-biols/CIRIquant/tree/bc6739a7491a6712192af729a497e88fad8fe4c6)

```sh
java -jar omicsmatic-0.4.1.jar ciri matrix --samples samples.txt --out combined
```

Each nonblank line of the headerless sample list supplies a sample identifier, a GTF path, a group and optionally a subject. Separate fields with whitespace. Supply a subject on every row for paired metadata. Absolute paths give the same inputs when running from a different working directory. Use a new output directory.

| Output | Contents |
| --- | --- |
| `library.csv` | The GTF header's total, mapped and circular read values, sample group and optional subject. |
| `circ.csv` | Union of circle IDs with strand, circle type, gene ID, gene name and gene type. Missing gene attributes default to `NA`. |
| `bsj.csv` | Circle-by-library BSJ counts. |
| `ratio.csv` | Circle-by-library junction ratios. |

The helper orders sample names and circle IDs lexicographically. If a sample lacks a record for a circle found in another sample, both matrices contain `0`. An explicit measured zero in its own GTF is written as `0.0`. Use the GTF or raw CSV text when this distinction matters. Numerical import can collapse both representations to the same value.

For duplicate circle records in a sample, the final record supplies that sample's values. When annotations for the same circle differ, the final annotation in sample-list and GTF order is used. Java reports replacements in `WARNINGS.md`. Use consistent reference builds and annotations. An ambiguous relative path, malformed input or a mixture of paired and unpaired rows produces an error. Input identities are recorded in the manifest.

The GSE198945 cardiac release contains a BSJ matrix, which supports downstream abundance and prevalence checks. Separate measured HEK293 GTFs allow all four original matrix products to be tested directly. [Benchmark](REVIEW.md)
