# Native snpAD genotype caller

`snpad call` converts per-site ancient-DNA read observations into a single-sample VCF v4.1. Use the error classes and genotype frequencies estimated for that sample or chromosome. The native implementation follows the MPI-EVA `snpAD-0.3.11.tar.gz` release, SHA-256 `9f068b5bfccd5f10b579d57ef56336e60e504b8304564d8808e9ca7b5802d371`. Its compiled programs report 0.3.11. Source files `snpAD/snpADCall.cc`, `Error.cc`, `VCFfac.cc`, `VCFfac_GL.cc` and `log_add.cc` define the inputs, posterior, likelihood and output fields. [Author distribution](https://bioinf.eva.mpg.de/snpAD/) · [Original method](https://doi.org/10.1093/bioinformatics/bty507)

```sh
java -jar omicsmatic.jar snpad call \
  --input chr21.snpAD --priors priors.txt --errors errors.txt \
  --name Vindija33.19 --out chr21-calls
```

The result is `chr21-calls/calls.vcf`. For end-to-end processing, `prepare-original` constructs read observations from an indexed BAM and matched FASTA, `fit-original` estimates the inputs to this caller, and `call-original` runs the original executable directly. [Workflow guide](WORKFLOW.md)

## Inputs and model

- Each input row starts with chromosome, one-based position and reference nucleotide, followed by observations such as `C:+:4` or `T:-:17`. The observed bases use reference orientation. The final integer selects an error profile in the range 0–255. An uncovered row is skipped. An empty line terminates input, as in the original, and produces a warning. Java accepts a final record without a trailing line break. Gzip-compressed tables can be supplied.
- Each headerless error-table row gives profile ID, true nucleotide, observed nucleotide and their conditional probability. When a cell appears twice, the final value prevails. Missing cells contribute zero. The fitted matrices carry both correct-read and substitution probabilities. The reverse-strand calculation complements both the candidate and observed nucleotide before consulting the same matrix.
- The first line of the priors file gives ten comma-separated probabilities ordered AA, CC, GG, TT, AC, AG, AT, CG, CT, GT. When the fit produces zero priors, supply the desired positive replacement with `--set-zero-priors P`. The replacement is applied only to zeros. The caller applies the supplied weights directly. It does not rescale the remaining entries.
- For a candidate genotype, each read contributes the log of the average emission probability from its two alleles. With `--ref-bias B`, the allele matching the reference has weight `0.5+B` and the other has weight `0.5−B`. Java accepts finite biases from −0.5 to 0.5. The default is zero. The most probable diploid genotype wins. Exact ties are resolved in prior-file order.

## Reading the VCF

`DP` is the observation count. `A`, `C`, `G` and `T` retain separate forward and reverse counts. By default, `PP` contains ten rounded Phred-scaled posterior probabilities in the prior-file order. `QUAL` uses the total posterior probability of all alternatives to the called genotype. `GQ` subtracts the smallest rounded PP from the second smallest. Their values can differ even at an unequivocal homozygous reference call.

`--pplog true` prints the natural log of each normalized posterior. The source continues to declare these values as integers in the VCF header and computes `GQ` from the Phred values. The native caller preserves that declaration. Tools that strictly validate VCF FORMAT types should use the default Phred output.

`--gl true` follows the release’s separate GL calculation. It gives AA unit prior, applies the other nine supplied priors and subtracts the minimum rounded score from PP entries 2–10 only. It computes the genotype and qualities from these mode-specific scores. The GL vector contains log10 likelihoods for the ten ordered VCF allele combinations, independent of the priors. A non-ACGT reference (`N`) yields ten `1.00` GL sentinels. Supplying both flags to the CLI writes GL and a warning. To obtain both outputs, run GL and natural-log PP in separate directories.

A zero emission can make individual genotypes impossible. The authenticated Linux caller prints zero in the integer PP field on conversion of an infinite score, and this affects GQ. Java preserves that output and warns. If every genotype is impossible, the original can emit AA and a QUAL of `9223372036854775808`. Java returns FAIL2 and withholds the VCF because the posterior is undefined. Check for an absent error class or an exported zero matrix. Skipped and failed calls carry diagnostics in the output directory.

## Reproducible comparison

The independent comparator runs the unmodified original and the packaged native command on the same inputs. Its coverage includes both strands, the ten diploid genotypes, profile-specific asymmetry, reference bias, `N`, tied or impossible calls, explicit zero-prior replacement and the three VCF output modes. It checks each VCF header and each field. For the text-rendered natural-log probabilities, it also reports the rounded-value difference and whether the original and native bytes were identical. The comparison exports only aggregate counts. [Validation script](../../../tools/literature/snpad/native_compare.py)

On the GRCh37 Vindija chromosome 21 interval, the original and native callers received the same 99,479 covered sites, 2,887,760 read observations, 496 fitted matrix cells and ten fitted priors. The complete ordinary VCF, the reference-bias VCF (B = 0.13) and the GL VCF were byte-identical. In natural-log mode, 79,366 complete rows were byte-identical. The remaining differences were confined to printed log posterior probabilities, with maximum absolute error 1.01 × 10⁻¹⁵. The comparator also checked 251 controlled sites in all four configurations. [Full aggregate result](NATIVE-COMPARISON.json)
